#pragma once

/** \file Conformational_ensemble_kmeanspp_seeding_from_pdb.hpp
    \brief Kmeans++ seeding based clustering of a conformational ensemble.

    This header owns the implementation behind sbl-conf-ensemble-kmeanspp.exe:
    loading conformations from PDB MODEL records, evaluating conformation
    costs (squared lRMSD or squared Euclidean), invoking Core/Seeding
    selectors/reselectors (random, minimax, Kmeans++ a.k.a. EGD, EGD-EGD),
    writing selected seed PDBs, and generating k-scan CSV/SVG output.
*/

#include <SBL/GT/Seed_selectors.hpp>
#include <SBL/GT/Seed_reselectors.hpp>
#include <SBL/IO/Loader_base.hpp>

#include <Eigen/Dense>
#include <boost/program_options.hpp>

#include <algorithm>
#include <cmath>
#include <cctype>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace SBL
{
  namespace IO
  {
    namespace Kmeanspp_seeding_detail
    {
      struct Conformation
      {
        std::vector<Eigen::Vector3d> coords;
        std::vector<std::string> atom_names;
        std::vector<std::string> residue_ids;
        std::size_t index = 0;
        std::string source;
      };

      struct Seed_distance_totals
      {
        double total_squared_distance = 0.0;
        double total_distance = 0.0;
      };

      struct Scan_point
      {
        unsigned k = 0;
        Seed_distance_totals totals;
      };

      class Text_tools
      {
      public:
        static std::string trim(const std::string& s)
        {
          const std::size_t first = s.find_first_not_of(" \t\r\n");
          if (first == std::string::npos)
            return "";
          const std::size_t last = s.find_last_not_of(" \t\r\n");
          return s.substr(first, last - first + 1);
        }

        static bool starts_with(const std::string& s,
                                const std::string& prefix)
        {
          return s.size() >= prefix.size()
              && std::equal(prefix.begin(), prefix.end(), s.begin());
        }

        static std::set<std::string> parse_atom_set(const std::string& atoms)
        {
          std::set<std::string> atom_types;
          std::stringstream atom_stream(atoms);
          std::string atom;
          while (std::getline(atom_stream, atom, ','))
          {
            atom = trim(atom);
            if (!atom.empty())
              atom_types.insert(atom);
          }
          return atom_types;
        }

        static std::string uppercase(std::string value)
        {
          std::transform(value.begin(), value.end(), value.begin(), ::toupper);
          return value;
        }

        static std::string lowercase(std::string value)
        {
          std::transform(value.begin(), value.end(), value.begin(), ::tolower);
          return value;
        }
      };

      class Residue_range
      {
      public:
        Residue_range() = default;

        explicit Residue_range(const std::string& spec)
        {
          if (spec.empty())
            return;
          const std::size_t dash = spec.find('-');
          if (dash == std::string::npos || dash == 0
              || dash + 1 == spec.size())
            throw std::runtime_error(
                "Residue range must have form <start>-<end>");
          m_enabled = true;
          m_start = std::stoi(spec.substr(0, dash));
          m_end = std::stoi(spec.substr(dash + 1));
          if (m_end < m_start)
            throw std::runtime_error("Residue range end must be >= start");
        }

        bool contains(const std::string& residue_id) const
        {
          if (!m_enabled)
            return true;
          const int resno = residue_number_from_id(residue_id);
          return m_start <= resno && resno <= m_end;
        }

      private:
        static int residue_number_from_id(const std::string& residue_id)
        {
          std::string digits;
          for (char c : residue_id)
          {
            if (std::isdigit(static_cast<unsigned char>(c)))
              digits.push_back(c);
            else if (!digits.empty())
              break;
          }
          if (digits.empty())
            return std::numeric_limits<int>::min();
          return std::stoi(digits);
        }

        bool m_enabled = false;
        int m_start = 0;
        int m_end = 0;
      };

      class Pdb_conformation_loader
      {
      public:
        Pdb_conformation_loader(std::string filepath,
                                std::set<std::string> atom_types,
                                std::string chainid,
                                std::string resids)
          : m_filepath(std::move(filepath)),
            m_atom_types(std::move(atom_types)),
            m_chainid(std::move(chainid)),
            m_residue_range(resids)
        {
          if (m_chainid.size() > 1)
            throw std::runtime_error("chainid must be a single character");
        }

        std::vector<Conformation> load() const
        {
          std::ifstream in(m_filepath.c_str());
          if (!in)
            throw std::runtime_error("Cannot open input PDB file: "
                                     + m_filepath);

          std::vector<Conformation> conformations;
          std::vector<Eigen::Vector3d> coords;
          std::vector<std::string> atom_names;
          std::vector<std::string> residue_ids;

          bool has_model_records = false;
          std::string current_model_tag;
          std::string line;

          while (std::getline(in, line))
          {
            if (Text_tools::starts_with(line, "MODEL"))
            {
              has_model_records = true;
              flush_model(conformations, coords, atom_names, residue_ids,
                          current_model_tag);
              current_model_tag = Text_tools::trim(
                  line.size() > 5 ? line.substr(5) : "");
              if (current_model_tag.empty())
                current_model_tag = std::to_string(conformations.size() + 1);
              continue;
            }

            if (Text_tools::starts_with(line, "ENDMDL"))
            {
              flush_model(conformations, coords, atom_names, residue_ids,
                          current_model_tag);
              current_model_tag.clear();
              continue;
            }

            load_atom_line(line, coords, atom_names, residue_ids);
          }

          if (!coords.empty())
          {
            const std::string tag = has_model_records
                ? (current_model_tag.empty()
                       ? std::to_string(conformations.size() + 1)
                       : current_model_tag)
                : "";
            flush_model(conformations, coords, atom_names, residue_ids, tag);
          }

          validate_layouts(conformations);
          return conformations;
        }

      private:
        void flush_model(std::vector<Conformation>& conformations,
                         std::vector<Eigen::Vector3d>& coords,
                         std::vector<std::string>& atom_names,
                         std::vector<std::string>& residue_ids,
                         const std::string& model_tag) const
        {
          if (coords.empty())
            return;

          Conformation conf;
          conf.coords.swap(coords);
          conf.atom_names.swap(atom_names);
          conf.residue_ids.swap(residue_ids);
          conf.index = conformations.size();
          conf.source = model_tag.empty()
              ? m_filepath
              : m_filepath + "#model=" + model_tag;
          conformations.push_back(conf);
        }

        void load_atom_line(const std::string& line,
                            std::vector<Eigen::Vector3d>& coords,
                            std::vector<std::string>& atom_names,
                            std::vector<std::string>& residue_ids) const
        {
          if (!(Text_tools::starts_with(line, "ATOM")
                || Text_tools::starts_with(line, "HETATM")))
            return;
          if (line.size() < 54)
            return;
          if (!m_chainid.empty() && line.size() > 21
              && line[21] != m_chainid[0])
            return;

          const std::string atom_name = Text_tools::trim(line.substr(12, 4));
          if (!m_atom_types.empty() && m_atom_types.count(atom_name) == 0)
            return;

          const std::string res_name = Text_tools::trim(line.substr(17, 3));
          const std::string res_seq = Text_tools::trim(line.substr(22, 4));
          const char i_code = line.size() > 26 ? line[26] : ' ';
          const std::string residue_id = res_name + res_seq
              + (std::isspace(static_cast<unsigned char>(i_code))
                     ? std::string()
                     : std::string(1, i_code));

          if (!m_residue_range.contains(residue_id))
            return;

          coords.push_back(Eigen::Vector3d(
              std::stod(line.substr(30, 8)),
              std::stod(line.substr(38, 8)),
              std::stod(line.substr(46, 8))));
          atom_names.push_back(atom_name);
          residue_ids.push_back(residue_id);
        }

        static void validate_layouts(
            const std::vector<Conformation>& conformations)
        {
          if (conformations.empty())
            throw std::runtime_error(
                "No conformations with selected atoms were found");

          const std::vector<std::string>& ref_atoms =
              conformations.front().atom_names;
          const std::vector<std::string>& ref_resids =
              conformations.front().residue_ids;
          for (std::size_t i = 1; i < conformations.size(); ++i)
          {
            if (conformations[i].coords.size() != ref_atoms.size()
                || conformations[i].atom_names != ref_atoms
                || conformations[i].residue_ids != ref_resids)
            {
              throw std::runtime_error(
                  "Inconsistent atom layout in " + conformations[i].source
                  + "; all conformations must have identical atom order");
            }
          }
        }

        std::string m_filepath;
        std::set<std::string> m_atom_types;
        std::string m_chainid;
        Residue_range m_residue_range;
      };

      class Squared_conformation_distance
      {
      public:
        static void set_metric(const std::string& metric)
        {
          s_metric = metric;
        }

        double operator()(const Conformation& a,
                          const Conformation& b) const
        {
          if (a.coords.size() != b.coords.size())
            throw std::runtime_error(
                "Conformations do not have the same atom count");

          if (s_metric == "euclidean")
            return squared_euclidean_distance(a, b);
          if (s_metric == "lrmsd")
            return squared_lrmsd(a, b);
          throw std::runtime_error("Unknown metric: " + s_metric);
        }

      private:
        static Eigen::Vector3d centroid(
            const std::vector<Eigen::Vector3d>& coords)
        {
          Eigen::Vector3d c = Eigen::Vector3d::Zero();
          for (const Eigen::Vector3d& p : coords)
            c += p;
          return c / static_cast<double>(coords.size());
        }

        static double squared_euclidean_distance(
            const Conformation& a,
            const Conformation& b)
        {
          double sum = 0.0;
          for (std::size_t i = 0; i < a.coords.size(); ++i)
            sum += (a.coords[i] - b.coords[i]).squaredNorm();
          return sum;
        }

        static double squared_lrmsd(const Conformation& a,
                                    const Conformation& b)
        {
          const Eigen::Vector3d ca = centroid(a.coords);
          const Eigen::Vector3d cb = centroid(b.coords);

          Eigen::Matrix3d h = Eigen::Matrix3d::Zero();
          for (std::size_t i = 0; i < a.coords.size(); ++i)
            h += (a.coords[i] - ca) * (b.coords[i] - cb).transpose();

          Eigen::JacobiSVD<Eigen::Matrix3d> svd(
              h, Eigen::ComputeFullU | Eigen::ComputeFullV);
          const Eigen::Matrix3d u = svd.matrixU();
          const Eigen::Matrix3d v = svd.matrixV();

          Eigen::Matrix3d d = Eigen::Matrix3d::Identity();
          d(2, 2) = (u.determinant() * v.determinant() < 0.0) ? -1.0 : 1.0;
          const Eigen::Matrix3d r = u * d * v.transpose();

          double sum = 0.0;
          for (std::size_t i = 0; i < a.coords.size(); ++i)
          {
            const Eigen::Vector3d diff =
                (a.coords[i] - ca) - r * (b.coords[i] - cb);
            sum += diff.squaredNorm();
          }
          return sum / static_cast<double>(a.coords.size());
        }

        inline static std::string s_metric = "lrmsd";
      };

      class Seed_selector
      {
      public:
        typedef SBL::GT::T_Seed_selector_random<Squared_conformation_distance>
            Selector_random;
        typedef SBL::GT::T_Seed_selector_minimax<Squared_conformation_distance>
            Selector_minimax;
        typedef SBL::GT::T_Seed_selector_k_means_plus_plus<
            Squared_conformation_distance> Selector_plus_plus;
        typedef SBL::GT::T_seed_inertia_calculator<
            Squared_conformation_distance> Seed_inertia_calculator;
        typedef SBL::GT::T_Seed_reselector<
            Squared_conformation_distance,
            Seed_inertia_calculator> Reselector;

        Seed_selector(std::string method,
                           int random_seed,
                           unsigned n_local_trials)
          : m_method(std::move(method)),
            m_random_seed(random_seed),
            m_n_local_trials(n_local_trials)
        {
        }

        std::vector<Conformation> select(
            const std::vector<Conformation>& conformations,
            unsigned k) const
        {
          std::vector<Conformation> seeds;
          if (m_method == "RANDOM")
            run_random(conformations, k, seeds);
          else if (m_method == "MINIMAX")
            run_minimax(conformations, k, seeds);
          else if (m_method == "EGD" || m_method == "EGD-EGD")
            run_egd(conformations, k, seeds);
          else
            throw std::runtime_error("Unknown seeding method: " + m_method);
          return seeds;
        }

        std::vector<Scan_point> scan(
            const std::vector<Conformation>& conformations,
            unsigned k_max) const
        {
          std::vector<Scan_point> scan_points;
          scan_points.reserve(k_max);
          for (unsigned current_k = 1; current_k <= k_max; ++current_k)
          {
            const std::vector<Conformation> seeds =
                select(conformations, current_k);
            Scan_point point;
            point.k = current_k;
            point.totals = distance_totals(conformations, seeds);
            scan_points.push_back(point);
          }
          return scan_points;
        }

        static Seed_distance_totals distance_totals(
            const std::vector<Conformation>& conformations,
            const std::vector<Conformation>& seeds)
        {
          Squared_conformation_distance cost;
          Seed_distance_totals totals;
          for (const Conformation& conf : conformations)
          {
            double best = std::numeric_limits<double>::max();
            for (const Conformation& seed : seeds)
              best = std::min(best, cost(conf, seed));
            totals.total_squared_distance += best;
            totals.total_distance += std::sqrt(best);
          }
          return totals;
        }

        static unsigned effective_local_trials(unsigned requested, unsigned k)
        {
          if (requested != 0)
            return requested;
          return std::max(1u, static_cast<unsigned>(
              std::lround(2.0 + std::log(static_cast<double>(k)))));
        }

      private:
        void run_random(const std::vector<Conformation>& conformations,
                        unsigned k,
                        std::vector<Conformation>& seeds) const
        {
          if (m_random_seed < 0)
          {
            Selector_random selector;
            selector(k, conformations.begin(), conformations.end(),
                     std::back_inserter(seeds));
          }
          else
          {
            Selector_random selector(m_random_seed);
            selector(k, conformations.begin(), conformations.end(),
                     std::back_inserter(seeds));
          }
        }

        void run_minimax(const std::vector<Conformation>& conformations,
                         unsigned k,
                         std::vector<Conformation>& seeds) const
        {
          if (m_random_seed < 0)
          {
            Selector_minimax selector;
            selector(k, conformations.begin(), conformations.end(),
                     std::back_inserter(seeds));
          }
          else
          {
            Selector_minimax selector(m_random_seed);
            selector(k, conformations.begin(), conformations.end(),
                     std::back_inserter(seeds));
          }
        }

        void run_egd(const std::vector<Conformation>& conformations,
                     unsigned k,
                     std::vector<Conformation>& seeds) const
        {
          const unsigned trials = effective_local_trials(m_n_local_trials, k);
          if (m_random_seed < 0)
          {
            Selector_plus_plus selector;
            selector(k, conformations.begin(), conformations.end(),
                     std::back_inserter(seeds), trials);
          }
          else
          {
            Selector_plus_plus selector(m_random_seed);
            selector(k, conformations.begin(), conformations.end(),
                     std::back_inserter(seeds), trials);
          }
          if (m_method == "EGD-EGD" && k > 1)
            run_reselection(conformations, k, trials, seeds);
        }

        void run_reselection(
            const std::vector<Conformation>& conformations,
            unsigned k,
            unsigned trials,
            std::vector<Conformation>& seeds) const
        {
          if (m_random_seed < 0)
          {
            Reselector reselector;
            reselector(k, conformations.begin(), conformations.end(),
                       seeds.begin(), trials);
          }
          else
          {
            Reselector reselector(m_random_seed);
            reselector(k, conformations.begin(), conformations.end(),
                       seeds.begin(), trials);
          }
        }

        std::string m_method;
        int m_random_seed;
        unsigned m_n_local_trials;
      };

      class Seed_output_writer
      {
      public:
        explicit Seed_output_writer(std::filesystem::path outdir)
          : m_outdir(std::move(outdir))
        {
          std::filesystem::create_directories(m_outdir);
        }

        void write_seed_outputs(const std::vector<Conformation>& seeds,
                                bool save_pdbs) const
        {
          write_seeds_csv(seeds, m_outdir / "seeding_seeds.csv");
          write_seed_indices(seeds, m_outdir / "seeding_seed_indices.txt");
          if (save_pdbs)
            write_seed_pdbs(seeds, m_outdir / "seeds");
        }

        //! Write the clustering induced by the seeds: each conformation is
        //! assigned to its nearest seed (Voronoi cell of the seed).
        void write_assignments(
            const std::vector<Conformation>& conformations,
            const std::vector<Conformation>& seeds) const
        {
          const std::filesystem::path outfile =
              m_outdir / "seeding_assignments.csv";
          std::ofstream out(outfile);
          if (!out)
            throw std::runtime_error("Cannot write assignments CSV: "
                                     + outfile.string());
          Squared_conformation_distance cost;
          out << "index,seed,seed_index,distance\n";
          out << std::setprecision(12);
          for (const Conformation& conf : conformations)
          {
            std::size_t best_seed = 0;
            double best = std::numeric_limits<double>::max();
            for (std::size_t s = 0; s < seeds.size(); ++s)
            {
              const double d = cost(conf, seeds[s]);
              if (d < best)
              {
                best = d;
                best_seed = s;
              }
            }
            out << conf.index << "," << best_seed << ","
                << seeds[best_seed].index << "," << std::sqrt(best) << "\n";
          }
        }

        void write_scan_outputs(const std::vector<Scan_point>& scan) const
        {
          write_scan_csv(scan, m_outdir / "seeding_k_scan.csv");
          write_scan_svg(scan, m_outdir / "seeding_k_scan.svg");
        }

        const std::filesystem::path& outdir() const
        {
          return m_outdir;
        }

      private:
        static void write_seeds_csv(
            const std::vector<Conformation>& seeds,
            const std::filesystem::path& outfile)
        {
          std::ofstream out(outfile);
          if (!out)
            throw std::runtime_error("Cannot write seeds CSV: "
                                     + outfile.string());
          out << "seed,index,filepath\n";
          for (std::size_t i = 0; i < seeds.size(); ++i)
            out << i << "," << seeds[i].index << "," << seeds[i].source
                << "\n";
        }

        static void write_seed_indices(
            const std::vector<Conformation>& seeds,
            const std::filesystem::path& outfile)
        {
          std::ofstream out(outfile);
          if (!out)
            throw std::runtime_error("Cannot write seed indices: "
                                     + outfile.string());
          for (const Conformation& seed : seeds)
            out << seed.index << "\n";
        }

        static void write_seed_pdbs(
            const std::vector<Conformation>& seeds,
            const std::filesystem::path& outdir)
        {
          std::filesystem::create_directories(outdir);
          for (std::size_t i = 0; i < seeds.size(); ++i)
          {
            std::ostringstream name;
            name << "seed_" << i << "_index_" << seeds[i].index << ".pdb";
            write_seed_pdb(seeds[i], i, outdir / name.str());
          }
        }

        static void write_seed_pdb(const Conformation& conf,
                                   std::size_t rank,
                                   const std::filesystem::path& outfile)
        {
          std::ofstream out(outfile);
          if (!out)
            throw std::runtime_error("Cannot write seed PDB: "
                                     + outfile.string());

          out << "REMARK Seed " << rank
              << " (conformation index " << conf.index << ")\n";
          out << "REMARK Source: " << conf.source << "\n";

          for (std::size_t i = 0; i < conf.coords.size(); ++i)
          {
            const std::string& atom = conf.atom_names[i];
            const std::string& rid = conf.residue_ids[i];
            std::size_t split = 0;
            while (split < rid.size()
                   && !std::isdigit(static_cast<unsigned char>(rid[split])))
              ++split;
            const std::string res_name =
                (split == 0 ? "UNK" : rid.substr(0, split));
            const int res_seq =
                split < rid.size() ? std::stoi(rid.substr(split)) : 1;
            const std::string atom_col = atom.size() < 4
                ? " " + atom + std::string(3 - atom.size(), ' ')
                : atom.substr(0, 4);

            out << "ATOM  "
                << std::setw(5) << (i + 1) << " "
                << atom_col << " "
                << std::left << std::setw(3) << res_name.substr(0, 3)
                << std::right << " A"
                << std::setw(4) << res_seq << "    "
                << std::fixed << std::setprecision(3)
                << std::setw(8) << conf.coords[i].x()
                << std::setw(8) << conf.coords[i].y()
                << std::setw(8) << conf.coords[i].z()
                << "  1.00  0.00\n";
          }
          out << "END\n";
        }

        static void write_scan_csv(const std::vector<Scan_point>& scan,
                                   const std::filesystem::path& outfile)
        {
          std::ofstream out(outfile);
          if (!out)
            throw std::runtime_error("Cannot write k scan CSV: "
                                     + outfile.string());
          out << "k,total_distance,total_squared_distance\n";
          out << std::setprecision(12);
          for (const Scan_point& point : scan)
          {
            out << point.k << ","
                << point.totals.total_distance << ","
                << point.totals.total_squared_distance << "\n";
          }
        }

        static void write_scan_svg(const std::vector<Scan_point>& scan,
                                   const std::filesystem::path& outfile)
        {
          if (scan.empty())
            return;
          std::ofstream out(outfile);
          if (!out)
            throw std::runtime_error("Cannot write k scan SVG: "
                                     + outfile.string());

          Svg_k_scan_plot plot(scan);
          plot.write(out);
        }

        class Svg_k_scan_plot
        {
        public:
          explicit Svg_k_scan_plot(const std::vector<Scan_point>& scan)
            : m_scan(scan)
          {
            m_x_min = static_cast<double>(m_scan.front().k);
            m_x_max = static_cast<double>(m_scan.back().k);
            m_y_min = m_scan.front().totals.total_distance;
            m_y_max = m_y_min;
            for (const Scan_point& point : m_scan)
            {
              m_y_min = std::min(m_y_min, point.totals.total_distance);
              m_y_max = std::max(m_y_max, point.totals.total_distance);
            }
            if (std::abs(m_y_max - m_y_min) < 1e-12)
            {
              m_y_max += 1.0;
              m_y_min = std::max(0.0, m_y_min - 1.0);
            }
          }

          void write(std::ostream& out) const
          {
            out << "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n";
            out << "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\""
                << width << "\" height=\"" << height << "\" viewBox=\"0 0 "
                << width << " " << height << "\">\n";
            out << "<rect width=\"100%\" height=\"100%\" fill=\"white\"/>\n";
            write_title(out);
            write_axes(out);
            write_y_ticks(out);
            write_x_ticks(out);
            write_series(out);
            out << "</svg>\n";
          }

        private:
          static constexpr double width = 900.0;
          static constexpr double height = 560.0;
          static constexpr double left = 80.0;
          static constexpr double right = 30.0;
          static constexpr double top = 40.0;
          static constexpr double bottom = 80.0;
          static constexpr double plot_w = width - left - right;
          static constexpr double plot_h = height - top - bottom;

          double sx(double x) const
          {
            if (std::abs(m_x_max - m_x_min) < 1e-12)
              return left + plot_w / 2.0;
            return left + (x - m_x_min) * plot_w / (m_x_max - m_x_min);
          }

          double sy(double y) const
          {
            return top + (m_y_max - y) * plot_h / (m_y_max - m_y_min);
          }

          void write_title(std::ostream& out) const
          {
            out << "<text x=\"" << width / 2.0
                << "\" y=\"24\" text-anchor=\"middle\" "
                << "font-family=\"sans-serif\" font-size=\"18\">"
                << "Seed-count scan</text>\n";
          }

          void write_axes(std::ostream& out) const
          {
            out << "<line x1=\"" << left << "\" y1=\"" << (top + plot_h)
                << "\" x2=\"" << (left + plot_w) << "\" y2=\""
                << (top + plot_h) << "\" stroke=\"black\"/>\n";
            out << "<line x1=\"" << left << "\" y1=\"" << top
                << "\" x2=\"" << left << "\" y2=\"" << (top + plot_h)
                << "\" stroke=\"black\"/>\n";
            out << "<text x=\"" << (left + plot_w / 2.0)
                << "\" y=\"535\" text-anchor=\"middle\" "
                << "font-family=\"sans-serif\" font-size=\"14\">"
                << "k (number of seeds)</text>\n";
            out << "<text x=\"20\" y=\"" << (top + plot_h / 2.0)
                << "\" transform=\"rotate(-90 20 "
                << (top + plot_h / 2.0)
                << ")\" text-anchor=\"middle\" "
                << "font-family=\"sans-serif\" font-size=\"14\">"
                << "total distance to nearest seed</text>\n";
          }

          void write_y_ticks(std::ostream& out) const
          {
            const unsigned tick_count = 5;
            out << std::fixed << std::setprecision(3);
            for (unsigned t = 0; t <= tick_count; ++t)
            {
              const double f = static_cast<double>(t) / tick_count;
              const double y = m_y_min + f * (m_y_max - m_y_min);
              const double yp = sy(y);
              out << "<line x1=\"" << (left - 5) << "\" y1=\"" << yp
                  << "\" x2=\"" << left << "\" y2=\"" << yp
                  << "\" stroke=\"black\"/>\n";
              out << "<text x=\"" << (left - 8) << "\" y=\"" << (yp + 4)
                  << "\" text-anchor=\"end\" font-family=\"sans-serif\" "
                  << "font-size=\"11\">" << y << "</text>\n";
            }
          }

          void write_x_ticks(std::ostream& out) const
          {
            const unsigned k_first = m_scan.front().k;
            const unsigned k_last = m_scan.back().k;
            const unsigned k_range = k_last - k_first;
            const unsigned step = k_range <= 20 ? 1 : (k_range + 9) / 10;
            for (unsigned tick_k = k_first; tick_k <= k_last; tick_k += step)
            {
              write_x_tick(out, tick_k);
              if (k_last - tick_k < step)
                break;
            }
            if ((k_last - k_first) % step != 0)
              write_x_tick(out, k_last);
          }

          void write_x_tick(std::ostream& out, unsigned tick_k) const
          {
            const double xp = sx(static_cast<double>(tick_k));
            out << "<line x1=\"" << xp << "\" y1=\"" << (top + plot_h)
                << "\" x2=\"" << xp << "\" y2=\"" << (top + plot_h + 5)
                << "\" stroke=\"black\"/>\n";
            out << "<text x=\"" << xp << "\" y=\"" << (top + plot_h + 20)
                << "\" text-anchor=\"middle\" font-family=\"sans-serif\" "
                << "font-size=\"11\">" << tick_k << "</text>\n";
          }

          void write_series(std::ostream& out) const
          {
            out << "<polyline fill=\"none\" stroke=\"#1f77b4\" "
                << "stroke-width=\"2\" points=\"";
            for (const Scan_point& point : m_scan)
              out << sx(point.k) << "," << sy(point.totals.total_distance)
                  << " ";
            out << "\"/>\n";
            for (const Scan_point& point : m_scan)
            {
              out << "<circle cx=\"" << sx(point.k) << "\" cy=\""
                  << sy(point.totals.total_distance)
                  << "\" r=\"3\" fill=\"#1f77b4\"/>\n";
            }
          }

          const std::vector<Scan_point>& m_scan;
          double m_x_min = 0.0;
          double m_x_max = 1.0;
          double m_y_min = 0.0;
          double m_y_max = 1.0;
        };

        std::filesystem::path m_outdir;
      };
    } // namespace Kmeanspp_seeding_detail

    class T_Conformational_ensemble_kmeanspp_seeding_from_pdb : public SBL::IO::Loader_base
    {
    public:
      typedef T_Conformational_ensemble_kmeanspp_seeding_from_pdb Self;
      typedef Kmeanspp_seeding_detail::Conformation Conformation;
      typedef Kmeanspp_seeding_detail::Pdb_conformation_loader Pdb_conformation_loader;
      typedef Kmeanspp_seeding_detail::Seed_selector Seed_selector;
      typedef Kmeanspp_seeding_detail::Seed_distance_totals Seed_distance_totals;
      typedef Kmeanspp_seeding_detail::Seed_output_writer Seed_output_writer;
      typedef Kmeanspp_seeding_detail::Squared_conformation_distance Distance;
      typedef Kmeanspp_seeding_detail::Text_tools Text_tools;

      inline static std::string s_ifpath = "";
      inline static std::string s_odpath = ".";
      inline static std::string s_atoms = "N,CA,C";
      inline static std::string s_resids = "";
      inline static std::string s_chainid = "";
      inline static std::string s_method = "EGD";
      inline static std::string s_metric = "lrmsd";
      inline static int s_random_seed = -1;
      inline static unsigned s_k = 0;
      inline static unsigned s_scan_k_max = 0;
      inline static unsigned s_n_local_trials = 0;
      inline static bool s_no_save_pdbs = false;

      boost::program_options::options_description add_options(void) override
      {
        boost::program_options::options_description options(
            "Kmeans++ seeding options");
        options.add_options()
            ("ifpath", boost::program_options::value<std::string>(&Self::s_ifpath),
             "Input PDB file; multi-model MODEL/ENDMDL files are supported")
            ("odpath", boost::program_options::value<std::string>(&Self::s_odpath)->default_value("."),
             "Output directory")
            ("k", boost::program_options::value<unsigned>(&Self::s_k)->default_value(0),
             "Number of seed conformations to select; optional when scanning k")
            ("scan-k-max", boost::program_options::value<unsigned>(&Self::s_scan_k_max)->default_value(0),
             "Scan k=1..scan-k-max and write seeding_k_scan.csv/.svg")
            ("method", boost::program_options::value<std::string>(&Self::s_method)->default_value("EGD"),
             "Seeding method: RANDOM, MINIMAX, EGD, or EGD-EGD")
            ("metric", boost::program_options::value<std::string>(&Self::s_metric)->default_value("lrmsd"),
             "Squared-distance cost: lrmsd or euclidean")
            ("atoms", boost::program_options::value<std::string>(&Self::s_atoms)->default_value("N,CA,C"),
             "Comma-separated atom names to include, e.g. N,CA,C")
            ("resids", boost::program_options::value<std::string>(&Self::s_resids)->default_value(""),
             "Residue range, e.g. 466-477")
            ("chainid", boost::program_options::value<std::string>(&Self::s_chainid)->default_value(""),
             "Optional chain identifier")
            ("random-seed", boost::program_options::value<int>(&Self::s_random_seed)->default_value(-1),
             "Random seed for reproducibility; -1 uses non-deterministic seeding")
            ("n-local-trials", boost::program_options::value<unsigned>(&Self::s_n_local_trials)->default_value(0),
             "Candidate trials for EGD/EGD-EGD; 0 defaults to 2 + log(k)")
            ("no-save-pdbs", boost::program_options::bool_switch(&Self::s_no_save_pdbs)->default_value(false),
             "Do not write selected seed conformations as PDB files");
        return options;
      }

      bool load(unsigned /*verbose*/, std::ostream& out) override
      {
        try
        {
          normalize_and_validate_options();
          Distance::set_metric(s_metric);

          Pdb_conformation_loader loader(
              s_ifpath, Text_tools::parse_atom_set(s_atoms), s_chainid,
              s_resids);
          const std::vector<Conformation> conformations = loader.load();
          validate_counts(conformations);

          Seed_output_writer writer{std::filesystem::path(s_odpath)};
          Seed_selector selector(s_method, s_random_seed,
                                      s_n_local_trials);

          out << "\nKmeans++ seeding of a conformational ensemble:\n"
              << "  Method         : " << s_method << "\n"
              << "  Metric         : " << s_metric << "\n"
              << "  Conformations  : " << conformations.size() << "\n"
              << "  Atoms/model    : "
              << conformations.front().coords.size() << "\n";

          if (s_scan_k_max > 0)
            run_scan(conformations, selector, writer, out);
          if (s_k > 0)
            run_fixed_seed_selection(conformations, selector, writer, out);

          return true;
        }
        catch (const std::exception& e)
        {
          std::cerr << "Error: " << e.what() << std::endl;
          return false;
        }
      }

      std::string get_output_prefix(void) const override
      {
        return "";
      }

      std::string get_name(void) const override
      {
        return "SBL::IO::T_Conformational_ensemble_kmeanspp_seeding_from_pdb";
      }

    private:
      static void normalize_and_validate_options()
      {
        s_method = Text_tools::uppercase(s_method);
        s_metric = Text_tools::lowercase(s_metric);

        if (s_ifpath.empty())
          throw std::runtime_error("provide --ifpath");
        if (s_metric != "lrmsd" && s_metric != "euclidean")
          throw std::runtime_error("metric must be one of: lrmsd, euclidean");
        if (s_method != "RANDOM" && s_method != "MINIMAX"
            && s_method != "EGD" && s_method != "EGD-EGD")
          throw std::runtime_error(
              "method must be one of: RANDOM, MINIMAX, EGD, EGD-EGD");
        if (s_k == 0 && s_scan_k_max == 0)
          throw std::runtime_error("provide --k, --scan-k-max, or both");
        if (s_chainid.size() > 1)
          throw std::runtime_error("chainid must be a single character");
      }

      static void validate_counts(
          const std::vector<Conformation>& conformations)
      {
        if (s_k > conformations.size())
          throw std::runtime_error(
              "k exceeds the number of loaded conformations");
        if (s_scan_k_max > conformations.size())
          throw std::runtime_error(
              "scan-k-max exceeds the number of loaded conformations");
      }

      static void run_scan(const std::vector<Conformation>& conformations,
                           const Seed_selector& selector,
                           const Seed_output_writer& writer,
                           std::ostream& out)
      {
        const std::vector<Kmeanspp_seeding_detail::Scan_point> scan =
            selector.scan(conformations, s_scan_k_max);
        writer.write_scan_outputs(scan);
        out << "  k scan         : 1.." << s_scan_k_max << "\n"
            << "  Scan CSV       : "
            << (writer.outdir() / "seeding_k_scan.csv").string() << "\n"
            << "  Scan plot      : "
            << (writer.outdir() / "seeding_k_scan.svg").string() << "\n";
      }

      static void run_fixed_seed_selection(
          const std::vector<Conformation>& conformations,
          const Seed_selector& selector,
          const Seed_output_writer& writer,
          std::ostream& out)
      {
        const std::vector<Conformation> seeds =
            selector.select(conformations, s_k);
        const Seed_distance_totals totals =
            Seed_selector::distance_totals(conformations, seeds);

        writer.write_seed_outputs(seeds, !s_no_save_pdbs);
        writer.write_assignments(conformations, seeds);

        out << "  Seeds selected : " << seeds.size() << "\n"
            << "  Total distance : " << totals.total_distance << "\n"
            << "  Total squared  : " << totals.total_squared_distance << "\n"
            << "  Seeds CSV      : "
            << (writer.outdir() / "seeding_seeds.csv").string() << "\n"
            << "  Seed indices   : "
            << (writer.outdir() / "seeding_seed_indices.txt").string()
            << "\n"
            << "  Assignments    : "
            << (writer.outdir() / "seeding_assignments.csv").string()
            << "\n";
        if (!s_no_save_pdbs)
          out << "  Seed PDBs      : "
              << (writer.outdir() / "seeds").string() << "/\n";

        out << "\n  Seed     Index  Source\n"
            << "------------------------\n";
        for (std::size_t i = 0; i < seeds.size(); ++i)
          out << std::setw(6) << i << "  "
              << std::setw(8) << seeds[i].index << "  "
              << seeds[i].source << "\n";
      }
    };
  } // namespace IO
} // namespace SBL
