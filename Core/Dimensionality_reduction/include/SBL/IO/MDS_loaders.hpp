#ifndef SBL_IO_MDS_LOADERS_HPP_
#define SBL_IO_MDS_LOADERS_HPP_

/** \file MDS_loaders.hpp
 *  \brief Concrete `Loader_base` subclasses driving `sbl-mds.exe`.
 *
 *  Four loaders, one per input mode, all sharing the same `T_MDS<DistTraits>`
 *  domain object and the same `MDS_output_writer`:
 *
 *  - `MDS_loader_from_dist_csv`        — `--dist`        (n×n distances)
 *  - `MDS_loader_from_distsquared_csv` — `--distsquared` (n×n squared distances)
 *  - `MDS_loader_from_coords_csv`      — `--coords`      (n×d Euclidean coordinates)
 *  - `MDS_loader_from_pdb_dir`         — `--pdb-dir`     (directory of PDBs, lRMSD)
 *
 *  Each subclass owns the input-specific static option slot; the shared output
 *  options (`--out-dir`, `--target-dim`, `--landmarks`, `--atom-mode`) live on
 *  `MDS_loader_base` and are appended exactly once across the run (guarded by
 *  a static counter) so multiple loaders can be combined under
 *  `Module_based_workflow` without duplicate-name conflicts.
 *
 *  Each loader's `load()` is a no-op when its input flag is unset, letting the
 *  same workflow tolerate all four loaders being registered at once.
 */

#include <SBL/GT/MDS.hpp>
#include <SBL/GT/MDS_output.hpp>
#include <SBL/GT/MDS_csv_io.hpp>
#include <SBL/GT/PDB_atom_loader.hpp>
#include <SBL/GT/Multi_dimensional_scaling_traits.hpp>
#include <SBL/IO/Loader_base.hpp>

#include <boost/program_options.hpp>

#include <iostream>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace SBL { namespace IO {

/** \brief Common base for the MDS loaders.
 *
 *  Owns the static slots for the shared output options (out_dir, target_dim,
 *  landmarks_path, atom_mode). Subclasses call `add_common_options(opts)`
 *  inside their own `add_options()` override; the helper guards against
 *  duplicate registration when several loaders run in the same workflow.
 */
class MDS_loader_base : public SBL::IO::Loader_base
{
public:
    typedef MDS_loader_base Self;

    // Shared output options (declared once, shared by all subclasses).
    static std::string s_out_dir;
    static int         s_target_dim;
    static std::string s_landmarks_path;
    static std::string s_atom_mode;
    static bool        s_export_positive_embedding;

    //! Append the shared output options to `opts`, exactly once per process.
    static void add_common_options(boost::program_options::options_description& opts)
    {
        if (s_common_options_added) return;
        s_common_options_added = true;
        opts.add_options()
            ("export-positive-embedding", boost::program_options::bool_switch(&Self::s_export_positive_embedding),
                "Export all positive classical MDS axes at full precision.")
            ("landmarks", boost::program_options::value<std::string>(&Self::s_landmarks_path),
                "Landmarks: CSV (rows of coords / squared distances) or directory of PDB files. "
                "Triggers landmark MDS.")
            ("target-dim", boost::program_options::value<int>(&Self::s_target_dim)->default_value(3),
                "Primary target dim (2 or 3). Both 2D and 3D are always written.")
            ("atom-mode", boost::program_options::value<std::string>(&Self::s_atom_mode)->default_value("CA"),
                "PDB atom selection: CA or backbone.")
            ("out-dir", boost::program_options::value<std::string>(&Self::s_out_dir)->default_value("mds_out"),
                "Output directory.");
    }

    //! Reset the guard (used by tests that exercise multiple workflows in one process).
    static void reset_common_options_guard() { s_common_options_added = false; }

    std::string get_output_prefix() const override { return s_out_dir + "/"; }

protected:
    static bool s_common_options_added;

    //! Validate shared inputs (target_dim ∈ {2, 3}). Throws on misuse.
    static void validate_common()
    {
        if (s_target_dim != 2 && s_target_dim != 3)
            throw std::runtime_error("--target-dim must be 2 or 3");
    }

    //! Run `compute_2d / compute_3d` and write the MDS CSV outputs.
    template <class DistTraits>
    static void run_and_write(SBL::GT::T_MDS<DistTraits>& mds, std::ostream& out)
    {
        SBL::GT::MDS_output_writer writer(s_out_dir);
        typename SBL::GT::T_MDS<DistTraits>::Result res2, res3;
        if (s_export_positive_embedding) {
            auto full = mds.compute_positive();
            writer.write_positive_embedding(mds.labels(), full.embedding);
            res2.eigenvalues = full.eigenvalues;
            res2.singular_values = full.singular_values;
            res2.embedding = Eigen::MatrixXd::Zero(mds.size(), 2);
            const int count2 = std::min(2, static_cast<int>(full.embedding.cols()));
            res2.embedding.leftCols(count2) = full.embedding.leftCols(count2);
            if (mds.size() >= 3) {
                res3.eigenvalues = full.eigenvalues;
                res3.singular_values = full.singular_values;
                res3.embedding = Eigen::MatrixXd::Zero(mds.size(), 3);
                const int count3 = std::min(3, static_cast<int>(full.embedding.cols()));
                res3.embedding.leftCols(count3) = full.embedding.leftCols(count3);
            }
        } else {
            res2 = mds.compute_2d();
            res3 = mds.compute_3d();
        }
        writer.write(res2.singular_values, res2.eigenvalues, res2, res3, mds.labels(), mds.is_landmark(),
                     s_export_positive_embedding ? std::numeric_limits<double>::max_digits10 : 6);

        out << "[sbl-mds] n=" << mds.size()
            << " landmarks=" << (mds.has_landmarks()
                                     ? std::to_string(mds.landmark_count())
                                     : std::string("(none)"))
            << " target_dim=" << s_target_dim
            << " out=" << s_out_dir << "\n";
    }
};

inline std::string MDS_loader_base::s_out_dir         = "mds_out";
inline int         MDS_loader_base::s_target_dim      = 3;
inline bool        MDS_loader_base::s_export_positive_embedding = false;
inline std::string MDS_loader_base::s_landmarks_path  = "";
inline std::string MDS_loader_base::s_atom_mode       = "CA";
inline bool        MDS_loader_base::s_common_options_added = false;


// ============================================================================
//  Loader 1 — `--dist <csv>`
// ============================================================================

/** \brief Loader for an n×n CSV of (Euclidean-like) distances. */
class MDS_loader_from_dist_csv : public MDS_loader_base
{
public:
    typedef MDS_loader_from_dist_csv Self;
    static std::string s_dist_path;

    boost::program_options::options_description add_options() override
    {
        boost::program_options::options_description opts("MDS dist-CSV loader");
        opts.add_options()
            ("dist", boost::program_options::value<std::string>(&Self::s_dist_path),
                "CSV file with distances (n x n).");
        MDS_loader_base::add_common_options(opts);
        return opts;
    }

    bool load(unsigned /*verbose*/ = 0, std::ostream& out = std::cout) override
    {
        if (s_dist_path.empty()) return true; // not our input mode this run
        validate_common();

        Eigen::MatrixXd M = SBL::GT::csv_to_matrix(SBL::GT::read_csv_numeric(s_dist_path));
        if (M.rows() != M.cols())
            throw std::runtime_error("--dist CSV must be square");

        SBL::GT::MDS_build_options options;
        options.D2 = M.array().square().matrix();
        for (int i = 0; i < options.D2.rows(); ++i)
            options.labels.push_back(std::to_string(i));
        load_landmark_indices_from_csv(options);

        auto mds = SBL::GT::T_MDS<SBL::GT::Euclidean_distance_traits>
                       ::from_squared_distances(std::move(options));
        run_and_write(mds, out);
        return true;
    }

protected:
    //! Parse `s_landmarks_path` as a CSV of 0-based indices; ignored if empty.
    static void load_landmark_indices_from_csv(SBL::GT::MDS_build_options& options)
    {
        if (s_landmarks_path.empty()) return;
        auto rows = SBL::GT::read_csv_numeric(s_landmarks_path);
        for (auto& r : rows)
            for (double v : r) {
                int idx = static_cast<int>(v);
                if (idx >= 0 && idx < options.D2.rows())
                    options.landmark_indices.push_back(idx);
            }
    }
};

inline std::string MDS_loader_from_dist_csv::s_dist_path = "";


// ============================================================================
//  Loader 2 — `--distsquared <csv>`
// ============================================================================

/** \brief Loader for an n×n CSV of squared distances. */
class MDS_loader_from_distsquared_csv : public MDS_loader_from_dist_csv
{
public:
    typedef MDS_loader_from_distsquared_csv Self;
    static std::string s_distsq_path;

    boost::program_options::options_description add_options() override
    {
        boost::program_options::options_description opts("MDS distsquared-CSV loader");
        opts.add_options()
            ("distsquared", boost::program_options::value<std::string>(&Self::s_distsq_path),
                "CSV file with squared distances (n x n).");
        MDS_loader_base::add_common_options(opts);
        return opts;
    }

    bool load(unsigned /*verbose*/ = 0, std::ostream& out = std::cout) override
    {
        if (s_distsq_path.empty()) return true;
        validate_common();

        Eigen::MatrixXd M = SBL::GT::csv_to_matrix(SBL::GT::read_csv_numeric(s_distsq_path));
        if (M.rows() != M.cols())
            throw std::runtime_error("--distsquared CSV must be square");

        SBL::GT::MDS_build_options options;
        options.D2 = std::move(M);
        for (int i = 0; i < options.D2.rows(); ++i)
            options.labels.push_back(std::to_string(i));
        load_landmark_indices_from_csv(options);

        auto mds = SBL::GT::T_MDS<SBL::GT::Euclidean_distance_traits>
                       ::from_squared_distances(std::move(options));
        run_and_write(mds, out);
        return true;
    }
};

inline std::string MDS_loader_from_distsquared_csv::s_distsq_path = "";


// ============================================================================
//  Loader 3 — `--coords <csv>`
// ============================================================================

/** \brief Loader for an n×d CSV of Euclidean coordinates. */
class MDS_loader_from_coords_csv : public MDS_loader_base
{
public:
    typedef MDS_loader_from_coords_csv Self;
    static std::string s_coords_path;

    boost::program_options::options_description add_options() override
    {
        boost::program_options::options_description opts("MDS coords-CSV loader");
        opts.add_options()
            ("coords", boost::program_options::value<std::string>(&Self::s_coords_path),
                "CSV file with n x d Euclidean coordinates.");
        MDS_loader_base::add_common_options(opts);
        return opts;
    }

    bool load(unsigned /*verbose*/ = 0, std::ostream& out = std::cout) override
    {
        if (s_coords_path.empty()) return true;
        validate_common();

        Eigen::MatrixXd X = SBL::GT::csv_to_matrix(SBL::GT::read_csv_numeric(s_coords_path));
        SBL::GT::Euclidean_distance_traits traits(X);

        std::vector<std::string> labels;
        for (int i = 0; i < X.rows(); ++i) labels.push_back(std::to_string(i));

        std::vector<int> landmark_indices;
        if (!s_landmarks_path.empty()) {
            Eigen::MatrixXd Xl = SBL::GT::csv_to_matrix(
                                     SBL::GT::read_csv_numeric(s_landmarks_path));
            for (int li = 0; li < Xl.rows(); ++li) {
                for (int i = 0; i < X.rows(); ++i) {
                    if ((X.row(i) - Xl.row(li)).norm() < 1e-9) {
                        landmark_indices.push_back(i);
                        break;
                    }
                }
            }
        }

        auto mds = SBL::GT::T_MDS<SBL::GT::Euclidean_distance_traits>
                       ::from_traits(traits, std::move(labels), std::move(landmark_indices));
        run_and_write(mds, out);
        return true;
    }
};

inline std::string MDS_loader_from_coords_csv::s_coords_path = "";


// ============================================================================
//  Loader 4 — `--pdb-dir <dir>`
// ============================================================================

/** \brief Loader for a directory of PDB files; pairwise distances are lRMSD. */
class MDS_loader_from_pdb_dir : public MDS_loader_base
{
public:
    typedef MDS_loader_from_pdb_dir Self;
    static std::string s_pdb_dir;

    boost::program_options::options_description add_options() override
    {
        boost::program_options::options_description opts("MDS PDB-dir loader");
        opts.add_options()
            ("pdb-dir", boost::program_options::value<std::string>(&Self::s_pdb_dir),
                "Directory of PDB files; lRMSD distances will be computed.");
        MDS_loader_base::add_common_options(opts);
        return opts;
    }

    bool load(unsigned /*verbose*/ = 0, std::ostream& out = std::cout) override
    {
        if (s_pdb_dir.empty()) return true;
        validate_common();

        std::set<std::string> wanted = SBL::GT::atom_mode_to_set(s_atom_mode);
        std::vector<std::string> files = SBL::GT::list_pdbs(s_pdb_dir);
        if (files.empty())
            throw std::runtime_error("No PDBs in " + s_pdb_dir);

        std::vector<std::string> labels;
        std::vector<Eigen::MatrixXd> clouds;
        int n_atoms_ref = -1;
        for (auto& f : files) {
            Eigen::MatrixXd c = SBL::GT::load_pdb_atoms(f, wanted);
            if (n_atoms_ref < 0) n_atoms_ref = static_cast<int>(c.rows());
            else if (c.rows() != n_atoms_ref)
                throw std::runtime_error("Atom-count mismatch in " + f);
            labels.push_back(SBL::GT::basename_no_ext(f));
            clouds.push_back(std::move(c));
        }

        SBL::GT::LRMSD_distance_traits traits;
        traits.clouds = std::move(clouds);

        std::vector<int> landmark_indices;
        if (!s_landmarks_path.empty()) {
            std::vector<std::string> lm_files = SBL::GT::list_pdbs(s_landmarks_path);
            std::set<std::string> lm_set;
            for (auto& f : lm_files) lm_set.insert(SBL::GT::basename_no_ext(f));
            for (size_t i = 0; i < labels.size(); ++i)
                if (lm_set.count(labels[i]))
                    landmark_indices.push_back(static_cast<int>(i));
        }

        auto mds = SBL::GT::T_MDS<SBL::GT::LRMSD_distance_traits>
                       ::from_traits(traits, std::move(labels), std::move(landmark_indices));
        run_and_write(mds, out);
        return true;
    }
};

inline std::string MDS_loader_from_pdb_dir::s_pdb_dir = "";

}} // namespace SBL::IO

#endif // SBL_IO_MDS_LOADERS_HPP_
