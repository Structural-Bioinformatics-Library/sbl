#pragma once

/** \file ESBTL_molecular_system_loader.hpp
    \brief Fast PDB file loader using ESBTL, outputting SBL::CSB::Molecular_system
    \details
    This loader uses the ESBTL library for fast PDB parsing.
    ESBTL performs direct line-by-line text parsing which is significantly
    faster than the generic CIF parser for PDB files.
    
    The loader reads ESBTL::Molecular_system and converts it to 
    SBL::CSB::Molecular_system for unified downstream processing.
*/

#include <vector>
#include <memory>
#include <string>
#include <set>
#include <fstream>
#include <cassert>
#include <sstream>
#include <limits>

#include <boost/filesystem.hpp>
#include <boost/program_options.hpp>

// ESBTL headers
#include <ESBTL/default.h>
#include <ESBTL/CGAL/EPIC_kernel_with_atom.h>
#include <ESBTL/line_reader_with_info.h>

// SBL headers
#include <SBL/IO/Loader_base.hpp>
#include <SBL/CSB/Molecular_system.h>
#include <SBL/CSB/Default_system_items.hpp>

namespace SBL {
namespace IO {

/**
 * \brief Fast PDB file loader using ESBTL
 * 
 * This loader provides fast PDB parsing using ESBTL's optimized line reader.
 * It outputs SBL::CSB::Molecular_system objects that are compatible with
 * the rest of the SBL infrastructure.
 * 
 * \tparam SBLMolecularSystem The SBL molecular system type (default: standard Molecular_system)
 * \tparam ESBTLMolecularSystem The ESBTL molecular system type used internally
 * \tparam PDBLineFormat The PDB line format parser
 */
template <
    typename SBLMolecularSystem = CSB::Molecular_system<CSB::Default_system_items, CGAL::Simple_cartesian<double>::Point_3>,
    typename ESBTLMolecularSystem = ESBTL::Molecular_system<ESBTL::Default_system_items, ESBTL::CGAL::EPIC_kernel_with_atom::Point_3>,
    typename PDBLineFormat = ESBTL::PDB::Line_format<>
>
class T_ESBTL_molecular_system_loader : public Loader_base
{
public:
    typedef T_ESBTL_molecular_system_loader<SBLMolecularSystem, ESBTLMolecularSystem, PDBLineFormat> Self;
    typedef SBLMolecularSystem Molecular_system;
    typedef ESBTLMolecularSystem ESBTL_molecular_system;
    typedef typename ESBTL_molecular_system::Model ESBTL_model;

private:
    // Occupancy policies from ESBTL
    typedef ESBTL::No_occupancy_policy<PDBLineFormat>           No_occupancy_policy;
    typedef ESBTL::Accept_all_occupancy_policy<PDBLineFormat>   Accept_all_occupancy_policy;
    typedef ESBTL::Accept_none_occupancy_policy<PDBLineFormat>  Accept_none_occupancy_policy;
    typedef ESBTL::Max_occupancy_policy<PDBLineFormat>          Max_occupancy_policy;
    typedef ESBTL::Min_occupancy_policy<PDBLineFormat>          Min_occupancy_policy;

    typedef ESBTL::All_atom_system_builder<ESBTLMolecularSystem> All_atom_system_builder;

    enum Occ_pol {
        OP_ALL = 1,
        OP_NONE = 2,
        OP_MAX = 3,
        OP_MIN = 4
    };

    // Line selector for filtering atoms
    struct Is_loaded_atom {
        bool m_no_load_water;
        bool m_load_hydrogen;
        bool m_load_heteroatom;
        std::string m_loaded_chains;
        double m_b_factor_limit;

        Is_loaded_atom(bool no_load_water, bool load_hydrogen, bool load_heteroatom,
                       double b_factor_limit, const std::string& loaded_chains = "")
            : m_no_load_water(no_load_water),
              m_load_hydrogen(load_hydrogen),
              m_load_heteroatom(load_heteroatom),
              m_loaded_chains(loaded_chains),
              m_b_factor_limit(b_factor_limit)
        {}

        template <class Atom>
        bool operator()(const Atom& atom) const {
            bool keep = true;

            if (!m_loaded_chains.empty() && 
                (m_loaded_chains.find_first_of(ESBTL::get_chain_identifier(atom)) == std::string::npos)) {
                keep = false;
            }

            if (ESBTL::is_water(atom) && m_no_load_water) {
                keep = false;
            }

            if (ESBTL::is_hydrogen(atom) && !m_load_hydrogen) {
                keep = false;
            }

            if (!ESBTL::is_water(atom) && !ESBTL::is_hydrogen(atom) && 
                atom.first.is_hetatm() && !m_load_heteroatom) {
                keep = false;
            }

            if (ESBTL::get_temperature_factor(atom) > m_b_factor_limit) {
                keep = false;
            }

            return keep;
        }
    };

    typedef ESBTL::Generic_line_selector<Is_loaded_atom> PDB_line_selector;

public:
    T_ESBTL_molecular_system_loader() : Loader_base() {}
    
    virtual ~T_ESBTL_molecular_system_loader() {
        m_molecular_systems.clear();
    }

    // ============== Loader_base interface ==============

    boost::program_options::options_description add_options() override {
        boost::program_options::options_description options("ESBTL PDB loader (fast)");
        options.add_options()
            ("filename,f",
                boost::program_options::value<std::vector<std::string>>(&m_loaded_file_paths),
                "PDB file path(s).")
            ("water",
                boost::program_options::bool_switch(&m_loaded_water),
                "Load water molecules (default is false).")
            ("hetatoms",
                boost::program_options::bool_switch(&m_loaded_hetatoms),
                "Load hetero-atoms (default is false).")
            ("hydrogens",
                boost::program_options::bool_switch(&m_loaded_hydrogens),
                "Load hydrogens (default is false).")
            ("alternate,a",
                boost::program_options::value<char>(&m_loaded_alternate_selected),
                "Alternate coordinates: alternative to be used (default: first found).")
            ("occupancy-policy,p",
                boost::program_options::value<unsigned>(&m_loaded_occupancy_mode),
                "Selection policy for atoms with multiple alternate positions.\n"
                "  1 = all, 2 = none, 3 = max (default), 4 = min\n"
                "  Atoms with only one position are always kept.")
            ("B-factor-limit,B",
                boost::program_options::value<double>(&m_loaded_b_factor_limit),
                "Threshold for temperature factors (default: 80).")
            ("load-chains",
                boost::program_options::value<std::vector<std::string>>(&m_loaded_chains_option),
                "Chains to load (e.g., A,B,C).")
            ("model-number",
                boost::program_options::value<unsigned>(&m_model_number),
                "Model number to load (default: 1, for NMR structures).");

        return options;
    }

    bool check_options(std::string& message) const override {
        if (m_loaded_file_paths.empty()) {
            message = "Error in " + get_name() + ": You must provide at least one PDB file.";
            return false;
        }

        for (const auto& fp : m_loaded_file_paths) {
            if (!boost::filesystem::exists(fp)) {
                message = "Error in " + get_name() + ": File does not exist: " + fp;
                return false;
            }
        }

        if (m_loaded_occupancy_mode > 5) {
            message = "Error in " + get_name() + ": Invalid occupancy mode (must be 1-5).";
            return false;
        }

        return true;
    }

    bool load(unsigned verbose, std::ostream& out) override {
        std::string message;
        if (!check_options(message)) {
            std::cerr << message << std::endl;
            return false;
        }

        m_molecular_systems.clear();
        m_file_is_valid.clear();

        for (size_t i = 0; i < m_loaded_file_paths.size(); ++i) {
            const std::string& fp = m_loaded_file_paths[i];
            
            // Get chains to load for this file
            std::string chains_to_load = "";
            if (!m_loaded_chains_option.empty() && i < m_loaded_chains_option.size()) {
                chains_to_load = m_loaded_chains_option[i];
            }

            // Load with ESBTL
            std::vector<ESBTL_molecular_system> esbtl_systems;
            bool ok = load_with_esbtl(fp, esbtl_systems, chains_to_load);
            
            if (ok && !esbtl_systems.empty()) {
                // Convert ESBTL system to SBL system
                auto sbl_system = convert_esbtl_to_sbl(esbtl_systems[0], chains_to_load);
                m_molecular_systems.push_back(sbl_system);
                m_file_is_valid.push_back(true);
            } else {
                m_file_is_valid.push_back(false);
            }
        }

        if (verbose) {
            statistics(out);
        }

        return true;
    }

    std::string get_name() const override {
        return "SBL::IO::T_ESBTL_molecular_system_loader";
    }

    std::string get_output_prefix() const override {
        std::ostringstream oss;
        for (const auto& fp : m_loaded_file_paths) {
            boost::filesystem::path p(fp);
            oss << "_f_" << p.stem().string() << "_";
        }
        return oss.str();
    }

    // ============== Accessors ==============

    const std::vector<std::shared_ptr<Molecular_system>>& get_molecular_systems() const {
        return m_molecular_systems;
    }

    const std::vector<bool>& are_files_valid() const {
        return m_file_is_valid;
    }

    void statistics(std::ostream& out) const {
        out << "ESBTL PDB Loader Statistics:" << std::endl;
        out << "  Files loaded: " << m_molecular_systems.size() << std::endl;
        for (size_t i = 0; i < m_molecular_systems.size(); ++i) {
            out << "  File " << (i+1) << ": " << m_loaded_file_paths[i] << std::endl;
            if (m_file_is_valid[i]) {
                auto& sys = m_molecular_systems[i];
                out << "    Models: " << sys->number_of_models() << std::endl;
            } else {
                out << "    (invalid)" << std::endl;
            }
        }
    }

private:
    // Load a single PDB file using ESBTL
    bool load_with_esbtl(const std::string& filename, 
                         std::vector<ESBTL_molecular_system>& systems,
                         const std::string& loaded_chains) {
        
        Is_loaded_atom is_loaded(
            !m_loaded_water,           // no_load_water (inverted)
            m_loaded_hydrogens,
            m_loaded_hetatoms,
            m_loaded_b_factor_limit,
            loaded_chains
        );

        PDB_line_selector selector(is_loaded);
        All_atom_system_builder builder(systems, selector.max_nb_systems());
        
        ESBTL::Line_reader_with_info<PDBLineFormat, PDB_line_selector, All_atom_system_builder> 
            reader(selector, builder);

        bool reading_ok = false;
        switch (static_cast<Occ_pol>(m_loaded_occupancy_mode)) {
            case OP_ALL:
                reading_ok = reader.template read<ESBTL::ASCII>(
                    filename, Accept_all_occupancy_policy(), m_loaded_alternate_selected);
                break;
            case OP_NONE:
                reading_ok = reader.template read<ESBTL::ASCII>(
                    filename, Accept_none_occupancy_policy(), m_loaded_alternate_selected);
                break;
            case OP_MAX:
                reading_ok = reader.template read<ESBTL::ASCII>(
                    filename, Max_occupancy_policy(), m_loaded_alternate_selected);
                break;
            case OP_MIN:
                reading_ok = reader.template read<ESBTL::ASCII>(
                    filename, Min_occupancy_policy(), m_loaded_alternate_selected);
                break;
        }

        return reading_ok;
    }

    // Convert ESBTL::Molecular_system to SBL::CSB::Molecular_system. loaded_chains: the chains loaded (all if empty)
    std::shared_ptr<Molecular_system> convert_esbtl_to_sbl(const ESBTL_molecular_system& esbtl_sys, const std::string& loaded_chains) {
        auto sbl_sys = std::make_shared<Molecular_system>(esbtl_sys.index(), esbtl_sys.name());
        sbl_sys->alternate_location() = esbtl_sys.alternate_location();

        // Iterate over models
        for (auto model_it = esbtl_sys.models_begin(); model_it != esbtl_sys.models_end(); ++model_it) {
            const auto& esbtl_model = *model_it;
            auto& sbl_model = sbl_sys->get_or_create_model(esbtl_model.model_number());

            // Iterate over chains
            for (auto chain_it = esbtl_model.chains_begin(); chain_it != esbtl_model.chains_end(); ++chain_it) {
                const auto& esbtl_chain = *chain_it;
                auto& sbl_chain = sbl_model.get_or_create_chain(esbtl_chain.chain_identifier());

                // Iterate over residues
                for (auto res_it = esbtl_chain.residues_begin(); res_it != esbtl_chain.residues_end(); ++res_it) {
                    const auto& esbtl_res = *res_it;
                    // SBL signature: get_or_create_residue(resname, ressn, insc)
                    auto& sbl_res = sbl_chain.get_or_create_residue(
                        esbtl_res.residue_name(),
                        esbtl_res.residue_sequence_number(),
                        esbtl_res.insertion_code()
                    );

                    // Iterate over atoms
                    for (auto atom_it = esbtl_res.atoms_begin(); atom_it != esbtl_res.atoms_end(); ++atom_it) {
                        const auto& esbtl_atom = *atom_it;
                        
                        typename Molecular_system::Atom sbl_atom(
                            esbtl_atom.x(), esbtl_atom.y(), esbtl_atom.z(), &sbl_res);
                        
                        sbl_atom.is_hetatm() = esbtl_atom.is_hetatm();
                        sbl_atom.atom_serial_number() = esbtl_atom.atom_serial_number();
                        sbl_atom.atom_name() = esbtl_atom.atom_name();
                        sbl_atom.alternate_location() = esbtl_atom.alternate_location();
                        sbl_atom.occupancy() = esbtl_atom.occupancy();
                        sbl_atom.temperature_factor() = esbtl_atom.temperature_factor();
                        sbl_atom.element() = esbtl_atom.element();
                        sbl_atom.charge() = esbtl_atom.charge();

                        sbl_res.add_atom(esbtl_atom.atom_serial_number(), sbl_atom);
                    }
                }
            }
        }

        // The SS bonds read by ESBTL (SSBOND records), as the libcifpp path adds them (T_Molecular_system_loader):
        // without them, no disulfide bond is created (bug B35 of Molecular_potential_energy). ESBTL does not keep
        // their insertion codes.
        std::size_t ss_i = 0;
        for (auto it = esbtl_sys.ss_bonds_begin(); it != esbtl_sys.ss_bonds_end(); ++it) {
            if (!loaded_chains.empty() && (loaded_chains.find(it->first_residue_chain()) == std::string::npos ||
                                           loaded_chains.find(it->second_residue_chain()) == std::string::npos))
                continue;
            sbl_sys->add_ss_bond(typename Molecular_system::SS_bond(sbl_sys.get(), ss_i++,
                it->first_residue_name(), it->first_residue_chain(), it->first_residue_id(), ' ',
                it->second_residue_name(), it->second_residue_chain(), it->second_residue_id(), ' '));
        }

        return sbl_sys;
    }

public:
    // Setters for programmatic configuration
    void set_loaded_file_paths(const std::vector<std::string>& v) { m_loaded_file_paths = v; }
    void set_loaded_chains_option(const std::vector<std::string>& v) { m_loaded_chains_option = v; }
    void set_loaded_water(bool v) { m_loaded_water = v; }
    void set_loaded_hetatoms(bool v) { m_loaded_hetatoms = v; }
    void set_loaded_hydrogens(bool v) { m_loaded_hydrogens = v; }
    void set_loaded_alternate_selected(char v) { m_loaded_alternate_selected = v; }
    void set_loaded_occupancy_mode(unsigned v) { m_loaded_occupancy_mode = v; }
    void set_loaded_b_factor_limit(double v) { m_loaded_b_factor_limit = v; }
    void set_model_number(unsigned v) { m_model_number = v; }

private:
    // Output data
    std::vector<std::shared_ptr<Molecular_system>> m_molecular_systems;
    std::vector<bool> m_file_is_valid;

    // Options
    std::vector<std::string> m_loaded_file_paths;
    std::vector<std::string> m_loaded_chains_option;
    bool m_loaded_water = false;
    bool m_loaded_hetatoms = false;
    bool m_loaded_hydrogens = false;
    char m_loaded_alternate_selected = ' ';
    unsigned m_loaded_occupancy_mode = OP_MAX;  // Default to max occupancy
    double m_loaded_b_factor_limit = std::numeric_limits<double>::max();  // No B-factor filtering by default 
    unsigned m_model_number = 1;
};

// Convenience typedef
using ESBTL_molecular_system_loader = T_ESBTL_molecular_system_loader<>;

} // namespace IO
} // namespace SBL
