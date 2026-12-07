#pragma once

/** \file Unified_molecular_system_loader.hpp
    \brief Unified loader that dispatches to ESBTL (for PDB) or libcifpp (for CIF/mmCIF)
    \details
    This loader automatically selects the appropriate parser based on file extension:
    - .pdb, .ent → ESBTL (fast line-by-line parser)
    - .cif, .mmcif → libcifpp (CIF/mmCIF parser)
    
    Both parsers output the same SBL::CSB::Molecular_system format.
*/

#include <string>
#include <vector>
#include <memory>
#include <algorithm>
#include <filesystem>
#include <sstream>

#include <SBL/IO/Molecular_system_loader.hpp>
#include <SBL/IO/ESBTL_molecular_system_loader.hpp>

namespace SBL {
namespace IO {

/**
 * \brief Check if a file extension indicates a PDB format
 */
inline bool is_pdb_extension(const std::string& ext) {
    std::string lower_ext = ext;
    std::transform(lower_ext.begin(), lower_ext.end(), lower_ext.begin(), ::tolower);
    return (lower_ext == ".pdb" || lower_ext == ".ent");
}

/**
 * \brief Check if a file extension indicates a CIF/mmCIF format
 */
inline bool is_cif_extension(const std::string& ext) {
    std::string lower_ext = ext;
    std::transform(lower_ext.begin(), lower_ext.end(), lower_ext.begin(), ::tolower);
    return (lower_ext == ".cif" || lower_ext == ".mmcif");
}

/**
 * \brief Unified molecular system loader
 * 
 * Automatically dispatches to the appropriate parser:
 * - ESBTL for PDB files (faster)
 * - libcifpp for CIF/mmCIF files (required for mmCIF support)
 * 
 * Usage:
 * \code
 * SBL::IO::Unified_molecular_system_loader loader;
 * // ... set options ...
 * loader.load(verbose, std::cout);
 * auto& systems = loader.get_molecular_systems();
 * \endcode
 */
template<typename Molecular_system_ = Default_molecular_system>
class T_Unified_molecular_system_loader : public Loader_base
{
public:
    typedef Molecular_system_ Molecular_system;
    typedef T_Unified_molecular_system_loader<Molecular_system> Self;

    // The underlying loaders
    typedef T_Molecular_system_loader<Molecular_system> CIF_loader;
    typedef T_ESBTL_molecular_system_loader<Molecular_system> ESBTL_loader;

public:
    T_Unified_molecular_system_loader() = default;
    virtual ~T_Unified_molecular_system_loader() = default;

    boost::program_options::options_description add_options() override {
        // Add options from both loaders, but use a unified set
        boost::program_options::options_description options("Molecular system loader");
        options.add_options()
            ("filename,f",
                boost::program_options::value<std::vector<std::string>>(&m_loaded_file_paths),
                "Input file(s) - PDB (.pdb, .ent) or CIF (.cif, .mmcif)")
            ("water",
                boost::program_options::bool_switch(&m_loaded_water),
                "Load water molecules (default: false)")
            ("hetatoms",
                boost::program_options::bool_switch(&m_loaded_hetatoms),
                "Load hetero-atoms (default: false)")
            ("hydrogens",
                boost::program_options::bool_switch(&m_loaded_hydrogens),
                "Load hydrogen atoms (default: false)")
            ("auth-chains",
                boost::program_options::bool_switch(&m_auth_chains_option),
                "Use author chain IDs for mmCIF files (default)")
            ("no-auth-chains",
                boost::program_options::bool_switch(&m_no_auth_chains_option),
                "Use label chain IDs for mmCIF files; this option has no effect on PDB files")
            ("alternate,a",
                boost::program_options::value<char>(&m_loaded_alternate_selected)->default_value(' '),
                "Alternate location to use (default: first found)")
            ("occupancy-policy,p",
                boost::program_options::value<unsigned>(&m_loaded_occupancy_mode)->default_value(3),
                "Policy for atoms with multiple alternate positions: 1=all, 2=none, 3=max (default), 4=min.\n"
                "Atoms with only one position are always kept.")
            ("B-factor-limit,B",
                boost::program_options::value<double>(&m_loaded_b_factor_limit),
                "Temperature factor limit (default: no limit)")
            ("load-chains",
                boost::program_options::value<std::vector<std::string>>(&m_loaded_chains_option),
                "Chains to load using the selected mmCIF chain ID convention (e.g., A,B,C)")
            ("load-models",
                boost::program_options::value<std::vector<std::string>>(&m_loaded_models_option),
                "Models to load (e.g., 1,2,3)")
            ("use-esbtl",
                boost::program_options::bool_switch(&m_force_esbtl),
                "Force ESBTL parser for all files (PDB format only)")
            ("use-cifpp",
                boost::program_options::bool_switch(&m_force_cifpp),
                "Force libcifpp parser for all files");

        return options;
    }

    bool check_options(std::string& message) const override {
        if (m_loaded_file_paths.empty()) {
            message = "Error: You must provide at least one input file.";
            return false;
        }

        if (m_force_esbtl && m_force_cifpp) {
            message = "Error: Cannot force both ESBTL and libcifpp parsers.";
            return false;
        }

        if (m_auth_chains_option && m_no_auth_chains_option) {
            message = "Error: Options --auth-chains and --no-auth-chains are mutually exclusive.";
            return false;
        }

        if ((!m_loaded_chains.empty() && m_loaded_chains.size() != 1 && m_loaded_chains.size() != m_loaded_file_paths.size()) ||
            (!m_loaded_chains_option.empty() && m_loaded_chains_option.size() != 1 && m_loaded_chains_option.size() != m_loaded_file_paths.size())) {
            message = "Error: Chain selections must contain either one shared set or one set per input file.";
            return false;
        }

        for (const auto& fp : m_loaded_file_paths) {
            if (!std::filesystem::exists(fp)) {
                message = "Error: File does not exist: " + fp;
                return false;
            }
            
            std::filesystem::path p(fp);
            std::string ext = p.extension().string();
            
            if (m_force_esbtl && is_cif_extension(ext)) {
                message = "Error: Cannot use ESBTL parser for CIF files: " + fp;
                return false;
            }
        }

        return true;
    }

    bool load(unsigned verbose, std::ostream& out) override {
        std::string message;
        if (!check_options(message)) {
            std::cerr << message << std::endl;
            return false;
        }

        // Parse command-line chain/model options into internal format
        transfer_options();

        m_molecular_systems.clear();
        m_file_is_valid.clear();
        m_file_parser_used.clear();

        // Separate files by parser type
        std::vector<std::string> pdb_files;
        std::vector<size_t> pdb_indices;
        std::vector<std::string> cif_files;
        std::vector<size_t> cif_indices;

        for (size_t i = 0; i < m_loaded_file_paths.size(); ++i) {
            const auto& fp = m_loaded_file_paths[i];
            std::filesystem::path p(fp);
            std::string ext = p.extension().string();

            bool use_esbtl = false;
            if (m_force_esbtl) {
                use_esbtl = true;
            } else if (m_force_cifpp) {
                use_esbtl = false;
            } else {
                // Auto-detect based on extension
                use_esbtl = is_pdb_extension(ext);
            }

            if (use_esbtl) {
                pdb_files.push_back(fp);
                pdb_indices.push_back(i);
            } else {
                cif_files.push_back(fp);
                cif_indices.push_back(i);
            }
        }

        // Resize result vectors
        m_molecular_systems.resize(m_loaded_file_paths.size());
        m_file_is_valid.resize(m_loaded_file_paths.size(), false);
        m_file_parser_used.resize(m_loaded_file_paths.size(), "");

        // Load PDB files with ESBTL
        if (!pdb_files.empty()) {
            if (verbose) {
                out << "Loading " << pdb_files.size() << " PDB file(s) with ESBTL (fast parser)..." << std::endl;
            }
            
            ESBTL_loader esbtl_loader;
            configure_esbtl_loader(esbtl_loader, pdb_files, pdb_indices);
            esbtl_loader.load(verbose > 1, out);

            const auto& esbtl_systems = esbtl_loader.get_molecular_systems();
            const auto& esbtl_valid = esbtl_loader.are_files_valid();

            size_t system_index = 0;
            for (size_t j = 0; j < pdb_files.size(); ++j) {
                size_t i = pdb_indices[j];
                m_file_is_valid[i] = (j < esbtl_valid.size()) ? esbtl_valid[j] : false;
                if (m_file_is_valid[i] && system_index < esbtl_systems.size()) {
                    m_molecular_systems[i] = esbtl_systems[system_index++];
                }
                m_file_parser_used[i] = "ESBTL";
            }
        }

        // Load CIF files with libcifpp
        if (!cif_files.empty()) {
            if (verbose) {
                out << "Loading " << cif_files.size() << " CIF file(s) with libcifpp..." << std::endl;
            }
            
            CIF_loader cif_loader;
            configure_cif_loader(cif_loader, cif_files, cif_indices);
            cif_loader.load(verbose > 1, out);

            const auto& cif_systems = cif_loader.get_molecular_systems();
            const auto& cif_valid = cif_loader.are_files_valid();

            size_t system_index = 0;
            for (size_t j = 0; j < cif_files.size(); ++j) {
                size_t i = cif_indices[j];
                m_file_is_valid[i] = (j < cif_valid.size()) ? cif_valid[j] : false;
                if (m_file_is_valid[i] && system_index < cif_systems.size()) {
                    m_molecular_systems[i] = cif_systems[system_index++];
                }
                m_file_parser_used[i] = "libcifpp";
            }
        }

        if (verbose) {
            statistics(out);
        }

        return true;
    }

    std::string get_name() const override {
        return "SBL::IO::T_Unified_molecular_system_loader";
    }

    std::string get_output_prefix() const override {
        std::ostringstream oss;
        for (const auto& fp : m_loaded_file_paths) {
            std::filesystem::path p(fp);
            oss << "_f_" << p.stem().string() << "_";
        }
        return oss.str();
    }

    // Accessors
    const std::vector<std::shared_ptr<Molecular_system>>& get_molecular_systems() const {
        return m_molecular_systems;
    }

    const std::vector<bool>& are_files_valid() const {
        return m_file_is_valid;
    }

    const std::vector<std::string>& get_parser_used() const {
        return m_file_parser_used;
    }

    void statistics(std::ostream& out) const {
        out << "Unified Molecular System Loader Statistics:" << std::endl;
        out << "  Total files: " << m_loaded_file_paths.size() << std::endl;
        
        size_t esbtl_count = 0, cifpp_count = 0;
        for (const auto& parser : m_file_parser_used) {
            if (parser == "ESBTL") ++esbtl_count;
            else if (parser == "libcifpp") ++cifpp_count;
        }
        out << "  Loaded with ESBTL: " << esbtl_count << std::endl;
        out << "  Loaded with libcifpp: " << cifpp_count << std::endl;

        for (size_t i = 0; i < m_loaded_file_paths.size(); ++i) {
            out << "  [" << (i+1) << "] " << m_loaded_file_paths[i] 
                << " (" << m_file_parser_used[i] << ")"
                << (m_file_is_valid[i] ? " OK" : " FAILED") << std::endl;
        }
    }

protected:
    void configure_esbtl_loader(ESBTL_loader& loader, const std::vector<std::string>& files,
                                const std::vector<size_t>& file_indices) {
        loader.set_loaded_file_paths(files);
        loader.set_loaded_water(m_loaded_water);
        loader.set_loaded_hetatoms(m_loaded_hetatoms);
        loader.set_loaded_hydrogens(m_loaded_hydrogens);
        loader.set_loaded_alternate_selected(m_loaded_alternate_selected);
        loader.set_loaded_occupancy_mode(m_loaded_occupancy_mode);
        loader.set_loaded_b_factor_limit(m_loaded_b_factor_limit);
        
        // Pass parsed chain selections as one flat string per PDB file.
        if (!m_loaded_chains.empty()) {
            std::vector<std::string> chains_per_file;
            chains_per_file.reserve(files.size());
            for (size_t file_index : file_indices) {
                const std::vector<std::string>* selected_chains = nullptr;
                if (m_loaded_chains.size() == 1) {
                    selected_chains = &m_loaded_chains.front();
                } else if (file_index < m_loaded_chains.size()) {
                    selected_chains = &m_loaded_chains[file_index];
                }

                std::string flat_chains;
                if (selected_chains != nullptr) {
                    for (const auto& chain : *selected_chains) {
                        flat_chains += chain;
                    }
                }
                chains_per_file.push_back(flat_chains);
            }
            loader.set_loaded_chains_option(chains_per_file);
        }
        
        // Pass model number (ESBTL loads one model at a time)
        if (!m_loaded_models_option.empty() && !m_loaded_models_option[0].empty()) {
            try {
                unsigned model_num = std::stoul(m_loaded_models_option[0]);
                loader.set_model_number(model_num);
            } catch (...) {}
        }
    }

    void configure_cif_loader(CIF_loader& loader, const std::vector<std::string>& files,
                              const std::vector<size_t>& file_indices) {
        loader.set_loaded_file_paths(files);
        loader.set_loaded_water(m_loaded_water);
        loader.set_loaded_hetatoms(m_loaded_hetatoms);
        loader.set_loaded_hydrogens(m_loaded_hydrogens);
        loader.set_loaded_alternate_selected(m_loaded_alternate_selected);
        loader.set_loaded_occupancy_mode(m_loaded_occupancy_mode);
        loader.set_loaded_b_factor_limit(m_loaded_b_factor_limit);
        loader.set_auth_chains(m_auth_chains);
        
        // Pass parsed chain selections, preserving their original file indices.
        if (!m_loaded_chains.empty()) {
            std::vector<std::vector<std::string>> chains_per_file;
            chains_per_file.reserve(files.size());
            for (size_t file_index : file_indices) {
                if (m_loaded_chains.size() == 1) {
                    chains_per_file.push_back(m_loaded_chains.front());
                } else if (file_index < m_loaded_chains.size()) {
                    chains_per_file.push_back(m_loaded_chains[file_index]);
                } else {
                    chains_per_file.push_back({});
                }
            }
            loader.set_loaded_chains(chains_per_file);
        }
        
        // Pass model options (CIF uses per-file lists of model indices)
        if (!m_loaded_models_option.empty()) {
            std::vector<std::vector<std::size_t>> models_per_file;
            for (size_t i = 0; i < files.size(); ++i) {
                std::vector<std::size_t> models;
                for (const auto& m : m_loaded_models_option) {
                    try {
                        models.push_back(std::stoul(m));
                    } catch (...) {}
                }
                models_per_file.push_back(models);
            }
            loader.set_loaded_models(models_per_file);
        }
    }

protected:
    // Results - accessible to derived classes like T_Molecular_covalent_structure_loader
    std::vector<std::shared_ptr<Molecular_system>> m_molecular_systems;
    std::vector<bool> m_file_is_valid;
    std::vector<std::string> m_file_parser_used;

    // Options - accessible to derived classes
    std::vector<std::string> m_loaded_file_paths;
    std::vector<std::string> m_loaded_chains_option;
    std::vector<std::string> m_loaded_models_option;
    std::vector<std::vector<std::string>> m_loaded_chains;
    std::vector<std::vector<std::size_t>> m_loaded_models;
    bool m_loaded_water = false;
    bool m_loaded_hetatoms = false;
    bool m_loaded_hydrogens = false;
    char m_loaded_alternate_selected = ' ';
    unsigned m_loaded_occupancy_mode = 3;  // MAX by default (OP_MAX = 3)
    double m_loaded_b_factor_limit = std::numeric_limits<double>::max();  // No B-factor filtering by default
    bool m_force_esbtl = false;
    bool m_force_cifpp = false;
    bool m_auth_chains = true;
    bool m_auth_chains_option = false;
    bool m_no_auth_chains_option = false;
    bool m_transfered = false;

public:
    // Setters and getters for API compatibility with T_Molecular_system_loader
    void set_loaded_file_paths(const std::vector<std::string>& v) { m_loaded_file_paths = v; }
    const std::vector<std::string>& get_loaded_file_paths() const { return m_loaded_file_paths; }
    std::vector<std::string>& get_loaded_file_paths() { return m_loaded_file_paths; }

    void set_loaded_chains(const std::vector<std::vector<std::string>>& v) { m_loaded_chains = v; }
    const std::vector<std::vector<std::string>>& get_loaded_chains() const { return m_loaded_chains; }
    std::vector<std::vector<std::string>>& get_loaded_chains() { return m_loaded_chains; }

    void set_loaded_models(const std::vector<std::vector<std::size_t>>& v) { m_loaded_models = v; }
    const std::vector<std::vector<std::size_t>>& get_loaded_models() const { return m_loaded_models; }
    std::vector<std::vector<std::size_t>>& get_loaded_models() { return m_loaded_models; }

    void set_loaded_water(bool v) { m_loaded_water = v; }
    bool get_loaded_water() const { return m_loaded_water; }

    void set_loaded_hetatoms(bool v) { m_loaded_hetatoms = v; }
    bool get_loaded_hetatoms() const { return m_loaded_hetatoms; }

    void set_loaded_hydrogens(bool v) { m_loaded_hydrogens = v; }
    bool get_loaded_hydrogens() const { return m_loaded_hydrogens; }

    void set_loaded_alternate_selected(char v) { m_loaded_alternate_selected = v; }
    char get_loaded_alternate_selected() const { return m_loaded_alternate_selected; }

    void set_loaded_occupancy_mode(unsigned v) { m_loaded_occupancy_mode = v; }
    unsigned get_loaded_occupancy_mode() const { return m_loaded_occupancy_mode; }

    void set_loaded_b_factor_limit(double v) { m_loaded_b_factor_limit = v; }
    double get_loaded_b_factor_limit() const { return m_loaded_b_factor_limit; }

    void set_auth_chains(bool v) { m_auth_chains = v; }
    bool get_auth_chains() const { return m_auth_chains; }

    // Transfer options from command line format to internal format
    void transfer_options() {
        if (m_transfered)
            return;
        
        m_transfered = true;

        if (m_auth_chains_option) {
            m_auth_chains = true;
        } else if (m_no_auth_chains_option) {
            m_auth_chains = false;
        }

        // Parse chain options: "A,B,C" -> vector<string>{"A", "B", "C"}
        for (const auto& chain_str : m_loaded_chains_option) {
            std::vector<std::string> chain_list;
            std::stringstream ss(chain_str);
            std::string chain;
            while (std::getline(ss, chain, ',')) {
                chain_list.push_back(chain);
            }
            m_loaded_chains.push_back(chain_list);
        }

        // Parse model options: "1,2,3" -> vector<size_t>{1, 2, 3}
        for (const auto& model_str : m_loaded_models_option) {
            std::vector<std::size_t> model_list;
            std::stringstream ss(model_str);
            std::string model;
            while (std::getline(ss, model, ',')) {
                try {
                    model_list.push_back(std::stoul(model));
                } catch (...) {}
            }
            m_loaded_models.push_back(model_list);
        }
    }
};

// Convenience typedef
using Unified_molecular_system_loader = T_Unified_molecular_system_loader<>;

} // namespace IO
} // namespace SBL
