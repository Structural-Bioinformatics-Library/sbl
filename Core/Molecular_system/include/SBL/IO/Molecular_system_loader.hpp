#pragma once

/** \file Molecular_system_loader.hpp
    \brief Loader for molecular systems from MMCIF / PDB files wrapping libcifpp library
    \details
    <b>Namespace</b>: IO\n
    <b>Dependency level</b>: 0\n
    <b>Dependency list</b>: None\n
    <b>External Dependency list</b> : None\n
*/

#include <cif++.hpp>

#include <CGAL/Simple_cartesian.h>

#include <algorithm>
#include <cctype>
#include <locale>
#include <sstream>
#include <stdexcept>
#include <SBL/IO/Loader_base.hpp>
#include <SBL/IO/Occupancy_policy.h>

#include <SBL/CSB/Molecular_system.h>
#include <SBL/CSB/Default_system_items.hpp>

#include <SBL/CSB/macros.h>

namespace SBL {
  namespace IO {
    typedef CSB::Molecular_system<CSB::Default_system_items, CGAL::Simple_cartesian<double>::Point_3> Default_molecular_system;

    /*!
      \sbl_add_package_main_class{Molecular_system,
      \class T_Molecular_system_loader,
      \brief Class for loading molecular systems,
      \details This class provides functionality for loading molecular systems using various options.
      The requirements on the files are the following :
      \li Cartesian coordinates x\, y\, z : while it could make sense in a SBL::IO::T_Molecular_covalent_structure_loader to not have any cartesian coordinate\, for a molecular system it is of no sense\, since Molecular_atom need to be positioned
      \li Ids : atom serial number must be provided. It should not be strickly required as one could infer a meaningful implicit sequence of ordered serial numbers. Espcially if no alternate locations are provided\, or all occupancy factors are equal to 1. Since it would lead to heavy checks in any but these cases\, atom serial numbers are required in the file.
      \li Chain ids\, residue ids : they are also required to build a Molecular_system.
      \li If alternate locations are provided\, occupancy factors must as well be provided.
      The various options act as filters on the atoms / heteroatoms to load.
      If no model id are provided\, all models are loaded.
      If no chain id are provided\, all chains are loaded.
      Residues for which all atoms have been filtered are not added to the molecular system.
      Chains for which all residues have been filtered are not added to the molecular system.
      Models for which all chains have been filtered is still added to the molecular system.
      \tparam Molecular_system_ The type of molecular system to load
      }
     */
    template<typename Molecular_system_ = Default_molecular_system>
    class T_Molecular_system_loader : public Loader_base
    {
    public:
      typedef Molecular_system_ Molecular_system;
      typedef T_Molecular_system_loader<Molecular_system> Self;

    public:
      /*!
       * @brief Default constructor.
       */
      T_Molecular_system_loader(void);

      /*!
       * @brief Destructor.
       */
      virtual ~T_Molecular_system_loader(void);

    public:
      /*!
       * \copydoc SBL::Modules::T_Module_option_description::add_options
       * @brief Adds options specific to the molecular system loader to the option parser and also as command line arguments.
       */
      virtual boost::program_options::options_description add_options(void) override;
      /*!
       * \copydoc SBL::Modules::T_Module_option_description::check_options
       */
      virtual bool check_options(std::string& message) const override;
      /*!
       * \copydoc SBL::Modules::T_Module_option_description::transfer_options
       */
      void transfer_options(void);

      /*!
       * \copydoc SBL::Modules::T_Module_option_description::get_output_prefix
       */
      std::string get_output_prefix(void) const override;
      /*!
       * \copydoc SBL::IO::Loader_base::load
       * @brief Loads the molecular systems.
       * This function loads the molecular systems based on the specified options.
       * Returns false if the options are not consistent with each other.
       * Returns true otherwise, even if a filepath is incorrect.
       *
       * May trigger runtime error for malformed files.
       */
      bool load(unsigned verbose, std::ostream& out) override;
      /*!
       * \copydoc SBL::IO::Loader_base::get_name
       */
      std::string get_name(void) const override;
      /*!
       * @brief Retrieves the molecular systems loaded from the PDB / mmCIF file(s).
       * This function returns a constant reference to the vector containing the molecular systems loaded from the PDB file(s).
       * @return A constant reference to the vector of booleans
       */
      inline const std::vector<std::shared_ptr<Molecular_system>>& get_molecular_systems(void) const;

      /*!
       * \brief Tells whether a loaded file led to the construction of a Molecular_system
       * \details To be accessed after load is called.
       * \returns A constant reference to the vector of molecular systems.
       */
      const std::vector<bool>& are_files_valid() const;

      /*!
       * @brief Prints statistics about the loaded PDB files.
       * This function prints statistics about the loaded PDB files, including the number of files, their details, and various counts related to the loaded molecular systems.
       * @param out The output stream to which the statistics will be printed.
       */
      void statistics(std::ostream& out) const;
      /*!
       * @brief Performs validity / sanity checks on the loaded PDB file.
       * It notably controls that each residue as a Calpha, and identify missing residues in the sequence.
       * As it returns void, it is only interesting as an informational purpose.
       */
      void check_validity(void) const;

    public:
      //! \brief Provide a list of file paths to load, pdb and cif formats and are accepted, as well as these format compressed to gz / tar.gz.
      SET_AND_GET(loaded_file_paths, std::vector<std::string>);
      //! \brief By default, all chains are loaded for all files
      //! For each file, one can select a different subset of chains, which will be the same for all possible models extracted from the file.
      //! If no chain is provided for a given file, then all chains are loaded.
      //! The hypothesis is that if the user doesn't want to load any chain, it's better not to add the file at all.
      SET_AND_GET(loaded_chains, std::vector<std::vector<std::string>>);
      //! \brief By default, all models are loaded for all files.
      //! For each file, one can select a different subset of models.
      //! If no model id provided for a given file, then all models are loaded.
      //! The hypothesis is that if the user doesn't want to load any model, it's better not to add the file at all.
      SET_AND_GET(loaded_models, std::vector<std::vector<std::size_t>>);
      //! \brief By default, the water molecules are not loaded. Associated atoms are filtered.
      //! To load water molecules is set to true (even if loaded_hetatoms is set to false), if set to false, water molecules are not loaded (even if loaded_hetatoms is set to true)
      SET_AND_GET(loaded_water, bool);
      //! \brief By default, hetero atoms are not loaded. These are filtered.
      SET_AND_GET(loaded_hetatoms, bool);
      //! \brief By default, hydrogen atoms are not loaded. These are filtered.
      SET_AND_GET(loaded_hydrogens, bool);
      //! \brief By default, the occupancy policy is set to MAX.
      SET_AND_GET(loaded_occupancy_mode, unsigned);
      //! \brief By default, the alternate atom is chosen according to the occupancy policy. If specified, the alternate atom with alternate_selected charater will be selected.
      SET_AND_GET(loaded_alternate_selected, char);
      //! \brief By default, there is no limit to the b_factor (double numeric limit). Hence, by default, no atom is filtered according to this property.
      SET_AND_GET(loaded_b_factor_limit, double);
      //! \brief By default, no check is realized on the molecular systems.
      SET_AND_GET(pdb_checker, unsigned);
      //! \brief For mmCIF files, use author chain IDs by default. If false, use label chain IDs. This option has no effect on PDB files.
      SET_AND_GET(auth_chains, bool);

    protected:
      /*!
       * @brief Loads the molecular systems from the specified files taking into account all the provided options.
       */
      void load_molecular_systems(void);
      /*!
       * @brief Deletes instances of molecular systems allocated by the loader
       */
      void delete_molecular_systems(void);
      /*!
     * @brief Adds a CIF atom or hetatom to a SBL residue.
     * This function adds a CIF atom or hetatom to a SBL residue.
     * @param cif_atom The CIF atom to be added.
     * @param sbl_residue The SBL residue to which the CIF atom / hetatom will be added.
     * @param is_hetatm flag indicating whether the atom is a heteroatom.
     */
      void add_cif_atom_to_sbl_residue(const cif::mm::atom& cif_atom, typename Molecular_system::Residue& sbl_residue, bool is_hetatm);

      void print_exception(const std::exception& e, int level =  0);

    protected:
      std::vector<std::shared_ptr<Molecular_system>> m_molecular_systems;

    private:
      std::vector<std::string> m_loaded_chains_option = {};
      std::vector<std::string> m_loaded_models_option = {};
      bool m_transfered = false; // to be done once in transfer_options()
      
    protected:
      std::vector<std::string> m_loaded_file_paths = {};
      std::vector<std::vector<std::string>> m_loaded_chains = {};
      std::vector<std::vector<std::size_t>> m_loaded_models = {};
      bool m_loaded_water = false;
      bool m_loaded_hetatoms = false;
      bool m_loaded_hydrogens = false;
      char m_loaded_alternate_selected = ' ';
      unsigned m_loaded_occupancy_mode = OP_MAX;
      double m_loaded_b_factor_limit = std::numeric_limits<double>::max();
      unsigned m_pdb_checker = 0;
      bool m_auth_chains = true;
      bool m_auth_chains_option = false;
      bool m_no_auth_chains_option = false;

    protected:
      std::vector<bool>        m_file_exist;
      //! Number of files that were discarded because they did not exhibit the minimum set of required variables
      std::vector<bool>        m_file_is_valid;
      //! Number of actually discarded atoms for each loaded PDB file (not the sum of all discarded atoms in each category).
      std::vector<std::size_t> m_atm_discarded;
      //! Number of discarded atom for not beeing in loaded models.
      std::vector<std::size_t> m_model_discarded;
      //! Number of discarded atom for not beeing in loaded chains.
      std::vector<std::size_t> m_chain_discarded;
      //! Number of discarded atom for having a too great B factor for each loaded PDB file.
      std::vector<std::size_t> m_temp_discarded;
      //! Number of discarded hetero-atoms for each loaded PDB file.
      std::vector<std::size_t> m_htm_discarded;
      //! Number of discarded water atoms for each loaded PDB file.
      std::vector<std::size_t> m_hoh_discarded;
      //! Number of discarded hydrogens for each loaded PDB file.
      std::vector<std::size_t> m_h_discarded;
      //! Number of discarded alternate location atoms for each loaded PDB file.
      std::vector<std::size_t> m_alt_discarded;

      std::vector<std::set<char>>           m_altlocs;
      std::vector<std::vector<std::string>> m_atoms_not_full_occupancy;
      std::vector<int>                      m_atoms_null_occupancy;
      std::vector<char>                     m_selected_altlocs;
    };

// Implementation
//i===============================================================================

    template <typename Molecular_system_>
    void T_Molecular_system_loader<Molecular_system_>::add_cif_atom_to_sbl_residue(const cif::mm::atom& cif_atom, typename Molecular_system_::Residue& sbl_residue, bool is_hetatm)
    {
      // The coordinates as written in the file, read as doubles: get_property_float of libcifpp rounds them
      // to floats (-0.491 became -0.49099999666). A stream with the classic locale does not depend on the
      // global locale, unlike std::stod; std::from_chars of a double is missing from libc++ before LLVM 20.
      std::string id = cif_atom.get_property("id");
      auto to_double = [&](const char* name) {
        const std::string text = cif_atom.get_property(name);
        std::istringstream stream(text);
        stream.imbue(std::locale::classic());
        double value = 0;
        stream >> std::noskipws >> value;
        if(stream.fail() || !stream.eof())
          throw std::runtime_error(std::string("Molecular_system_loader: the ") + name + " of the atom " + id + " is not a number: '" + text + "'");
        return value;
      };
      // Atom can be constructed with double type, since it inherits Point_3 / Point_d and converters from double are provided
      double x = to_double("Cartn_x");
      double y = to_double("Cartn_y");
      double z = to_double("Cartn_z");

      double occ = cif_atom.get_property_float("occupancy");
      std::string a_id = cif_atom.get_property("label_atom_id");
      std::string a_alt_id = cif_atom.get_property("label_alt_id");
      std::string temp = cif_atom.get_property("B_iso_or_equiv");
      int charge = cif_atom.get_property_int("pdbx_formal_charge");
      std::string symbol = cif_atom.get_property("type_symbol");

      typename Molecular_system_::Atom atom(x, y, z, &sbl_residue);
      atom.is_hetatm() = is_hetatm;
      atom.atom_serial_number() = std::stoi(id);
      atom.atom_name() = a_id;
      atom.alternate_location() = (a_alt_id == "") ? ' ' :  a_alt_id[0];
      atom.occupancy() = occ;
      atom.temperature_factor() = std::stod(temp);
      atom.element() = symbol;
      atom.charge() = charge;

      sbl_residue.add_atom(std::stoi(id), atom);

      return;
    }

    template<typename Molecular_system_>
    T_Molecular_system_loader<Molecular_system_>::T_Molecular_system_loader()
    {};

    template<typename Molecular_system_>
    T_Molecular_system_loader<Molecular_system_>::~T_Molecular_system_loader() {
      this->delete_molecular_systems();
    };

    template<typename Molecular_system_>
    void T_Molecular_system_loader<Molecular_system_>::delete_molecular_systems() {
      m_molecular_systems.clear();
    }

    template <class Molecular_system_>
    boost::program_options::options_description
    T_Molecular_system_loader<Molecular_system_>::add_options(void) {
      boost::program_options::options_description options("Molecular system loader");
      options.add_options()
          ("filename,f",
              boost::program_options::value<std::vector<std::string> >(&m_loaded_file_paths),
              "PDB/mmCIF file path.")
          ("auth-chains",
              boost::program_options::bool_switch(&this->m_auth_chains_option),
              "Use author chain IDs for mmCIF files (default).")
          ("no-auth-chains",
              boost::program_options::bool_switch(&this->m_no_auth_chains_option),
              "Use label chain IDs for mmCIF files. This option has no effect on PDB files.")
          ("water",                            boost::program_options::bool_switch(&this->m_loaded_water),
              "Load water molecules (default is false).")
          ("hetatoms",                            boost::program_options::bool_switch(&this->m_loaded_hetatoms),
              "Load hetero-atoms (default is false).")
          ("hydrogens",                            boost::program_options::bool_switch(&this->m_loaded_hydrogens),
              "Load hydrogens (default is false).")
          ("alternate,a",                            boost::program_options::value<char>(&this->m_loaded_alternate_selected),
              "Alternate coordinates: alternative to be used (default is : first found is used).")
          ("occupancy-policy,p",                         boost::program_options::value<unsigned>(&this->m_loaded_occupancy_mode),
              "Selection policy for atoms with multiple alternate positions.\nAllowed values are:\n -p 1 (all) \n -p 2 (none)\n -p 3 (max, default)\n -p 4 (min)\nAtoms with only one position are always kept.\n")
          ("B-factor-limit,B",                            boost::program_options::value<double>(&this->m_loaded_b_factor_limit),
              "Threshold for temperature factors (default max value is 80).")
          ("load-chains",
              boost::program_options::value<std::vector<std::string>>(&this->m_loaded_chains_option),
              "Subsets of chains to be loaded, one subset for each file, using the selected mmCIF chain ID convention. (format: A,B,C,...)")
          ("load-models",
              boost::program_options::value<std::vector<std::string>>(&this->m_loaded_models_option),
              "Subset of models to be loaded, one subset for each file. (format: 1,2,3,...)")
          ("pdb-checker",                            boost::program_options::value<unsigned>(&this->m_pdb_checker),
              "Checks if the PDB is coherent. Allowed values are:\n 0 (no check, default) \n 1 (warning)\n 2 (error)");

      return options;
    }

    template <class Molecular_system_>
    bool     T_Molecular_system_loader<Molecular_system_>::
    check_options(std::string& message) const {
      bool are_options_valid = true;

      if (m_loaded_file_paths.empty()) {
        message += " You have to provide a input file name.";
        are_options_valid = false;
      }

      if (m_loaded_occupancy_mode > 5) {
        message += " You have to specify a valid occupancy mode.";
        are_options_valid = false;
      }

      if (m_auth_chains_option && m_no_auth_chains_option) {
        message += " Options --auth-chains and --no-auth-chains are mutually exclusive.";
        are_options_valid = false;
      }

      // Ensures that the chains to load, if provided, are provided for all files
      if (!m_loaded_chains_option.empty()) {
        if (m_loaded_chains_option.size() != m_loaded_file_paths.size()) {
          message += " If chains are provided, the number of sets of chains must match the number of files.";
          are_options_valid = false;
        }
      }
      // Also check if chains were set via API (not just command-line option)
      if (!m_loaded_chains.empty()) {
        if (m_loaded_chains.size() != m_loaded_file_paths.size()) {
          message += " If chains are provided, the number of sets of chains must match the number of files.";
          are_options_valid = false;
        }
      }
      // Ensures that the models to load, if provided, are provided for all files
      if (!m_loaded_models_option.empty()) {
        if (m_loaded_models_option.size() != m_loaded_file_paths.size()) {
          message += " If model ids are provided, the number of sets of model ids must match the number of files.";
          are_options_valid = false;
        }
      }
      // Also check if models were set via API (not just command-line option)
      if (!m_loaded_models.empty()) {
        if (m_loaded_models.size() != m_loaded_file_paths.size()) {
          message += " If model ids are provided, the number of sets of model ids must match the number of files.";
          are_options_valid = false;
        }
      }

      if (!are_options_valid) {
        message = "Error in " + this->get_name() + ": " + message;
      }

      return are_options_valid;
    }

    template <class Molecular_system_>
    bool
    T_Molecular_system_loader<Molecular_system_>::
    load(unsigned verbose, std::ostream& out) {
      std::string message;
      if(!this->check_options(message)) {
        std::cerr << message << std::endl;
        return false;
      }

      this->delete_molecular_systems();
      this->load_molecular_systems();

      if(m_pdb_checker > 0) {
        if(verbose) {
          out << "Checking PDB file..." << std::endl;
        }
        this->check_validity();
      }

      if(verbose) {
        this->statistics(out);
      }

      return true;
    }

    //Finish constructing loaded chains/models attribute from options
    // For chains and models: values are stored in the tmp data members 
    // m_loaded_chains_option and m_loaded_models_option before being moved to the final DS upon parsing
    template <class Molecular_system_>
    void T_Molecular_system_loader<Molecular_system_>::
    transfer_options(void) {

      if (m_transfered)
	return;
      
      m_transfered = true; // set tag to avoid redoing it

      if (m_auth_chains_option) {
        m_auth_chains = true;
      } else if (m_no_auth_chains_option) {
        m_auth_chains = false;
      }

      std::vector<std::string>::iterator it;
      
      for (it = this->m_loaded_chains_option.begin(); it != this->m_loaded_chains_option.end(); it++){
        std::vector<std::string> chain_list = {};
        std::stringstream ss(*it);

        while (!ss.eof()){
          std::string chain;
          std::getline(ss, chain, ',');
          chain_list.push_back(chain);
        }

        this->m_loaded_chains.push_back(chain_list);
      }// loaded chains

      for (it = this->m_loaded_models_option.begin(); it != this->m_loaded_models_option.end(); it++){
        std::vector<std::size_t> model_list = {};
        std::stringstream ss(*it);

        while (!ss.eof()){
          std::string model;
          std::getline(ss, model, ',');

          std::size_t model_id;
          std::sscanf(model.c_str(), "%zu", &model_id);
          
          model_list.push_back(model_id);
        }
        
        this->m_loaded_models.push_back(model_list);
      }// loaded models

    }


    template <class Molecular_system_>
    void T_Molecular_system_loader<Molecular_system_>::
    load_molecular_systems(void) {
      std::size_t nb_fp = m_loaded_file_paths.size();
      this->m_file_exist = std::vector<bool>(nb_fp, false);
      this->m_file_is_valid = std::vector<bool>(nb_fp, false);
      this->m_temp_discarded = std::vector<std::size_t>(nb_fp, 0);
      this->m_model_discarded = std::vector<std::size_t>(nb_fp, 0);
      this->m_chain_discarded = std::vector<std::size_t>(nb_fp, 0);
      this->m_atm_discarded = std::vector<std::size_t>(nb_fp, 0);
      this->m_htm_discarded = std::vector<std::size_t>(nb_fp, 0);
      this->m_hoh_discarded = std::vector<std::size_t>(nb_fp, 0);
      this->m_alt_discarded = std::vector<std::size_t>(nb_fp, 0);
      this->m_h_discarded = std::vector<std::size_t>(nb_fp, 0);

      this->transfer_options();




      for(std::size_t s_i = 0; s_i < this->m_loaded_file_paths.size(); ++s_i) {
        const auto& fp = this->m_loaded_file_paths[s_i];

        std::filesystem::path file_path(fp);
        if (!std::filesystem::exists(file_path)) {
          std::cerr << "File path: " << file_path << " does NOT exists." << std::endl;
          continue;
        }

        this->m_file_exist[s_i] = true;

        std::filesystem::path format_path(file_path);
        std::string extension;
        while (true) {
          extension = format_path.extension().string();
          std::transform(extension.begin(), extension.end(), extension.begin(),
                         [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
          if (extension == ".gz" || extension == ".tar") {
            format_path.replace_extension();
          } else {
            break;
          }
        }

        const bool is_mmcif = extension == ".cif" || extension == ".mmcif";
        const bool use_auth_chains = m_auth_chains || !is_mmcif;
        const std::string chain_id_item = use_auth_chains ? "auth_asym_id" : "label_asym_id";
        const auto sbl_chain_id = [](const std::string& chain_id) {
          return chain_id.empty() ? ' ' : chain_id[0];
        };

        try {
          // Bug B4: libcifpp drops a bare TER record (no serial number, residue nor chain: not the PDB
          // format, but written by PyMOL or VMD) and loses an atom with it. The bare TER records carry
          // nothing the SBL uses: they are removed before parsing.
          cif::file file;
          if (is_mmcif) {
            file = cif::pdb::read(file_path);
          } else {
            cif::gzio::ifstream in(file_path);
            std::stringstream text;
            for (std::string line; std::getline(in, line);) {
              const std::size_t end = line.find_last_not_of(" \t\r");
              if (end == std::string::npos || line.substr(0, end + 1) != "TER")
                text << line << '\n';
            }
            file = cif::pdb::read(text);
          }


          // cif "structure" are similar to sbl "models"
          //
          // when reading a model, a StructureOptions can be provided
          //   SkipHydrogen can either be 0 or 1
          //  it was decided to filter the db instead
          //
          // the model number is passed to the constructor
          // cifpp does not provide a wrapper whether its a nmr experiment
          // nonetheless: db.get("pdbx_nmr_exptl") != nullptr if nmr experiment
          auto &db = file.front();

          // Ensure the file has the minimal requirements for building a Molecular_system
          // Cartesian coordinates x, y, z : while it could make sense in a Molecular_covalent_structure reader to not have any cartesian coordinate, for a molecular system it is of no sense, since Molecular_atom need to be positioned.
          std::size_t xs = db["atom_site"].count(cif::key("Cartn_x") != cif::null);
          std::size_t ys = db["atom_site"].count(cif::key("Cartn_y") != cif::null);
          std::size_t zs = db["atom_site"].count(cif::key("Cartn_z") != cif::null);
          if (xs == 0 || ys == 0 || zs == 0) {
            std::cerr << "The full x, y, z set of coordinates could not be retrieved from the file. It is deemed invalid." << std::endl;
            continue;
          }
          // Ids : atom serial number must be provided. It should not be strickly required as one could infer a meaningful implicit sequence of ordered serial numbers. Espcially if no alternate locations are provided, or all occupancy factors are equal to 1. Since it would lead to heavy checks in any but these cases, we force the presence of atom serial numbers in the file.
          std::size_t ids = db["atom_site"].count(cif::key("id") != cif::null);
          if (ids == 0) {
            std::cerr << "The atom serial number could not be retrieved from the file. It is deemed invalid." << std::endl;
            continue;
          }
          // Chain id, residue id are also required to build a Molecular_system
          std::size_t chain_ids = db["atom_site"].count(cif::key("label_entity_id") != cif::null);
          std::size_t res_ids = db["atom_site"].count(cif::key("label_seq_id") != cif::null);
          if (chain_ids == 0 || res_ids == 0) {
            std::cerr << "The chain ids and res ids could not be retrieved from the file. It is deemed invalid." << std::endl;
            continue;
          }
          // If alternate location are provided, occupancy factors must as well be provided
          // TODO : We could imagine the case of rotamers where occupancy factor is not provided, in which case we would want all atoms of one rotamer regardless of the occupancy factor. If alt without occ is tolerated, then the alternated selected must be provided, and if not present for one atom, which other alternate do we consider ?
          std::size_t alts = db["atom_site"].count(cif::key("label_alt_id") != cif::null);
          std::size_t occs = db["atom_site"].count(cif::key("occupancy") != cif::null);
          if(alts != 0 && occs == 0) {
            std::cerr << "While alternate locations could be retrieved, no occupancy factor is present in the file. It is deemed invalid." << std::endl;
            continue;
          }
          // check_options ensures that the models to load, if provided, are provided for all files
          if(!m_loaded_models.empty()) {
            if (!m_loaded_models[s_i].empty()) {
              cif::condition model_condition;
              for (std::size_t m_i : m_loaded_models[s_i]) {
                cif::condition temp = operator not(cif::key("pdbx_PDB_model_num") == m_i);
                model_condition = operator and(std::move(model_condition), std::move(temp));
              }
              m_model_discarded[s_i] = db["atom_site"].count(std::move(model_condition));
            }
          }

          // Protonation variants of histidine (Amber HID, HIE, HIP; CHARMM HSD, HSE, HSP) are amino
          // acids, but libcifpp, which does not know them, makes their atoms hetero atoms: they are
          // kept as ATOM records (bug B3). The PDB files read by ESBTL keep them already.
          for (auto r : db["atom_site"].find(cif::key("group_PDB") == "HETATM" and
                                             (cif::key("auth_comp_id") == "HID" or cif::key("auth_comp_id") == "HIE" or cif::key("auth_comp_id") == "HIP" or
                                              cif::key("auth_comp_id") == "HSD" or cif::key("auth_comp_id") == "HSE" or cif::key("auth_comp_id") == "HSP")))
            r["group_PDB"] = "ATOM";

          // Count hydrogen atoms to filter
          if (!m_loaded_hydrogens) {
            m_h_discarded[s_i] = db["atom_site"].count(cif::key("type_symbol") == "H" or cif::key("type_symbol") == "D");
          }

          // Count high "temperature" atoms to filter
          m_temp_discarded[s_i] = db["atom_site"].count(cif::key("B_iso_or_equiv") > m_loaded_b_factor_limit);

          if(!m_loaded_chains.empty()) {
            if (!m_loaded_chains[s_i].empty()) {
              cif::condition condition;
              for (std::string& c : m_loaded_chains[s_i]) {
                cif::condition temp = cif::key(chain_id_item) != c;
                condition = operator and(std::move(condition), std::move(temp));
              }
              m_chain_discarded[s_i] = db["atom_site"].count(std::move(condition));
            }
          }

          // Count heteroatoms and water molecules to filter
          // An heteroatom can be counted twice if it is a water molecule and water molecules are to be removed
          if (!m_loaded_hetatoms) {
            if (!m_loaded_water) {
              m_hoh_discarded[s_i] =  db["atom_site"].count(cif::key("auth_comp_id") == "HOH" or cif::key("auth_comp_id") == "H20" or cif::key("auth_comp_id") == "WAT");
              m_htm_discarded[s_i] = db["atom_site"].count(cif::key("group_PDB") == "HETATM");
            } else { // Count heteroatoms that are not water molecules
              m_htm_discarded[s_i] = db["atom_site"].count(cif::key("group_PDB") == "HETATM" and not(cif::key("auth_comp_id") == "HOH" or cif::key("auth_comp_id") == "H20" or cif::key("auth_comp_id") == "WAT"));
            }
          } else {
            if (!m_loaded_water) {
              m_hoh_discarded[s_i] =  db["atom_site"].count(cif::key("auth_comp_id") == "HOH" or cif::key("auth_comp_id") == "H20" or cif::key("auth_comp_id") == "WAT");
            } else {
              // Nothing to erase
            }
          }

          // Count alternate location atoms to discard
          // Occupancy policies only apply to atoms WITH alternate locations (multiple positions)
          // Atoms without alternate locations (single position) are always kept
          if (m_loaded_alternate_selected != ' ') {
          }
          if (m_loaded_occupancy_mode == OP_ALL) {
            // Keep all atoms including all alternate positions
            // does nothing
          } else if (m_loaded_occupancy_mode == OP_NONE) {
            // OP_NONE : discard all atoms with alternate locations (keep only single-position atoms)
            std::size_t nb = db["atom_site"].count(cif::key("label_alt_id") != ".");
            m_alt_discarded[s_i] = nb;
          } else {
            // get list of residues id with alternate atoms
            std::set<std::string> res_with_alts;
            for (const auto& res_id : db["atom_site"].find<std::string>(cif::key("label_alt_id") != ".", "label_seq_id")) {
              res_with_alts.insert(res_id);
            }
            // for each residue get the list of atom with alternate location
            for (const auto& res_id : res_with_alts) {
              std::set<std::string> atom_with_alt;
              for (const auto& atom_label : db["atom_site"].find<std::string>(cif::key("label_seq_id") == res_id and cif::key("label_alt_id") != ".", "label_atom_id")) {
                atom_with_alt.insert(atom_label);
              }
              for (const auto& atom_id : atom_with_alt) {
                // When MAX or MIN only one alternate should remain
                // MAX : take the minimal B  factor, if equal, take the first one
                // MIN : take the minimal B  factor, if equal, take the first one
                //max policy
                if (m_loaded_occupancy_mode == OP_MAX || m_loaded_occupancy_mode == OP_MIN) {
                  // Counting OP_MAX or OP_MIN : there should only remain one atom (either with max or min), therefore the number of atoms to remove is nb_alts - 1.
                  m_alt_discarded[s_i] += db["atom_site"].count(cif::key("label_atom_id") == atom_id and cif::key("label_seq_id") == res_id and cif::key("label_alt_id") != ".") - 1;
                }
              }
            }
          }

          // Filter hydrogen atoms
          if (!m_loaded_hydrogens) {
            m_atm_discarded[s_i] += db["atom_site"].erase(cif::key("type_symbol") == "H" or cif::key("type_symbol") == "D");
          }

          // Filter high "temperature" atoms
          m_atm_discarded[s_i] += db["atom_site"].erase(cif::key("B_iso_or_equiv") > m_loaded_b_factor_limit);

          // Filter atoms based on model id
          if(!m_loaded_models.empty()) {
            if (!m_loaded_models[s_i].empty()) {
              cif::condition condition;
              for (std::size_t m_i : m_loaded_models[s_i]) {
                cif::condition temp = operator not(cif::key("pdbx_PDB_model_num") == m_i);
                condition = operator and(std::move(condition), std::move(temp));
              }
              m_atm_discarded[s_i] += db["atom_site"].erase(std::move(condition));
            }
          }

          // Filter atoms based on chain id (not residues)
          if(!m_loaded_chains.empty()) {
            if (!m_loaded_chains[s_i].empty()) {
              cif::condition condition;
              for (std::string& c : m_loaded_chains[s_i]) {
                cif::condition temp = cif::key(chain_id_item) != c;
                condition = operator and(std::move(condition), std::move(temp));
              }
              m_atm_discarded[s_i] += db["atom_site"].erase(std::move(condition));
            }
          }

          // Filter heteroatoms and / or  water molecules
          if (!m_loaded_hetatoms) {
            if (!m_loaded_water) {  // Erase all heteroatoms
              m_atm_discarded[s_i] += db["atom_site"].erase(cif::key("group_PDB") == "HETATM");
            } else { // Erase heteroatoms that are not water molecules
              m_atm_discarded[s_i] += db["atom_site"].erase(cif::key("group_PDB") == "HETATM" and not(cif::key("auth_comp_id") == "HOH" or cif::key("auth_comp_id") == "H20" or cif::key("auth_comp_id") == "WAT"));
            }
          } else {
            if (!m_loaded_water) { // Erase only water molecules
              m_atm_discarded[s_i] += db["atom_site"].erase(cif::key("auth_comp_id") == "HOH" or cif::key("auth_comp_id") == "H20" or cif::key("auth_comp_id") == "WAT");
            } else {
              // Nothing to erase
            }
          }

          // Filter alternate location atoms
          // Occupancy policies only apply to atoms WITH alternate locations (multiple positions)
          // Atoms without alternate locations (single position) are always kept
          if (m_loaded_occupancy_mode == OP_ALL) {
            // Keep all atoms including all alternate positions
            // Does nothing
          } else if (m_loaded_occupancy_mode == OP_NONE) {
            // Discard all atoms with alternate locations (keep only single-position atoms)
            m_atm_discarded[s_i] += db["atom_site"].erase(cif::key("label_alt_id") != ".");
          } else {
            // get list of residues id with alternate atoms
            std::set<std::string> res_with_alts;
            for (const auto& res_id : db["atom_site"].find<std::string>(cif::key("label_alt_id") != ".", "label_seq_id")) {
              res_with_alts.insert(res_id);
            }
            // for each residue,, get the list of atom with alternate location
            for (const auto& res_id : res_with_alts) {
              std::set<std::string> atom_with_alt;
              for (const auto& atom_label : db["atom_site"].find<std::string>(cif::key("label_seq_id") == res_id and cif::key("label_alt_id") != ".", "label_atom_id")) {
                atom_with_alt.insert(atom_label);
              }
              for (const auto& atom_id : atom_with_alt) {
                //max policy
                if (m_loaded_occupancy_mode == OP_MAX) {
                  // get the max occupancy factor of all alternates for one atom
                  double max = db["atom_site"].find_max<double>("occupancy", cif::key("label_atom_id") == atom_id and cif::key("label_seq_id") == res_id and cif::key("label_alt_id") != ".");
                  // db["atom_site"].erase(cif::key("label_atom_id") == atom_id and cif::key("label_seq_id") == res_id and cif::key("label_alt_id") != "." and cif::key("occupancy") != max);
                  // Get all alternates that are at the max occupancy factor
                  // The following doesn't work (it should, but one can suppose that the coversion from double to std::string back to double is faulty) or simply it's a set and therefore doesn't allow duplicate
                  // const auto& max_atoms = db["atom_site"].find<std::string, std::string, std::string, double, double>(cif::key("label_atom_id") == atom_id and cif::key("label_seq_id") == res_id and cif::key("label_alt_id") != ".", "label_atom_id", "label_seq_id", "label_alt_id", "occupancy", "B_iso_or_equiv");
                  // Instead it is manually handled to retrieve all concerned atoms :
                  const auto& atom_label = db["atom_site"].find<std::string, std::string, std::string, double, double>(cif::key("label_atom_id") == atom_id and cif::key("label_seq_id") == res_id and cif::key("label_alt_id") != ".", "label_atom_id", "label_seq_id", "label_alt_id", "occupancy","B_iso_or_equiv");

                  // // if there are several atoms at the maximal occupancy factor
                  std::set<std::tuple<std::string, std::string, std::string, double, double>> atoms;
                  std::set<std::tuple<std::string, std::string, std::string, double, double>> max_atoms;
                  for(const auto& a : atom_label) {
                    atoms.insert(a);
                    if(std::get<3>(a) == max ) {
                      max_atoms.insert(a);
                    }
                  }
                  double min_b_factor = std::numeric_limits<double>::max();
                  std::tuple<std::string, std::string, std::string, double, double> max_atom;
                  for (const auto& m_a : max_atoms) {
                    double m_min_b_factor = std::get<4>(m_a);
                    if (m_min_b_factor < min_b_factor) {
                      max_atom = m_a;
                      min_b_factor = m_min_b_factor;
                    }
                  }
                  for (const auto& m_a : atoms) {
                    if (m_a != max_atom) {
                      db["atom_site"].erase(cif::key("label_atom_id") == std::get<0>(m_a) and cif::key("label_seq_id") == std::get<1>(m_a) and cif::key("label_alt_id") == std::get<2>(m_a));
                    }
                  }
                }
                if (m_loaded_occupancy_mode == OP_MIN) {
                  // get the min occupancy factor of all alternates for one atom
                  double min = db["atom_site"].find_min<double>("occupancy", cif::key("label_atom_id") == atom_id and cif::key("label_seq_id") == res_id and cif::key("label_alt_id") != ".");
                  // db["atom_site"].erase(cif::key("label_atom_id") == atom_id and cif::key("label_seq_id") == res_id and cif::key("label_alt_id") != "." and cif::key("occupancy") != max);
                  // Get all alternates that are at the max occupancy factor
                  // The following doesn't work (it should, but one can suppose that the coversion from double to std::string back to double is faulty) or simply it's a set and therefore doesn't allow duplicate
                  // const auto& max_atoms = db["atom_site"].find<std::string, std::string, std::string, double, double>(cif::key("label_atom_id") == atom_id and cif::key("label_seq_id") == res_id and cif::key("label_alt_id") != ".", "label_atom_id", "label_seq_id", "label_alt_id", "occupancy", "B_iso_or_equiv");
                  // Instead it is manually handled to retrieve all concerned atoms :
                  const auto& atom_label = db["atom_site"].find<std::string, std::string, std::string, double, double>(cif::key("label_atom_id") == atom_id and cif::key("label_seq_id") == res_id and cif::key("label_alt_id") != ".", "label_atom_id", "label_seq_id", "label_alt_id", "occupancy","B_iso_or_equiv");

                  // // if there are several atoms at the maximal occupancy factor
                  std::set<std::tuple<std::string, std::string, std::string, double, double>> atoms;
                  std::set<std::tuple<std::string, std::string, std::string, double, double>> min_atoms;
                  for(const auto& a : atom_label) {
                    atoms.insert(a);
                    if(std::get<3>(a) == min ) {
                      min_atoms.insert(a);
                    }
                  }
                  double min_b_factor = std::numeric_limits<double>::max();
                  std::tuple<std::string, std::string, std::string, double, double> min_atom;
                  for (const auto& m_a : min_atoms) {
                    double m_min_b_factor = std::get<4>(m_a);
                    if (m_min_b_factor < min_b_factor) {
                      min_atom = m_a;
                      min_b_factor = m_min_b_factor;
                    }
                  }
                  for (const auto& m_a : atoms) {
                    if (m_a != min_atom) {
                      db["atom_site"].erase(cif::key("label_atom_id") == std::get<0>(m_a) and cif::key("label_seq_id") == std::get<1>(m_a) and cif::key("label_alt_id") == std::get<2>(m_a));
                    }
                  }
                }
              }
            }
          }

          if (!use_auth_chains) {
            bool chain_ids_are_supported = true;
            for (const std::string chain_id : db["atom_site"].rows<std::string>("label_asym_id")) {
              if (chain_id.size() != 1) {
                std::cerr << "Cannot use mmCIF label chain ID '" << chain_id
                          << "': SBL chain IDs must contain exactly one character. The file is deemed invalid."
                          << std::endl;
                chain_ids_are_supported = false;
                break;
              }
            }
            if (!chain_ids_are_supported) {
              continue;
            }
          }

          std::shared_ptr<Molecular_system> system = std::make_shared<Molecular_system>(s_i);

          // Get unique model ids once filtering has been applied
          std::set<std::size_t> model_ids;
          auto &atom_site = file.front()["atom_site"];
          for(const auto& a : atom_site) {
            model_ids.insert(a["pdbx_PDB_model_num"].as<int>());
          }

          // pdbx_PDB_model_num starts at 1
          for (std::size_t m_i : model_ids) {

            cif::mm::structure s(file, m_i);

            // Empty models (without valid atoms) are defacto not added because they are not part of the list of models
            typename Molecular_system::Model& model = system->get_or_create_model(m_i);
            //  /////////////////////
            // cif "polymers" are similar to sbl "chains"
            // cif "monomers" are similar to sbl "residues"
            //  /////////////////////
            for (auto& p : s.polymers()) {
              // get_auth_asym_id() Is the PDB chain ID according to cif documentation
              // get_auth_asym_id() is a string while SBL expects a char

              // Empty chains are not added to the model
              bool no_residue = true;
              for (auto& m : p) {
                if (!m.atoms().empty()) {
                  no_residue = false;
                  break;
                }
              }
              if (no_residue) {
                continue;
              }

	      // xfc upgrade to libcifpp 9.0.0
              // typename Molecular_system::Chain& chain = model.get_or_create_chain(p.get_auth_asym_id()[0]);
              const std::string chain_id = use_auth_chains ? p.get_pdb_strand_id() : p.get_asym_id();
	      typename Molecular_system::Chain& chain = model.get_or_create_chain(sbl_chain_id(chain_id));

              for (auto& m : p) {
                //  /////////////////////
                // cif "compound_id" match sbl "resname"
                // cif "auth_seq_id" matches sbl "residue_sequence_number/index"
                // cif "pdb_ins_code" matches sbl "insc"
                // ///////////////////////

                // Empty residues are not added to the Molecular_system
                if (m.atoms().empty()) {
                  continue;
                }
                typename Molecular_system::Residue& residue =  // xfc upgrade to libcifpp 9.0.0
		  // chain.get_or_create_residue(m.get_compound_id(), std::stoi(m.get_auth_seq_id()),  m.get_pdb_ins_code() == "" ? ' ' : m.get_pdb_ins_code()[0]);
		  chain.get_or_create_residue(m.get_compound_id(), std::stoi(m.get_pdb_seq_num()),  m.get_pdb_ins_code() == "" ? ' ' : m.get_pdb_ins_code()[0]);

                for (auto& a : m.atoms()) {
                  // If an atom has one (or more) alternate locations its (their) addition to the Molecular_system is governed by the occupancy policy
                  add_cif_atom_to_sbl_residue(a, residue, false);
                }
              }
            }
            // cif "non_polymers" can be water
            for (auto& p : s.non_polymers()) {
	      const std::string chain_id = use_auth_chains ? p.get_pdb_strand_id() : p.get_asym_id();
	      typename Molecular_system::Chain& chain = model.get_or_create_chain(sbl_chain_id(chain_id)); // xfc upgrade to libcifpp 9.0.0
	      
              // libcifpp does the following, which is incompatible with original implementation of the Molecular_system relying on ' ' for default charater, this effect is reversed (mmcif documentation states that this variable is a char, not a string anyway):
              // { "pdbx_PDB_ins_code", iCode == ' ' ? "" : std::string{ iCode } },
              typename Molecular_system::Residue& residue =  // xfc upgrade to libcifpp 9.0.0
		// chain.get_or_create_residue(p.get_compound_id(), std::stoi(p.get_auth_seq_id()), p.get_pdb_ins_code() == "" ? ' ' : p.get_pdb_ins_code()[0]);
		chain.get_or_create_residue(p.get_compound_id(), std::stoi(p.get_pdb_seq_num()), p.get_pdb_ins_code() == "" ? ' ' : p.get_pdb_ins_code()[0]);

              for (auto& a : p.atoms()) {
                add_cif_atom_to_sbl_residue(a, residue, true);
              }
            }
          }

          // Retrieve and add the SS bonds to the molecular system
          // SS bonds are added system wise for bio / chemical concerns
          // It is highly unlikely that the bond is broken through molecular dynamics and all models of a system should share these bonds
          std::size_t ss_i = 0;
          for (auto r : db["struct_conn"].find(cif::key("conn_type_id") == "disulf")) {
            std::string chainID1, chainID2, inscode1, inscode2;
            int seqNum1, seqNum2;

            const char* chain_id_1_item = use_auth_chains ? "ptnr1_auth_asym_id" : "ptnr1_label_asym_id";
            const char* chain_id_2_item = use_auth_chains ? "ptnr2_auth_asym_id" : "ptnr2_label_asym_id";
            cif::tie(chainID1, seqNum1, inscode1, chainID2, seqNum2, inscode2) = r.get(chain_id_1_item, "ptnr1_auth_seq_id", "pdbx_ptnr1_PDB_ins_code", chain_id_2_item, "ptnr2_auth_seq_id", "pdbx_ptnr2_PDB_ins_code");
            if (!m_loaded_chains.empty() && !m_loaded_chains[s_i].empty() &&
                (std::find(m_loaded_chains[s_i].begin(), m_loaded_chains[s_i].end(), chainID1) == m_loaded_chains[s_i].end() ||
                 std::find(m_loaded_chains[s_i].begin(), m_loaded_chains[s_i].end(), chainID2) == m_loaded_chains[s_i].end())) {
              continue;
            }
            system->add_ss_bond(typename Molecular_system::SS_bond(system.get(), ss_i++, "CYS", sbl_chain_id(chainID1), seqNum1, inscode1 == "" ? ' ' : inscode1[0], "CYS", sbl_chain_id(chainID2), seqNum2,inscode2  == "" ? ' ' : inscode2[0]));
          }

          // // Retrieve and add the secondary structures to the molecular system
          // std::cerr << "Looking for sse" << std::endl;
          // for (auto r : db["struct_conf"].find(cif::all())) {
          //   std::cerr << "found one" << std::endl;
          //   std::string conf_type_id, id, beg_label_comp_id;
          //   int pdbx_PDB_helix_id;
          //   cif::tie(conf_type_id, id, pdbx_PDB_helix_id, beg_label_comp_id) = r.get("conf_type_id", "id", "pdbx_PDB_helix_id", "beg_label_comp_id");
          //   std::cerr << "conf_type_id, id, beg_label_comp_id; pdbx_PDB_helix_id" << conf_type_id << " " << id << " " << beg_label_comp_id << " " << pdbx_PDB_helix_id << std::endl;
          // }

          m_molecular_systems.push_back(system);
          this->m_file_is_valid[s_i] = true;

        }
        catch (const std::exception& e) {
          this->print_exception(e);
        }
      }
      return;
    }

    template <typename Molecular_system_>
    std::string
    T_Molecular_system_loader<Molecular_system_>::get_name(void) const {
      return "SBL::IO::T_Molecular_system_loader";
    }

    template <typename Molecular_system_>
    std::string
    T_Molecular_system_loader<Molecular_system_>::get_output_prefix(void) const {
      std::ostringstream prefix_oss;

      if (m_loaded_file_paths.size() < 5) {
        for (auto& fp : m_loaded_file_paths) {
          std::filesystem::path file_path(fp);
          std::string fps = file_path.stem().string();
          // Removes heading and trailing "
          prefix_oss << "_f_" << fps.substr(0, fps.size());
        }
          prefix_oss << "_";
      } else {
        prefix_oss << "_f_too_many_files_";
      }

      if (m_loaded_chains.size() < 5) {
        for (auto& cs : m_loaded_chains) {
          prefix_oss << "_c";
          for (auto& c : cs) {
            prefix_oss << "_" << c;
          }
        }
        prefix_oss << "_";
      } else {
        prefix_oss << "_c_too_many_chains_";
      }

      prefix_oss << "_water_";
      if (m_loaded_water) {
        prefix_oss << "yes";
      } else {
        prefix_oss << "no";
      }
      prefix_oss << "_";

      prefix_oss << "_hetatoms_";
      if (m_loaded_hetatoms) {
        prefix_oss << "yes";
      } else {
        prefix_oss << "no";
      }
      prefix_oss << "_";

      prefix_oss << "_hydrogens_";
      if (m_loaded_hydrogens) {
        prefix_oss << "yes";
      } else {
        prefix_oss << "no";
      }
      prefix_oss << "_";

      prefix_oss << "_a_";
      if (m_loaded_alternate_selected) {
        prefix_oss << "yes";
      } else {
        prefix_oss << "no";
      }
      prefix_oss << "_";

      prefix_oss << "_p_" << m_loaded_occupancy_mode << "_";

      prefix_oss << "_B_";
      if(m_loaded_b_factor_limit == std::numeric_limits<double>::max()) {
        prefix_oss << "max_";
      } else {
        prefix_oss << m_loaded_b_factor_limit << "_";
      }

      return prefix_oss.str();
    }

    template <typename Molecular_system_>
    void
    T_Molecular_system_loader<Molecular_system_>::check_validity(void) const
    {
      for (auto s : m_molecular_systems) {
        for (auto m = s->models_begin(); m != s->models_end(); ++m) {
          // Count the number of residues, check that each residue has a C alpha, and compares the res ids to the number of residues.
          std::set<int> res_ids;
          for (auto r = m->residues_begin(); r != m->residues_end(); ++r) {
            res_ids.insert(r->residue_sequence_number());

            bool has_ca = false;
            for (auto a = r->atoms_begin(); a != r->atoms_end(); ++a) {
              if (a->atom_name().compare("CA")) {
                has_ca = true;
                break;
              }
            }
            if (!has_ca) {
              std::cerr << "Warning: " << r->residue_name() << " (" << r->residue_sequence_number() << ") has no c-alpha." << std::endl;
            }
          }
          //Get the missing residues, if any
          int ss = res_ids.size();
          if(*res_ids.rbegin() > ss) {
            std::ostringstream oss;
            int id = 1;
            for(auto it = res_ids.begin(); it != res_ids.end(); it++, id++) {
              if(id < *it) {
                oss << "(" << id << ", " << (*it-1) << ") ";
                id = *it;
              }
            }
            std::cerr << "Warning: missing residues in range(s) : " << oss.str() << std::endl;
          }
        }
      }
    }

    template <typename Molecular_system_>
    inline const std::vector<std::shared_ptr<Molecular_system_>>& T_Molecular_system_loader<Molecular_system_>::get_molecular_systems(void) const
    {
      return m_molecular_systems;
    }

    template <typename Molecular_system_>
    void
    T_Molecular_system_loader<Molecular_system_>::statistics(std::ostream& out) const
    {
      out << "Number of loaded PDB files: " << m_molecular_systems.size() << std::endl;
      out << "Details for each file:" << std::endl;

      std::size_t system_i = 0;
      unsigned i = 0;
      for(auto& file_path : m_loaded_file_paths)
      {
        out << "-- file " << (i+1) << " " << file_path << ":" << std::endl;
        out << "-- -- File exists: " << (m_file_exist[i] ? "Yes" : "No") << std::endl;
        out << "-- -- File is valid: " << (m_file_is_valid[i] ? "Yes" : "No") << std::endl;
        if (!m_file_exist[i] || !m_file_is_valid[i]) {
          //Do nothing;
        } else {
          const auto& molecular_system = m_molecular_systems[system_i++];
          out << "-- -- Number of models: " << molecular_system->number_of_models() << std::endl;
          //Retrieve model with lowest idex
          auto item = molecular_system->models().begin();
          if (item != molecular_system->models().end()) {
            out << "-- -- Number of loaded atoms (of model with lowest index): " << std::distance(item->second.atoms_begin(),  item->second.atoms_end()) << std::endl;
          }
          out << "-- -- Number of loaded SS bonds: " << molecular_system->number_of_ss_bonds() << std::endl;

          //stats on discarded atoms / hetatoms / hydrogens
          out << "-- -- Number of discarded atoms based on model id (all models): " << m_model_discarded[i] << std::endl;
          out << "-- -- Number of discarded atoms based on chain id (all models): " << m_chain_discarded[i] << std::endl;
          out << "-- -- Number of discarded atoms based on b factor beeing too high (all models): " << m_temp_discarded[i] << std::endl;
          out << "-- -- Number of discarded waters (all models): " << m_hoh_discarded[i] << std::endl;
          out << "-- -- Number of discarded hetatoms (all models): " << m_htm_discarded[i] << std::endl;
          out << "-- -- Number of discarded hydrogens (all models): " << m_h_discarded[i] << std::endl;
          out << "-- -- Number of discarded alternate location atoms (all models): " << m_alt_discarded[i] << std::endl;
          out << "-- -- Number of actually discarded atoms (all models): " << m_atm_discarded[i] << std::endl;

          // TODO: reinstate
          // //if an atom has different alternate locations, we show it:
          // if(this->m_altlocs[i].empty())
          //     out << "-- -- No alternate location" << std::endl;
          // else
          // {
          //     out << "-- -- " << this->m_altlocs[i].size() << " alternate locations:";
          //     for(typename std::set<char>::const_iterator it = this->m_altlocs[i].begin(); it != this->m_altlocs[i].end(); it++)
          //         out << " " << *it;
          //     out << std::endl;
          //     out << "-- -- Selected alternate location: " << this->m_selected_altlocs[i] << std::endl;
          // }
          // out << "-- -- Number of atoms with not null occupancy < 1: " << (this->m_atoms_not_full_occupancy[i].size() - this->m_atoms_null_occupancy[i]) << std::endl;
          // out << "-- -- Number of atoms with null occupancy: " << this->m_atoms_null_occupancy[i] << std::endl;
          // if(!this->m_atoms_not_full_occupancy[i].empty())
          // {
          //     for(unsigned j = 0; j < this->m_atoms_not_full_occupancy[i].size(); j++)
          //         out << this->m_atoms_not_full_occupancy[i][j] << std::endl;
          // }
        }
        ++i;
      }
    }

    template <typename Molecular_system_>
    const std::vector<bool>&
    T_Molecular_system_loader<Molecular_system_>::are_files_valid() const
    {
      return m_file_is_valid;
    }

    // prints the explanatory string of an exception. If the exception is nested, recurses to print the explanatory of the exception it holds
    template <typename Molecular_system_>
    void
    T_Molecular_system_loader<Molecular_system_>::print_exception(const std::exception& e, int level) {
      std::cerr << std::string(level, ' ') << "exception: " << e.what() << '\n';
      try {
        std::rethrow_if_nested(e);
      }
      catch (const std::exception& nestedException) {
        print_exception(nestedException, level + 1);
      } catch (...) {}
    }
  } // namespace IO
} // namespace SBL
