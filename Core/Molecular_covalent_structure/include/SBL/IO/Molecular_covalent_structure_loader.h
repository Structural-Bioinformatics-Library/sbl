#pragma once

/** \file Molecular_covalent_structure_loader.hpp
    \brief Loader for covalent structures from PDB files.
    \author Frederic Cazals and Tom Dreyfus
    \details
    <b>Namespace</b>: IO\n
    <b>Dependency level</b>: 0\n
    <b>Dependency list</b>: None\n
    <b>External Dependency list</b> : None\n
*/

#include <boost/filesystem.hpp>

#include <SBL/CSB/Molecular_covalent_structure.hpp>
#include <SBL/CSB/Particle_info_for_proteins.hpp>
#include <SBL/CSB/Molecular_covalent_structure_builder_for_proteins.hpp>
#include <SBL/CSB/Disulfide_bonds_finder.hpp>

#include <SBL/CSB/CGAL/EPIC_kernel_with_atom.h>

#include <SBL/Models/Atom_with_hierarchical_info_traits.hpp>

#include <SBL/IO/Molecular_system_loader.h>

#include <SBL/CSB/macros.h>

namespace SBL {
  namespace IO {

    typedef SBL::CSB::T_Molecular_covalent_structure_builder_for_proteins<
        SBL::CSB::T_Molecular_covalent_structure<
            SBL::CSB::T_Particle_info_for_proteins<
                SBL::Models::T_Atom_with_hierarchical_info_traits<
                    CGAL::Exact_predicates_inexact_constructions_kernel,
                    SBL::CSB::Default_system_items>>>>
    Default_molecular_covalent_structure_builder;

    /*!
      \sbl_add_package_main_class{Molecular_covalent_structure,
      \class T_Molecular_covalent_structure_loader,
      \brief Loader for covalent structures from PDB files using SBL,
      \details Loader for covalent structures from PDB files using SBL.
      \tparam MolecularCovalentStructureBuilder Builder of the covalent structure.
      }
    */
    template <class Molecular_covalent_structure_builder_ = Default_molecular_covalent_structure_builder>
    class T_Molecular_covalent_structure_loader : public T_Molecular_system_loader<typename Molecular_covalent_structure_builder_::Molecular_covalent_structure::Particle_info::Particle_traits::Molecular_system>
    {
    public:
      typedef Molecular_covalent_structure_builder_ Molecular_covalent_structure_builder;

    private:
      typedef typename Molecular_covalent_structure_builder_::Molecular_covalent_structure::Particle_info::Particle_traits Particle_traits;
      typedef typename Particle_traits::Molecular_system Molecular_system;
      typedef T_Molecular_covalent_structure_loader<Molecular_covalent_structure_builder> Self;
      typedef  T_Molecular_system_loader<Molecular_system> Base;

      typedef typename Particle_traits::FT FT;
      typedef typename Molecular_covalent_structure_builder::Molecular_covalent_structure Molecular_covalent_structure;
      typedef typename Molecular_covalent_structure::Particle_info Particle_info;
      typedef SBL::CSB::T_Particle_info_traits<Particle_info> Particle_info_traits;
      typedef typename Particle_info_traits::Finder Particle_info_finder;
      typedef SBL::CSB::T_Disulfide_bonds_finder<Particle_traits> Disulfide_bonds_finder;

    public:
      /*!
       * \copydoc SBL::Modules::T_Module_option_description::add_options
       * @brief Adds options specific to the "Covalent structures loader" to the option parser and also as command line arguments.
       */
      virtual boost::program_options::options_description add_options(void) override;
      /*!
       * \copydoc SBL::Modules::T_Module_option_description::check_options
       */
      virtual bool check_options(std::string& message) const override;
      /*!
       * \copydoc SBL::IO::Loader_base::load
       * This function loads the molecular covalent structures based on the specified options.
       */
      bool load(unsigned verbose = false, std::ostream& out = std::cout) override;
      /*!
       * \copydoc SBL::IO::Loader_base::get_name
       */
      std::string get_name(void)const override;
      /*!
       * \copydoc SBL::Modules::T_Module_option_description::get_output_prefix
       */
      std::string get_output_prefix(void)const override;
      /*!
       * @brief Retrieves the molecular covalent structures loaded from the PDB / mmCIF file(s).
       * This function returns a constant reference to the vector containing the molecular covalent structures loaded from the PDB / mmCIF file(s).
       * @return A constant reference to the vector of molecular covalent structures
       */
      const std::vector<Molecular_covalent_structure>& get_molecular_covalent_structures(void) const;
      /*!
       * @brief Prints statistics about the loaded PDB files.
       * This function prints statistics about the loaded covalent structures.
       * @param out The output stream to which the statistics will be printed.
       */
      inline void statistics(std::ostream& out);

    public:
      /*!
       * \brief By default, set to false, incomplete chains are not allowed, forbidding the construction of incomplete chains and Molecular_covalent_structures
       */
      SET_AND_GET(allow_incomplete_chains, bool);
      /*!
       * \brief By default, the coarse level is set to 0, loading every single atom as a particle in the Molecular_covalent_structure
       * \details 1 for loading heavy atoms only as particles, and 2 for loading residues as particles
       */
      SET_AND_GET(coarse_level, unsigned);
      /*!
       * \brief By default set to 3 angstom
       * \details Controls the maximum distance between two bond atoms that is tolerated upon checking for incomplete chains
       */
      SET_AND_GET(max_bond_distance, double);
      /*!
       * \brief By default set to false.
       * \details If true, a geometrical search, based on the positions of sulfur atoms of cysteins will be conducted. Close enough sulfur atoms will be bond.
       */
      SET_AND_GET(ss_bond_search, bool);

    protected:
      /*!
       * \brief  Loads in m_molecular_covalent_structures the Molecular_covalent_structures
       * \details Retrieve the sequences of residues from the files, then builds as many Molecular_covalent_structure based on these sequences of residues. The Molecular_covalent_structures are then updated : terminal residues can be ionised, water molecules can be added, finally, distance between atoms are controled to ensure they are within an acceptable distance or bonds between those are removed.
       * \ returns nothing
       */
      void load_molecular_covalent_structures(void);

    private:

      /*!
       * \brief Extract the sequence of aminoacids from a pdb / mmcif file
       * \details Attempts to open a pdb/mmcif file, if the register containing the sequence of aminoacids is present, the list of aminoacids is built chain by chain.
       * \returns a bool whether loading the file was sucessful and an appropriate field was found to build the sequence of residues
     */
      template<class Residue_info>
      bool get_residue_sequence(const std::filesystem::path& file_path, std::map<std::string, std::vector<Residue_info>>& chain_residue_info) const;

    /*!
     * \brief Adds disulfide bonds from the file to the Molecular_covalent_structure
     * \details Disulfide bonds can be registered in the pdb/mmcif files, in such case, they are recovered, the sulfur atoms of two bond cyteins are connected by an additional bond.
     * \returns the number bonds added in the Molecular_covalent_structure graph corresponding to disulfide bonds
     */
      std::size_t add_ss_bonds(const std::list<typename Molecular_system::SS_bond>& ss_bonds, Molecular_covalent_structure& mcs);

      /*!
        * \brief Adds the water molecules to the Molecular_covalent_structure
        * \details Browse the residues of the molecular model for HOH residues, when found the 3 (HOH) particles are added to the Molecular_covalent_structure, along their 2 bonds.
        * \returns nothing
       */
      inline void add_water(typename Molecular_system::Model& model, Molecular_covalent_structure& structure, const Molecular_covalent_structure_builder& builder, int index);

    /*!
     * brief UNINPLEMENTED Adds / Remove additional protons to the Molecular_covalent_structure
     * details UNINPLEMENTED  Residues can have (an) additional proton(s) under some chemical conditions, these can either be absent or present when they should not in a default constructed Molecular_covalent_structure. This function match the information provided by the list of atoms of the pdb/mmcif file to correct the Molecular_covalent_structure and add / remove these additional protons.
     * returns nothing
     */
      inline void ionise(typename Molecular_system::Model& model, Molecular_covalent_structure& structure, const Molecular_covalent_structure_builder& builder);

      /*!
       * \brief Map the atoms of the Molecular_system to the particles of the Molecular_covalent_structure
       * \details Match all the atoms of the first Moelcular_model of each Molecular_system to their associated Molecular_covalent_structure based on their atom information (resid, chainid, aomtid). For a valid match, a reference of the atom is added to the particle, and an implicit map is built to retrieve quickly the geometrical position of the atom.
       * returns an index.
       */
      inline int make_covalent_structure_conformation_mapping(const typename Molecular_system::Model& model, Molecular_covalent_structure& structure);

      /*!
       * \brief DEPRECATED Identify missing residues from geometry of the atoms
       */
      template <class OutputIterator>
      inline OutputIterator gather_missing_residues(const typename Molecular_system::Model& model, OutputIterator out)const;

    protected:
      bool m_allow_incomplete_chains = false;
      unsigned m_coarse_level = 0;
      double m_max_bond_distance = 3.;
      bool m_ss_bond_search = false;

    protected:
      // Tells whether a file could be used to build a Molecular_covalent_structure
      std::vector<bool> m_file_is_valid;
      // Number of ss bonds built upon disulfide bond information in the files
      std::vector<std::size_t> m_number_of_ss_bonds;
      // Number of ss bonds built upon geometrical search of bonds from embedded particles
      std::vector<std::size_t> m_number_of_additional_ss_bonds;
      Particle_info_finder  m_info_finder;


      // There are as many Molecular_covalent_structures as the total number of systems
      std::vector<Molecular_covalent_structure> m_molecular_covalent_structures;

    };//end class T_Molecular_covalent_structure_loader

    template <class Molecular_covalent_structure_builder_>
    boost::program_options::options_description
    T_Molecular_covalent_structure_loader<Molecular_covalent_structure_builder_>::
    add_options(void) {
      auto base_options = Base::add_options();

      // TODO: improve docmentation of coarse level
      boost::program_options::options_description options("Covalent structures loader");
      options.add_options()
          ("coarse-level",
              boost::program_options::value<unsigned>(&m_coarse_level),
              "coarse level (0 : none, 1 : heavy atoms, 2 : residues), defaults to 0")
          ("max-bond-distance",
              boost::program_options::value<double>(&m_max_bond_distance),
              "Maximal bond distance between C of a residue and N of the next residue (3 Angstrom by default)")
          ("ss-bonds-search",
              boost::program_options::value<bool>(&m_ss_bond_search),
              "Performs additional disulfide bonds calculations")
          ("allow-incomplete-chains",
              boost::program_options::value<bool>(&m_allow_incomplete_chains),
              "Allows to build a Molecular covalrnt structure even if residues are missing");

      base_options.add(options);

      return base_options;
    }

    template <class Molecular_covalent_structure_builder_>
    std::string
    T_Molecular_covalent_structure_loader<Molecular_covalent_structure_builder_>::
    get_output_prefix(void) const {
      std::ostringstream prefix_oss;

      prefix_oss << Base::get_output_prefix();

      prefix_oss << "_allow_incomplete_chains_";
      if (m_allow_incomplete_chains) {
        prefix_oss << "yes";
      } else {
        prefix_oss << "no";
      }
      prefix_oss << "_";

      prefix_oss << "_coarse_level_" << m_coarse_level << "_";

      prefix_oss << "_max_bond_distance_" << m_max_bond_distance << "_";

      if (m_allow_incomplete_chains) {
        prefix_oss << "yes";
      } else {
        prefix_oss << "no";
      }
      prefix_oss << "_";

      prefix_oss << "_ss_bond_search_";
      if(m_ss_bond_search) {
        prefix_oss << "yes";
      } else {
        prefix_oss << "no";
      }
      prefix_oss << "_";

      return prefix_oss.str();
    }

    template <class Molecular_covalent_structure_builder_>
    std::string
    T_Molecular_covalent_structure_loader<Molecular_covalent_structure_builder_>::
    get_name(void) const {
      return "SBL::IO::T_Molecular_covalent_structure_loader";
    }

    template <class Molecular_covalent_structure_builder_>
    void
    T_Molecular_covalent_structure_loader<Molecular_covalent_structure_builder_>::
    add_water(typename Molecular_system::Model& model, Molecular_covalent_structure& structure, const Molecular_covalent_structure_builder_& builder, int index) {
      for(typename Molecular_system::Model::Residues_iterator it = model.residues_begin(); it != model.residues_end(); it++) {
        if(it->residue_name() == "HOH") {
          typedef std::tuple<int, std::string, std::string> Residue_info;
          Residue_info residue_info;
          std::get<0>(residue_info) = (*it).residue_sequence_number();
          std::get<1>(residue_info) = (*it).residue_name();
          std::get<2>(residue_info) = (*it).chain_identifier();
          typename Molecular_covalent_structure::Particle_rep o = builder.add_water(residue_info, structure);
          structure.set_particle_position(o, index);
          index++;
        }
      }
    }

    template <class Molecular_covalent_structure_builder_>
    void
    T_Molecular_covalent_structure_loader<Molecular_covalent_structure_builder_>::
    ionise(typename Molecular_system::Model& model, Molecular_covalent_structure& structure, const Molecular_covalent_structure_builder_& builder) {
      // Will be implemented when required
      // Improvements to the APBS biomolecular solvation software suite for a starter
      //
      // Get first residue of backbone in the MCS, (check if H1 and H2)
      // Or simply search for H1 and H2
      // Get associated Nitrogen in MM, check
      // For nitrogen atoms, chec
    }

    template <class Molecular_covalent_structure_builder_>
    const std::vector<typename Molecular_covalent_structure_builder_::Molecular_covalent_structure>&
    T_Molecular_covalent_structure_loader<Molecular_covalent_structure_builder_>::
    get_molecular_covalent_structures(void) const {
      return m_molecular_covalent_structures;
    }

    template <class Molecular_covalent_structure_builder_>
    bool
    T_Molecular_covalent_structure_loader<Molecular_covalent_structure_builder_>::
    check_options(std::string& message) const {

      Base::check_options(message);

      std::ostringstream oss;
      oss << "Error: ";
      return true;
    }

    template <class Molecular_covalent_structure_builder_>
    template <class Residue_info>
    bool
    T_Molecular_covalent_structure_loader<Molecular_covalent_structure_builder_>::
    get_residue_sequence(const std::filesystem::path& file_path, std::map<std::string, std::vector<Residue_info>>& chain_residue_info) const
    {
      // In the 1vfb.cif file from the PDB, there are two fields of interest to retrieve the sequence of amino acids : _entity_poly_seq (entity_id, num, mon_id, hetero) or _pdbx_poly_seq_scheme (asym_id, entity_id, seq_id, mon_id, ndb_seq_num, pdb_seq_num, auth_seq_num, pdb_mon_id, auth_mon_id, pdb_strand_id, pdb_ins_code, hetero)
      //
      // When loading a pdb file with libcifpp with or without seqres, such fields are constructured, for example, entity_poly_seq
      // asym_id correponds to the chain name
      // entity_id correponds to the chain id
      // num correponds to the res id on the chain
      // mon_id corresponds to the name of the residue
      // hetero correponds to ? (not recovered)

      cif::file file = cif::pdb::read(file_path);

      auto &db = file.front();

      Residue_info residue_info;

      if (db.get("pdbx_poly_seq_scheme") == nullptr) {
        std::cerr << "Could not find nor reconstruct the sequence of aminoacids." << std::endl;
        return false;
      }

      for (auto r : db["pdbx_poly_seq_scheme"].find(cif::all())) {
        cif::tie(std::get<0>(residue_info), std::get<1>(residue_info), std::get<2>(residue_info)) = r.get("pdb_seq_num", "mon_id", "pdb_strand_id");
        // c++20
        // if(!chain_residue_info.contains(chain_id)) {
        if(chain_residue_info.find(std::get<2>(residue_info)) != chain_residue_info.end()) {
          chain_residue_info.emplace(std::make_pair(std::get<2>(residue_info), std::vector<Residue_info>()));
        }
        chain_residue_info[std::get<2>(residue_info)].push_back(residue_info);
      }
      return true;
    }

    template <class Molecular_covalent_structure_builder_>
    std::size_t
    T_Molecular_covalent_structure_loader<Molecular_covalent_structure_builder_>::
    add_ss_bonds(const std::list<typename Molecular_system::SS_bond>& ss_bonds, Molecular_covalent_structure& mcs) {
      std::size_t number_of_ss_bonds = 0;
      // Add the disulfide bonds present in the file
      for(auto& ss_bond : ss_bonds) {
        // Retrieve the hydrogen atoms (HG) associated to the sulfur atoms (SG)
        std::pair<bool, typename Molecular_covalent_structure::Particle_rep> hg1 = Self::m_info_finder(mcs, ss_bond.first_residue_chain(), ss_bond.first_residue_id(), ss_bond.first_residue_inscode(), "HG");
        // Remove SG -> HG bond and HG on first cystein
        if(hg1.first) {
          mcs.remove_particle(hg1.second);
        }

        std::pair<bool, typename Molecular_covalent_structure::Particle_rep> hg2 = Self::m_info_finder(mcs, ss_bond.second_residue_chain(), ss_bond.second_residue_id(), ss_bond.second_residue_inscode(), "HG");
        // Remove SG -> HG bond and HG on second cystein
        if(hg2.first) {
          mcs.remove_particle(hg2.second);
        }

        std::pair<bool, typename Molecular_covalent_structure::Particle_rep> sg1 = Self::m_info_finder(mcs, ss_bond.first_residue_chain(), ss_bond.first_residue_id(), ss_bond.first_residue_inscode(), "SG");
        std::pair<bool, typename Molecular_covalent_structure::Particle_rep> sg2 = Self::m_info_finder(mcs, ss_bond.second_residue_chain(), ss_bond.second_residue_id(), ss_bond.second_residue_inscode(), "SG");

        // Connect SG of first and second cysteins
        if (sg1.first && sg2.first) {
          mcs.add_bond(sg1.second, sg2.second);
          number_of_ss_bonds += 1;
        }
      }

      return number_of_ss_bonds;
    }

    template <class Molecular_covalent_structure_builder_>
    int
    T_Molecular_covalent_structure_loader<Molecular_covalent_structure_builder_>::
    make_covalent_structure_conformation_mapping(const typename Molecular_system::Model& model, Molecular_covalent_structure& structure) {
      //Second, for each particle in the model, find the corresponding
      //vertex, and set it to its index in the model, i.e its order of
      //appearence in the PDB file. We need to sort the atoms by their
      //atomic_serial_number :
      std::map<int, const typename Molecular_system::Atom*> index_to_atom;
      for(typename Molecular_system::Model::Atoms_const_iterator it = model.atoms_begin();  it != model.atoms_end(); it++) {
        index_to_atom.insert(std::make_pair(it->atom_serial_number(), &*it));
      }

      int i = 0;
      for(typename std::map<int, const typename Molecular_system::Atom*> ::const_iterator it = index_to_atom.begin(); it != index_to_atom.end(); it++, i++) {
        //Find the atom in the structure.
        // TODO : check for H insteand of H1 H2 H3 ?
        std::pair<bool, typename Molecular_covalent_structure::Particle_rep> p = Self::m_info_finder(structure, it->second->residue().chain().chain_identifier(), it->second->residue().residue_sequence_number(), it->second->residue().insertion_code(), it->second->atom_name());
        //Set its index.
        if(p.first) {
          structure.set_particle_position(p.second, i);
          structure.get_graph()[p.second].atom = it->second;
        } else {
          // If H3 is not found, it means that the residue is ionised
          // Since the creation of the Molecular structure from res_id only could not provide such information, it's time to add it.
          if(it->second->atom_name() == "H3") {
            std::pair<bool, typename Molecular_covalent_structure::Particle_rep> n = Self::m_info_finder(structure, it->second->residue().chain().chain_identifier(), it->second->residue().residue_sequence_number(), it->second->residue().insertion_code(), "N");
            if (n.first) {
              // It is supposed herein that ionisation can only occur on N terminal residues

              if (structure.get_graph()[n.second].res_name[0] != 'N') {
                std::cerr << "Adding H3 to non N-terminal residue" << std::endl;
              }

              typename SBL::CSB::T_Particle_info_traits<typename Molecular_covalent_structure::Particle_info>::Builder builder;
              auto p = builder(structure, *(it->second), "H3", true);
              auto h3 = structure.add_particle(p);
              structure.add_bond(h3, n.second);
              structure.set_particle_position(h3, i);
              structure.get_graph()[h3].atom = it->second;
            }
          }

          if(it->second->atom_name() == "H") {
            std::cerr << "Still not handled." << std::endl;
          }

        }
      }

      return i;
    }

    template <class Molecular_covalent_structure_builder_>
    void
    T_Molecular_covalent_structure_loader<Molecular_covalent_structure_builder_>::
    load_molecular_covalent_structures(void) {
      std::size_t nb_fp = Base::m_loaded_file_paths.size();

      //TODO : homogeneize with the rest
      m_number_of_additional_ss_bonds.clear();

      Self::m_file_is_valid = std::vector<bool>(nb_fp, false);
      Self::m_number_of_ss_bonds = std::vector<std::size_t>(nb_fp, 0);

      typedef std::tuple<int, std::string, std::string> Residue_info;
      //       "chain_id (name)"     "res_number" "res_name" "chain_id"

      // Retrieve the sequence of aminoacids to build a Molecular_covalent_structure

      std::size_t i = 0;
      for(auto& fp : Base::m_loaded_file_paths) {
        // To ensure that the number of covalent structures match the number of molecular systems, Molecular_covalent_structure are only created for valid files that lead to the generation of a Molecular_system. Because the creation of a valid Molecular_system does not enforce that the Molecular_covalent_structure will be valid, the mapping is only achieved for valid Molecular_covalent_structure (and therefore valid Molecular_system).
        // Check if the Molecular_system_loader was able to process the file
        if (!Base::m_file_is_valid[i]) {
          continue;
        }

        std::filesystem::path file_path(fp);

        std::map<std::string, std::vector<Residue_info>> chain_residue_info;

        bool b = Self::get_residue_sequence(file_path, chain_residue_info);

        if ( !b ) {
          std::cerr << "The file " << file_path << " is skipped, and associated molecular system not created." << std::endl;
          continue;
        }

        Self::m_molecular_covalent_structures.push_back(Molecular_covalent_structure());
        auto& mcs = Self::m_molecular_covalent_structures.back();

        Molecular_covalent_structure_builder mcs_builder(Self::m_coarse_level);
        b = mcs_builder(chain_residue_info, mcs);

        if ( !b ) {
          std::cerr << "The molecular covalent graph could not be generated. Skipping file." << std::endl;
          Self::m_molecular_covalent_structures.pop_back();
          continue;
        }

        Self::m_number_of_ss_bonds[i] += Self::add_ss_bonds(Base::m_molecular_systems[i]->get_ss_bonds(), mcs);

        // TODO : Should be changed for 1st model
        auto& model = Base::m_molecular_systems[i]->get_model(1);

        // TODO : need to update "index" ? Should ionise be a separate function ?
        Self::ionise(model, mcs, mcs_builder);

        // TODO : to isolate
        if (Self::m_ss_bond_search) {
          // Bonds are searched for sulfur atoms of cysteins less than 2.1 angstrom apart
          Disulfide_bonds_finder finder;
          finder.add_residues(model.residues_begin(), model.residues_end());
          finder.find_disulfide_bonds();
          Self::m_number_of_additional_ss_bonds.push_back(0);


          for(unsigned i = 0; i < finder.get_disulfide_bonds().size(); i++) {
            const  typename Disulfide_bonds_finder::Disulfide_bond& bond =   finder.get_disulfide_bonds()[i];

            // If HG of any cystein is found, it means that the disulfide bond has not been created yet
            std::pair<bool, typename Molecular_covalent_structure::Particle_rep> hg1 = Self::m_info_finder(mcs, bond.cys_one.chain, bond.cys_one.resid, bond.cys_one.inscode, "HG");
            // Remove SG -> HG bond and HG on first cystein
            if (hg1.first) {
              mcs.remove_particle(hg1.second);
            }

            std::pair<bool, typename Molecular_covalent_structure::Particle_rep> hg2 = Self::m_info_finder(mcs, bond.cys_two.chain, bond.cys_two.resid, bond.cys_two.inscode, "HG");
            // Remove SG -> HG bond and HG on second cystein
            if (hg2.first) {
              mcs.remove_particle(hg2.second);
            }

            if (!hg1.first || !hg2.first) {
              continue;
            }

            std::pair<bool, typename Molecular_covalent_structure::Particle_rep> sg1 = Self::m_info_finder(mcs, bond.cys_one.chain, bond.cys_one.resid, bond.cys_one.inscode, "SG");
            std::pair<bool, typename Molecular_covalent_structure::Particle_rep> sg2 = Self::m_info_finder(mcs, bond.cys_two.chain, bond.cys_two.resid, bond.cys_two.inscode, "SG");
            if(sg1.first && sg2.first) {
              // It is first ensured that the bond is not yet present (that it was added from information provided in the file)
                mcs.add_bond(sg1.second, sg2.second);
                Self::m_number_of_additional_ss_bonds.back()++;
            }
          }
        }

        int index = Self::make_covalent_structure_conformation_mapping(model, mcs);

        if ( Base::m_loaded_water == true ) {
          Self::add_water(model, Self::m_molecular_covalent_structures.back(), mcs_builder, index);
        }

        // TODO : check for contiguous backbone atoms : less than 2 agstrom between two consecutive atoms of the backbone
        // TODO : As a first and naive implementation, we iterate on ALL the bonds
        // TODO : could be transfered and done in the builder
        // TODO : check that atoms are embedded
        double squared_max_bond_distance = Self::m_max_bond_distance * Self::m_max_bond_distance;
        auto bi = Self::m_molecular_covalent_structures.back().bonds_begin(true);
        auto be = Self::m_molecular_covalent_structures.back().bonds_end(true);
        std::list<typename Molecular_covalent_structure::Bond_rep> edges_to_delete;
        bool is_complete = true;
        for (; bi != be; ++bi) {
          auto pra = boost::source((*bi), mcs.get_graph());
          auto prb = boost::target((*bi), mcs.get_graph());
          auto pa = mcs.get_graph()[pra];
          auto pb = mcs.get_graph()[prb];
          auto* atom_a = pa.atom;
          auto* atom_b = pb.atom;
          auto dx = (atom_b->x() - atom_a->x());
          auto dy = (atom_b->y() - atom_a->y());
          auto dz = (atom_b->z() - atom_a->z());
          auto d = dx * dx + dy * dy + dz * dz;
          if (d > squared_max_bond_distance) {
            is_complete = false;
            // TODO
            // TODO : Retrieve the res id of both atoms
            // TODO : If residue ids of both atoms are different : there is a missing atom in the backbone or even a missing residue
            // TODO :If residue ids of both atoms are the same :
            // std::cerr << "There is a discontinuity in the backbone." << std::endl;

            // In any case, the bond is not covalent and should be removed
            std::cerr << "A discontinuity was introduced between : " << pa.atom_name << " of residue " << pa.res_name << " of chain " << pa.chain_id <<  " and " <<   pb.atom_name << " of residue " << pb.res_name << " of chain " << pb.chain_id << std::endl;
            edges_to_delete.emplace_back(*bi);
          }
        }

        if (!is_complete && !Self::m_allow_incomplete_chains) {
          Self::m_molecular_covalent_structures.pop_back();
          std::cerr << "Incomplete chains are not allowed (set_allow_incomplete_chains to true to allow for incomplete chains). The file is ignored." << std::endl;
        } else {
          // Remove the edges from the graph
          std::cerr << "Bonds between too distant atoms are removed." << std::endl;
          for (auto e : edges_to_delete) {
            boost::remove_edge(e, mcs.get_graph());
          }

          // The file is said valid since a Molecular_covalent_structure could be built upon
          Self::m_file_is_valid[i] = true;
        }
        ++i;
      }
      return;
    }

    template <class Molecular_covalent_structure_builder_>
    bool
    T_Molecular_covalent_structure_loader<Molecular_covalent_structure_builder_>::
    load(unsigned verbose, std::ostream& out) {
      std::string message;
      if(!Self::check_options(message)) {
        std::cerr << message << std::endl;
        return false;
      }

      // Loads the molecular systems
      Base::load(verbose, out);

      Self::m_molecular_covalent_structures.clear();

      Self::load_molecular_covalent_structures();

      if(verbose) {
        out << "Covalent Structure File Loader statistics: " << std::endl;
        Self::statistics(out);
      }

      return true;
    }

    template <class Molecular_covalent_structure_builder_>
    void
    T_Molecular_covalent_structure_loader<Molecular_covalent_structure_builder_>::
    statistics(std::ostream& out) {
      out << "-- -- Number of molecular covalent structures: " << m_molecular_covalent_structures.size() << std::endl;

      for (std::size_t i = 0; i < m_molecular_covalent_structures.size(); ++i) {
        auto& mcs = m_molecular_covalent_structures[i];
        out << "-- Molecular covalent structure " << i << ":" << std::endl;
        out << "-- -- Number of particles: " << mcs.get_number_of_particles() << std::endl;
        out << "-- -- Number of embedded particles: " << mcs.get_number_of_embedded_particles() << std::endl;
        out << "-- -- Number of bonds: " << mcs.get_number_of_bonds() << std::endl;
        out << "-- -- Number of embedded bonds: " <<  mcs.get_number_of_embedded_bonds() << std::endl;
        out << "-- -- Number of disulfide bonds: " << m_number_of_ss_bonds[i] << std::endl;
        if (Self::m_ss_bond_search) {
          out << "-- -- Number of addional disulfide bonds built upon geometrical search: " << m_number_of_additional_ss_bonds[i] << std::endl;
        }
      }
    }

    template <class Molecular_covalent_structure_builder_>
    template <class OutputIterator>
    OutputIterator
    T_Molecular_covalent_structure_loader<Molecular_covalent_structure_builder_>::
    gather_missing_residues(const typename Molecular_system::Model& model, OutputIterator out) const {
      for(typename Molecular_system::Model::Chains_const_iterator it = model.chains_begin(); it != model.chains_end(); it++) {
        int last_resid = -1;
        for(typename Molecular_system::Model::Chain::Residues_const_iterator jt = it->residues_begin(); jt != it->residues_end(); jt++) {
          if(jt->residue_name() == "HOH") {
            continue;
          }
          int resid = jt->residue_sequence_number();
          if(last_resid >= 0) {
            for(int id = last_resid + 1; id < jt->residue_sequence_number(); id++) {
              *out = std::make_pair(it->chain_identifier(), id);
            }
          }
          last_resid = resid;
        }
      }

      return out;
    }

  } // namespace IO
} // namespace SBL
