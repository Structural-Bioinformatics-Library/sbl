#pragma once

/** \file Molecular_covalent_structure_loader.hpp
    \brief Loader for covalent structures from PDB files.
    \author Frederic Cazals and Tom Dreyfus
    \details
    <b>Namespace</b>: IO\n
    <b>Dependency level</b>: 0\n
    <b>Dependency list</b>: Molecular_system\n
    <b>External Dependency list</b> : None\n
    
    This loader uses the unified molecular system loader (T_Unified_molecular_system_loader)
    as its base class. This enables:
    - ESBTL for fast PDB file parsing
    - libcifpp for CIF/mmCIF file parsing
    
    The loader automatically selects the appropriate parser based on file extension.
*/

#include <boost/filesystem.hpp>

#include <SBL/IO/Unified_molecular_system_loader.hpp>
#include <SBL/CSB/Molecular_covalent_structure.hpp>
#include <SBL/CSB/Disulfide_bonds_finder.hpp>
#include <SBL/CSB/CGAL/EPIC_kernel_with_atom.h>

#include <SBL/CSB/macros.h>

namespace SBL {
  namespace IO {
    /*!
      \sbl_add_package_main_class{Molecular_covalent_structure, T_Molecular_covalent_structure_loader,
      Loader for covalent structures from PDB / mmCIF files,
      \details Loader for covalent structures from PDB / mmCIF files.
      \tparam MolecularCovalentStructureBuilder Builder of the covalent structure.
      }
    */
    template <class Molecular_covalent_structure_builder_>
    class T_Molecular_covalent_structure_loader : public T_Unified_molecular_system_loader<typename Molecular_covalent_structure_builder_::Molecular_covalent_structure::Particle_info::Particle_traits::Molecular_system>
    {
    public:
      typedef Molecular_covalent_structure_builder_ Molecular_covalent_structure_builder;

    private:
      typedef typename Molecular_covalent_structure_builder_::Molecular_covalent_structure::Particle_info::Particle_traits Particle_traits;
      typedef typename Particle_traits::Molecular_system Molecular_system;
      typedef T_Molecular_covalent_structure_loader<Molecular_covalent_structure_builder> Self;
      typedef T_Unified_molecular_system_loader<Molecular_system> Base;

      typedef typename Particle_traits::FT FT;
      typedef typename Molecular_covalent_structure_builder::Molecular_covalent_structure Molecular_covalent_structure;
      typedef typename Molecular_covalent_structure::Particle_info Particle_info;
      typedef SBL::CSB::T_Particle_info_traits<Particle_info> Particle_info_traits;
      typedef typename Particle_info_traits::Finder Particle_info_finder;
      typedef SBL::CSB::T_Disulfide_bonds_finder<Particle_traits> Disulfide_bonds_finder;

      struct Residue_info {
        int         seqnum = -1;
        std::string inscode;
        std::string name;
        std::string chain_name;
        int         seqid = -1; // the residue id not considering insertion policy (always increasing)
      };

    public:
      /*!
       * \copydoc SBL::Modules::T_Module_option_description::add_options
       * \brief Adds options specific to the "Covalent structures loader" to the option parser and also as command line arguments.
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
       * \brief Retrieves the molecular covalent structures loaded from PDB / mmCIF file(s).
       * \details This function returns a constant reference to the vector containing the molecular covalent structures loaded from the PDB / mmCIF file(s).
       * \returns A constant reference to the vector of molecular covalent structures
       */
      const std::vector<Molecular_covalent_structure>& get_molecular_covalent_structures(void) const;
      /*!
       * \brief Retrieves the molecular covalent structures loaded from PDB / mmCIF file(s).
       * \details This function returns a reference to the vector containing the molecular covalent structures loaded from the PDB / mmCIF file(s).
       * \returns A reference to the vector of molecular covalent structures
       */
      std::vector<Molecular_covalent_structure>& get_molecular_covalent_structures(void);

      /*!
       * \brief Tells whether a loaded file led to the construction of a Molecular_covalent_structure
       * \details To be accessed after load is called.
       * \returns A constant reference to the vector of booleans
       */
      const std::vector<bool>& are_files_valid() const;

      /*!
       * \brief Prints statistics about the loaded PDB files.
       * \details This function prints statistics about the loaded covalent structures.
       * \param out The output stream to which the statistics will be printed.
       */
      inline void statistics(std::ostream& out);

    public:
      /*!
       * \brief By default, set to false, incomplete chains are not allowed, forbidding the construction of incomplete chains and Molecular_covalent_structures
       */
      SET_AND_GET(allow_incomplete_chains, bool);
      /*!
       * \brief By default, set to false, residue alternatives are added to the covalent structure as is
       */
      SET_AND_GET(residue_convert, bool);
       /*!
       * \brief By default set to 0, loading every single atom as a particle in the Molecular_covalent_structure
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
       * \brief  Loads the Molecular_covalent_structures
       * \details Retrieve the sequences of residues from the files, then builds as many Molecular_covalent_structure based on these sequences of residues. Incomplete chains can be allowed (missing residues), in which case, parts of the chains will be isolated and the number of components will therefore be increased. The Molecular_covalent_structures are then updated : terminal residues can be ionised--one proton added, water molecules can be added, disulfide bonds can be added from file information and geometrical search.
       * \returns nothing
       */
      void load_molecular_covalent_structures(void);

    private:

      /*!
       * \brief Extract the sequence of aminoacids from a pdb / mmcif file
       * \details Attempts to open a pdb/mmcif file, if the register containing the sequence of aminoacids is present, the list of aminoacids is built chain by chain.
       * \returns a bool whether loading the file was sucessful and an appropriate field was found to build the sequence of residues
     */
      bool get_residue_sequence(const std::filesystem::path& file_path, std::map<std::string, std::vector<Residue_info>>& chain_residue_info) const;

    /*!
     * \brief Adds disulfide bonds from a list of such objects to the Molecular_covalent_structure
     * \details Adds disulfide bonds from a list of such objects to the Molecular_covalent_structure. The sulfur atoms of two bond cyteins are connected by an additional bond in the Molecular_covalent_structure. Disulfide bonds can be registered in the pdb/mmcif files and retrieved from the Molecular_system. Additionally, a geometrical search of SS bonds can identify additional bonds to add. If a bond is already present in the Molecular_covalent_structure, it is not added a second time, leading to possibly fewer number of added SS bonds than the number of SS bonds provided.
     * \returns the number of disulfide bonds added to the Molecular_covalent_structure graph
     */
      std::size_t add_ss_bonds(const std::list<typename Molecular_system::SS_bond>& ss_bonds, Molecular_covalent_structure& mcs);

      /*!
        * \brief Adds the water molecules to the Molecular_covalent_structure
        * \details Browse the residues of the molecular model for HOH residues, when found the 3 (HOH) particles are added to the Molecular_covalent_structure, along their 2 bonds.
        * \returns nothing
       */
      void add_water(typename Molecular_system::Model& model, Molecular_covalent_structure& structure, const Molecular_covalent_structure_builder& builder, int index);

    /*!
     * \brief UNINPLEMENTED Adds / Remove additional protons to the Molecular_covalent_structure
     * \details UNINPLEMENTED  Residues can have (an) additional proton(s) under some chemical conditions, these can either be absent or present when they should not in a default constructed Molecular_covalent_structure. This function match the information provided by the list of atoms of the pdb/mmcif file to correct the Molecular_covalent_structure and add / remove these additional protons.
     * \returns nothing
     */
      void ionise(typename Molecular_system::Model& model, Molecular_covalent_structure& structure, const Molecular_covalent_structure_builder& builder);

      /*!
     * \brief Removes any bond between two residues that are more that m_max_bond_distance angstrom apart
     * \details The distance between the carbon the carbonyl group of one residue and the nitrogen of a consecutive one can only be less that m_max_bond_distance angtsrom apart. Any bond any bond whose length is larger than that distance must be removed from the Molecular_covalent_structure. All residues within a chain in all_chain_residue_info must be provided in a consecutive order, identical to the one used for MCS construction.
     * \returns the number of disconnections that occured
     */
      std::size_t disconnect_residues(const std::map<std::string, std::vector<Residue_info>>& all_chain_residue_info, Molecular_covalent_structure& structure);

      /*!
       * \brief Maps the atoms of the Molecular_system to the particles of the Molecular_covalent_structure
       * \details Match all the atoms of the first Moelcular_model of each Molecular_system to their associated Molecular_covalent_structure based on their atom information (resid, chainid, aomtid). For a valid match, a reference of the atom is added to the particle, and an implicit map is built to retrieve quickly the geometrical position of the atom.
       * \returns an index.
       */
      int make_covalent_structure_conformation_mapping(const typename Molecular_system::Model& model, Molecular_covalent_structure& mcs);

      /*!
       * \brief Converts special residues used in labeling to their corresponding natural residue equivalents in the molecular system
       * \details Depending on the special residue, replace atoms with their natural residue equivalents. Then change the residue name to the natural residue name.
       * \returns nothing
       */
      void convert_residues(typename Molecular_system::Model& model) ;

    protected:
      bool m_allow_incomplete_chains = false;
      bool m_residue_convert = false;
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

      boost::program_options::options_description options("Covalent structures loader");
      options.add_options()
          ("coarse-level",
              boost::program_options::value<unsigned>(&m_coarse_level),
              "coarse level (0 : all atoms, 1 : heavy atoms, 2 : residues), defaults to 0")
          ("max-bond-distance",
              boost::program_options::value<double>(&m_max_bond_distance),
              "Maximal bond distance between C of a residue and N of the next residue (3 Angstrom by default)")
          ("ss-bonds-search",
              boost::program_options::value<bool>(&m_ss_bond_search),
              "Performs additional disulfide bonds calculations")
          ("allow-incomplete-chains",
              boost::program_options::value<bool>(&m_allow_incomplete_chains),
              "Allows to build a Molecular covalent structure even if residues are missing")
          ("residue-convert",
              boost::program_options::value<bool>(&m_residue_convert),
              "Converts special residue used for labeling into natural residue equivalents");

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
      if (m_ss_bond_search) {
        prefix_oss << "yes";
      } else {
        prefix_oss << "no";
      }
      prefix_oss << "_";

      prefix_oss << "_residue_convert_";
      if (m_residue_convert) {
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
      for (typename Molecular_system::Model::Residues_iterator it = model.residues_begin(); it != model.residues_end(); it++) {
        if (it->residue_name() == "HOH") {
          Residue_info residue_info;
          residue_info.seqnum = (*it).residue_sequence_number();
          residue_info.inscode = (*it).insertion_code();
          residue_info.name = (*it).residue_name();
          residue_info.chain_name = (*it).chain_identifier();
          typename Molecular_covalent_structure::Particle_rep o = builder.add_water(residue_info, structure);
          structure.set_particle_linear_position(o, index);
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
    std::size_t
    T_Molecular_covalent_structure_loader<Molecular_covalent_structure_builder_>::
    disconnect_residues(const std::map<std::string, std::vector<Residue_info>>& chain_residue_info, Molecular_covalent_structure& structure) {
      // Stores whether a disconnection happened
      std::size_t disconnected = 0;
      for (const auto& single_chain_residue_info : chain_residue_info) {
        auto residue_info_it = single_chain_residue_info.second.begin();

        if (single_chain_residue_info.second.size() == 0) { continue; }

        const auto residue_info_it_end = --single_chain_residue_info.second.end();
        for (; residue_info_it != residue_info_it_end; ++residue_info_it) {
          // Identify the non alpha carbon of a residue and nitrogen of the next connecting two consecutive residues
          std::pair<bool, typename Molecular_covalent_structure::Particle_rep> c = typename Particle_info_traits::Finder()(structure, residue_info_it->chain_name[0], residue_info_it->seqnum, residue_info_it->inscode == "" ? ' ' : residue_info_it->inscode[0], "C");

          const auto next_residue_info_it = std::next(residue_info_it);
          std::pair<bool, typename Molecular_covalent_structure::Particle_rep> n = typename Particle_info_traits::Finder()(structure, next_residue_info_it->chain_name[0], next_residue_info_it->seqnum, next_residue_info_it->inscode == "" ? ' ' : next_residue_info_it->inscode[0], "N");

          if (c.first && n.first) {
            const auto* c_atom = structure.get_graph()[c.second].atom;
            const auto* n_atom = structure.get_graph()[n.second].atom;
            if (c_atom && n_atom) {
              float x = c_atom->x() - n_atom->x();
              float y = c_atom->y() - n_atom->y();
              float z = c_atom->z() - n_atom->z();
              if (x * x + y * y + z * z > Self::m_max_bond_distance * Self::m_max_bond_distance) {
                if (!boost::edge(c.second, n.second, structure.get_graph()).second) {
                  std::cerr << "Bond between " << c.second << " and " << n.second << "does not exist." << std::endl;
                }
                boost::remove_edge(c.second, n.second, structure.get_graph());
                ++disconnected;
              }
            }
          }
        }
      }
      return disconnected;
    }

    template <class Molecular_covalent_structure_builder_>
    const std::vector<typename Molecular_covalent_structure_builder_::Molecular_covalent_structure>&
    T_Molecular_covalent_structure_loader<Molecular_covalent_structure_builder_>::
    get_molecular_covalent_structures(void) const {

      return m_molecular_covalent_structures;
    }

	// CHR Do we need both of these, one const, the other not?
    template <class Molecular_covalent_structure_builder_>
    std::vector<typename Molecular_covalent_structure_builder_::Molecular_covalent_structure>&
    T_Molecular_covalent_structure_loader<Molecular_covalent_structure_builder_>::
    get_molecular_covalent_structures(void) {

      return m_molecular_covalent_structures;
    }

    template <class Molecular_covalent_structure_builder_>
    bool
    T_Molecular_covalent_structure_loader<Molecular_covalent_structure_builder_>::
    check_options(std::string& message) const {

      bool are_options_valid = true;

      are_options_valid = Base::check_options(message);

      if (m_coarse_level > 3) {
        message += " You have to provide a valid coarse level value.";
        are_options_valid = false;
      }

      if (!are_options_valid) {
        message = "Error in " + this->get_name() + ": " + message;
      }

      return are_options_valid;
    }

    template <class Molecular_covalent_structure_builder_>
    bool
    T_Molecular_covalent_structure_loader<Molecular_covalent_structure_builder_>::
    get_residue_sequence(const std::filesystem::path& file_path, std::map<std::string, std::vector<Residue_info>>& chain_residue_info) const
    {
      // In the 1vfb.cif file from the PDB, there are two fields of interest to retrieve the sequence of amino acids : _entity_poly_seq (entity_id, num, mon_id, hetero) or _pdbx_poly_seq_scheme (asym_id, entity_id, seq_id, mon_id, ndb_seq_num, pdb_seq_num, auth_seq_num, pdb_mon_id, auth_mon_id, pdb_strand_id, pdb_ins_code, hetero)
      //
      // When loading a pdb file with libcifpp with or without seqres, such fields are constructured, for example, entity_poly_seq
      // asym_id correponds to the chain name
      // entity_id correponds to the chain id
      // pdb_seq_num corresponds to the res id with insertion code policy
      // pdb_ins_code corresponds to the insertion code
      // ndb_seq_num correponds to the res id on the chain in a numerical order (no insertion code policy)
      // mon_id corresponds to the name of the residue
      // hetero correponds to ? (not recovered)

      cif::file file = cif::pdb::read(file_path);

      Residue_info residue_info;

      auto &db = file.front();

      if (db.get("pdbx_poly_seq_scheme") == nullptr) {
        std::cerr << "Could not find nor reconstruct the sequence of aminoacids." << std::endl;
        return false;
      }

	  // CHR: Could get the libcifpp entry _pdbx_reference_entity_poly.type for each polymer (residue) in order to determine builder to use
	  // The _pdbx_reference_entity_poly.type values are (nucleic-acid-like, peptide-like, oligosaccharide, polysaccharide-like)
      for (auto r : db["pdbx_poly_seq_scheme"].find(cif::all())) {
        cif::tie(residue_info.seqnum, residue_info.inscode, residue_info.name, residue_info.chain_name, residue_info.seqid) = r.get("pdb_seq_num", "pdb_ins_code", "mon_id", "pdb_strand_id", "seq_id");
        // c++20
        // if (!chain_residue_info.contains(chain_id)) {
        if (chain_residue_info.find(residue_info.chain_name) != chain_residue_info.end()) {
          chain_residue_info.emplace(std::make_pair(residue_info.chain_name, std::vector<Residue_info>()));
        }
        chain_residue_info[residue_info.chain_name].push_back(residue_info);
      }
      return true;
    }

    template <class Molecular_covalent_structure_builder_>
    std::size_t
    T_Molecular_covalent_structure_loader<Molecular_covalent_structure_builder_>::
    add_ss_bonds(const std::list<typename Molecular_system::SS_bond>& ss_bonds, Molecular_covalent_structure& mcs) {
      std::size_t number_of_ss_bonds = 0;
      // Add the disulfide bonds present in the file
      for (auto& ss_bond : ss_bonds) {
        // Retrieve the hydrogen atoms (HG) associated to the sulfur atoms (SG)
        std::pair<bool, typename Molecular_covalent_structure::Particle_rep> hg1 = Self::m_info_finder(mcs, ss_bond.first_residue_chain(), ss_bond.first_residue_id(), ss_bond.first_residue_inscode(), "HG");
        // Remove SG -> HG bond and HG on first cystein
        if (hg1.first) {
          mcs.remove_particle(hg1.second);
        }

        std::pair<bool, typename Molecular_covalent_structure::Particle_rep> hg2 = Self::m_info_finder(mcs, ss_bond.second_residue_chain(), ss_bond.second_residue_id(), ss_bond.second_residue_inscode(), "HG");
        // Remove SG -> HG bond and HG on second cystein
        if (hg2.first) {
          mcs.remove_particle(hg2.second);
        }

        // If none of HG of the cysteins are found, it means that the disulfide bond has already been created
        if (!hg1.first || !hg2.first) {
          continue;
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
    make_covalent_structure_conformation_mapping(const typename Molecular_system::Model& model, Molecular_covalent_structure& mcs) {
      //Second, for each particle in the model, find the corresponding
      //vertex, and set it to its index in the model, i.e its order of
      //appearence in the PDB file. We need to sort the atoms by their
      //atomic_serial_number :
      std::map<int, const typename Molecular_system::Atom*> index_to_atom;
      typename Molecular_system::Model::Atoms_const_iterator it = model.atoms_begin(), ite = model.atoms_end();

      //unsigned n = std::distance(it, ite);
      //std::cerr << "debug mapping num atoms " << n << "\n";//was:debug
      
      // nb: atom_serial_number: 1 to n
      for( ; it != ite; it++) {
	// auto tmp = *it; std::cerr << "checking atom serial number/atomid " << it->atom_serial_number() << " " << tmp << "\n";
        index_to_atom.insert(std::make_pair(it->atom_serial_number(), &*it));
      }

      int i = 0;
      for (typename std::map<int, const typename Molecular_system::Atom*> ::const_iterator it = index_to_atom.begin(); it != index_to_atom.end(); it++, i++) {
	/* NB, see doc:
	int diff = it->second->atom_serial_number()-i;
	parsing with libcifpp: atom serial numbers are contiguous
	parsing with esbtl: atom serial numbers may have jumps e.g. if TER items have been assigned serial numbers
	*/
	
        // Find the atom in the mcs.
        // IMPROVEMENT : check for H insteand of H1 H2 H3 ?
	auto s1 = it->second->residue().chain().chain_identifier();
	auto s2 = it->second->residue().residue_sequence_number();
	auto s3 = it->second->residue().insertion_code();
	auto s4 = it->second->atom_name();
        std::pair<bool, typename Molecular_covalent_structure::Particle_rep> p =  Self::m_info_finder(mcs, s1, s2, s3, s4);
        //Set its index.
        if (p.first) {
          mcs.set_particle_linear_position(p.second, i);
          mcs.set_atom_serial_number_particle(it->first, p.second);
          mcs.get_graph()[p.second].atom = it->second;
	  // std::cerr << "checking serial number/position for " << it->second->atom_name() << " " << it->first << " " << it->second->atom_serial_number() << " " << i << " " << diff << "\n";
        } else {
          // If H3 is not found, it means that the residue is ionised
          // Since the creation of the Molecular structure from res_id only could not provide such information, it's time to add it.
          if (it->second->atom_name() == "H3") {
            std::pair<bool, typename Molecular_covalent_structure::Particle_rep> 
	      n = Self::m_info_finder(mcs, 
				      it->second->residue().chain().chain_identifier(), it->second->residue().residue_sequence_number(), it->second->residue().insertion_code(), "N");
            if (n.first) {
              // It is supposed herein that ionisation can only occur on N terminal residues

              if (mcs.get_graph()[n.second].res_name[0] != 'N') {
                std::cerr << "Adding H3 to non N-terminal residue" << std::endl;
              }

              typename SBL::CSB::T_Particle_info_traits<typename Molecular_covalent_structure::Particle_info>::Builder builder;
              auto p = builder(mcs, *(it->second), "H3", true);
              auto h3 = mcs.add_particle(p);
              mcs.add_bond(h3, n.second);
              mcs.set_particle_linear_position(h3, i);
              mcs.set_atom_serial_number_particle(it->first, h3);
              mcs.get_graph()[h3].atom = it->second;
            }
          }//H3

          if (it->second->atom_name() == "H") {
            std::pair<bool, typename Molecular_covalent_structure::Particle_rep> n = Self::m_info_finder(mcs, it->second->residue().chain().chain_identifier(), it->second->residue().residue_sequence_number(), it->second->residue().insertion_code(), "N");
            if (n.first) {
              // It is supposed herein that ionisation can only occur on N terminal residues
              std::cerr << "Terminal residues with H on N are still not handled." << std::endl;
            }
	    else
	      std::cerr << "Atom name/serial number not handled " << it->second->atom_name() << " " << it->second->atom_serial_number() << "\n";
          }// H
        }// p.first==false
      }

      return i;
    }


    template <class Molecular_covalent_structure_builder_>
    void
    T_Molecular_covalent_structure_loader<Molecular_covalent_structure_builder_>::
    convert_residues(typename Molecular_system::Model& model) {

      typename Molecular_system::Model::Residues_iterator rit = model.residues_begin(), rite = model.residues_end();


      for( ; rit != rite; rit++) {
        
        auto ait = rit->atoms_begin(), aite = rit->atoms_end();

        if (rit->residue_name() == "MSE"){
          for( ; ait != aite; ait++) {

            if (ait->atom_name() == "SE"){
              ait->atom_name() = "SD";
              ait->element() = "S";
            }
          }
          rit->residue_name() = "MET";
        }
      }
    }


    template <class Molecular_covalent_structure_builder_>
    void
    T_Molecular_covalent_structure_loader<Molecular_covalent_structure_builder_>::
    load_molecular_covalent_structures(void) {
      std::size_t nb_fp = Base::m_loaded_file_paths.size();

      Self::m_file_is_valid = std::vector<bool>(nb_fp, false);
      Self::m_number_of_ss_bonds = std::vector<std::size_t>(nb_fp, 0);
      Self::m_number_of_additional_ss_bonds = std::vector<std::size_t>(nb_fp, 0);

      // Retrieve the sequence of aminoacids to build a Molecular_covalent_structure
      std::size_t i = 0;
      for (auto& fp : Base::m_loaded_file_paths) {
        // To ensure that the number of covalent structures match the number of molecular systems, Molecular_covalent_structure are only created for valid files that lead to the generation of a Molecular_system. Because the creation of a valid Molecular_system does not enforce that the Molecular_covalent_structure will be valid, the mapping is only achieved for valid Molecular_covalent_structure (and therefore valid Molecular_system).
        // Check if the Molecular_system_loader was able to process the file
        if (!Base::m_file_is_valid[i]) { continue; }

	 // Residues associated to a given chain: map the chain name to its residues
        std::map<std::string, std::vector<Residue_info>> chain_residue_info;
	// Read the file and identify the residues of a chain
        std::filesystem::path file_path(fp);
        bool b = Self::get_residue_sequence(file_path, chain_residue_info);
	// std::cerr << Num entries in chain_residue_info_map is " << chain_residue_info.size() << "\n";
        if (!b) {
          std::cerr << "The file " << file_path << " is skipped, and associated molecular system not created." << std::endl;
          continue;
        }


	// xfc bug here: chain_residue_info has 2 entries, but we create onl one  mcs => m_molecular_covalent_structures.size()==1
	// operator() does iterate, but dump into the same MCS !!!
        Self::m_molecular_covalent_structures.push_back(Molecular_covalent_structure());
        auto& mcs = Self::m_molecular_covalent_structures.back();
        Molecular_covalent_structure_builder mcs_builder(Self::m_coarse_level, Self::m_allow_incomplete_chains, Self::m_residue_convert);
        b = mcs_builder(chain_residue_info, mcs);

        if (!b) {
          std::cerr << "The molecular covalent graph could not be generated. Skipping file." << std::endl;
          Self::m_molecular_covalent_structures.pop_back();
          continue;
        }

        Self::m_number_of_ss_bonds[i] += Self::add_ss_bonds(Base::m_molecular_systems[i]->get_ss_bonds(), mcs);

        // Retrieve the model with the smallest id
        auto& model = (Base::m_molecular_systems[i]->models().begin())->second;

        // IMPROVEMENT: need to update "index" ? Should ionise be a separate function ?
        Self::ionise(model, mcs, mcs_builder);

        if (Self::m_ss_bond_search) {

          // Bonds are searched for sulfur atoms of cysteins less than 2.1 angstrom apart
          Disulfide_bonds_finder finder;
          finder.add_residues(model.residues_begin(), model.residues_end());
          finder.find_disulfide_bonds();
          const auto& finder_ss_bonds = finder.get_disulfide_bonds();

          std::list<typename Molecular_system::SS_bond> ss_bonds;
          for (auto it = finder_ss_bonds.begin(); it != finder_ss_bonds.end(); ++it) {
            // These SS bonds are only going to be added to the molecular covalent structure and destroyed, thefore their index is meaningless so is the molecular system to which they would be attached
            ss_bonds.push_back(typename Molecular_system::SS_bond(nullptr, 0, it->cys_one.resname, it->cys_one.chain, it->cys_one.resid, it->cys_one.inscode, it->cys_two.resname, it->cys_two.chain, it->cys_two.resid, it->cys_two.inscode));
          }

          Self::m_number_of_additional_ss_bonds[i] += add_ss_bonds(ss_bonds, mcs);
        }

        // If the special residues incorporated for labeling purposes have been converted to their natural equivalent in the covalent structure
        // Then we need to convert them in the molecular system
        if (m_residue_convert)
          Self::convert_residues(model);

        int index = Self::make_covalent_structure_conformation_mapping(model, mcs);

        std::size_t nb_disconnections = Self::disconnect_residues(chain_residue_info, mcs);
        if (!Self::m_allow_incomplete_chains && nb_disconnections > 0) {
          std::cerr << "The molecular covalent structure displays incomplete chains. Skipping file." << std::endl;
          Self::m_molecular_covalent_structures.pop_back();
          continue;
        }

        if (Base::m_loaded_water == true) {
          Self::add_water(model, Self::m_molecular_covalent_structures.back(), mcs_builder, index);
        }

        // The file is said valid since a Molecular_covalent_structure could be built upon
        Self::m_file_is_valid[i] = true;

        ++i;
      }
      return;
    }

    template <class Molecular_covalent_structure_builder_>
    bool
    T_Molecular_covalent_structure_loader<Molecular_covalent_structure_builder_>::
    load(unsigned verbose, std::ostream& out) {
      std::string message;
      if (!Self::check_options(message)) {
        std::cerr << message << std::endl;
        return false;
      }

      // Loads the molecular systems
      Base::load(verbose, out);

      Self::m_molecular_covalent_structures.clear();

      Self::load_molecular_covalent_structures();

      if (verbose) {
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

    template <typename Molecular_covalent_structure_builder_>
    const std::vector<bool>&
    T_Molecular_covalent_structure_loader<Molecular_covalent_structure_builder_>::are_files_valid() const
    {
      return m_file_is_valid;
    }

    // typedef SBL::IO::T_Molecular_covalent_structure_loader<SBL::CSB::Default_molecular_covalent_structure_builder> Default_molecular_covalent_structure_loader;
  } // namespace IO
} // namespace SBL

