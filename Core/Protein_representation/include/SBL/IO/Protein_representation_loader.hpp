#pragma once

/** \file Protein_representation_loader.hpp
    \brief Loader for proteins from PDB files.
    \author Frederic Cazals and Tom Dreyfus and Romain Tetley
    \details
    <b>Namespace</b>: IO\n
    <b>Dependency level</b>: 0\n
    <b>Dependency list</b>: None\n
    <b>External Dependency list</b> : None\n
*/

#include <iostream>
#include <regex>

#include <boost/filesystem.hpp>

#include <SBL/CSB/Molecular_covalent_structure.hpp>
#include <SBL/CSB/Particle_info_for_proteins.hpp>
#include <SBL/CSB/Molecular_covalent_structure_builder_for_proteins.hpp>
#include <SBL/CSB/Disulfide_bonds_finder.hpp>
#include <SBL/CSB/Protein_representation.hpp>

#include <SBL/Models/Atom_with_hierarchical_info_traits.hpp>
#include <SBL/Models/Conformations_file_loader.hpp>

#include <SBL/IO/Molecular_system_loader.h>

namespace SBL {
  namespace IO {
    /**
       \sbl_add_package_main_class{Protein_representation,T_Protein_representation_loader,
       Loader for proteins from PDB files using SBL,
       \tparam ProteinRepresentation A model of SBL::CSB::T_Protein_representation
       \tparam MolecularCovalentStructureBuilder Builder of the covalent structure.
       }
    */
    template <class ProteinRepresentation,
	      class MolecularCovalentStructureBuilder = SBL::CSB::T_Molecular_covalent_structure_builder_for_proteins<typename ProteinRepresentation::Polypeptide_chain::Molecular_covalent_structure>>
    class T_Protein_representation_loader : public IO::Molecular_system_loader<typename ProteinRepresentation::Polypeptide_chain::Particle_traits::Molecular_system>
    {

    public:
      typedef T_Protein_representation_loader<ProteinRepresentation, MolecularCovalentStructureBuilder> Self;

      typedef IO::Molecular_system_loader<typename ProteinRepresentation::Polypeptide_chain::Particle_traits::Molecular_system> Base;

      // TODO: type is given by the molecular system, no ?
      //! Representation of the number type
      typedef typename SBL::EPIC_kernel_with_atom::FT             FT;

      //! \copydoc SBL::CSB::T_Protein_representation
      typedef ProteinRepresentation                                       Protein_representation;

      //! \copydoc SBL::CSB::T_Polypeptide_chain_representation
      typedef typename ProteinRepresentation::Polypeptide_chain           Polypeptide_chain;
      
    private:

      typedef typename Polypeptide_chain::Conformation_type                 Conformation_type;

      typedef typename Polypeptide_chain::Molecular_covalent_structure      Molecular_covalent_structure;

      typedef typename Polypeptide_chain::Particle_traits                   Particle_traits;
      
      typedef SBL::Models::T_Conformation_traits<Conformation_type>       Conformation_traits;
      
      typedef typename Particle_traits::Molecular_system                 Molecular_system;

      typedef typename Molecular_system::Model                           Molecular_geometric_model;

      typedef typename Molecular_covalent_structure::Particle_info    Particle_info;

      typedef SBL::CSB::T_Particle_info_traits<Particle_info>         Particle_info_traits;
      
      typedef typename Particle_info_traits::Finder                   Particle_info_finder;

      typedef SBL::CSB::T_Disulfide_bonds_finder<Particle_traits>      Disulfide_bonds_finder;

      //! \name Attributes
      //! @{

    private:

      static bool                                        s_allow_incomplete_chains;

      //TODO: replace with enumeration
      static unsigned                                    s_coarse_level;
      
      static double                                      s_max_bond_distance;
      
      static bool                                        s_without_disulfide_bonds;

      std::vector<Protein_representation>                m_proteins;
      
      std::vector<std::vector<Molecular_covalent_structure> > m_structures;
      
      std::vector<std::vector<Conformation_type> >        m_conformations_ensembles;
      
      std::vector<unsigned>                              m_number_of_loaded_atoms;
      std::vector<unsigned>                              m_number_of_loaded_residues;
      std::vector<unsigned>                              m_number_of_ss_bonds;
      std::vector<unsigned>                              m_tot_number_of_ss_bonds;

      Particle_info_finder                               m_info_finder;
      
      //! @}
      //! \name Parameters
      //! @{
    
    public:

      //! \fn boost::program_options::options_description add_options(void)const
      //! \brief Build the command line options related to this loader and return them
      //! \return The command line options as defined in the \BOOST_program_options library
      inline boost::program_options::options_description add_options(void)const;
      
      //! \fn void add_input_pdb_file(const std::string& file_name)
      //! \brief Add manually the name of an input PDB file for loading a covalent structure
      //! \param file_name Path to the PDB file to add
      static inline void add_input_pdb_file(const std::string& file_name);

      //! \fn void set_coarse_level(unsigned coarse_level)
      //! \brief Configure the loader to build the covalent structure at different levels
      //! \param coarse_level Building level of the covalent structure (0 : all atoms, 1 : heavy atoms only, 2 : c-alpha only)
      static inline void set_coarse_level(unsigned coarse_level);
      
      //! Set the maximal bond distance between the C of a residue and the N of its next residue.
      static inline void set_max_bond_distance(double max_bond_distance);
      
      //! \fn void set_loaded_water(bool with_water)
      //! \brief Configure the loader to load or not the water molecules
      //! \param with_water Tag to set with or without water
      static inline void set_loaded_water(bool with_water);
      
      static inline bool is_loaded_water(void);
      
      //! \fn void set_loaded_hetatoms(bool with_hetatoms)
      //! \brief Configure the loader to load or not the hetero-atoms
      //! \param with_hetatoms Tag to set with or without hetero-atoms
      static inline void set_loaded_hetatoms(bool with_hetatoms);
      
      static inline bool is_loaded_hetatoms(void);

      //! Set the load incomplete residues tag.
      static inline void set_allow_incomplete_chains(bool with_incomplete_chains);
      
      //! \fn void set_without_disulfide_bonds(bool without_ss)
      //! \brief Configure the loader not to build disulfide bonds
      //! \param without_ss Tag to set with or without disulfide bonds
      static inline void set_without_disulfide_bonds(bool without_ss);

      //! \fn void set_occupancy_factor(unsigned i)
      //! \brief Selection policy for atoms in the input PDB files with no alternate location and occupancy not equal to 1
      //! \param i Occupancy value. Allowed values are: 1 (all), 2 (forbbiden, default), 3 (none), 4 (max), 5 (min)
      static inline void set_occupancy_factor(unsigned i);
      
      static inline unsigned get_occupancy_factor(void);

      //! \fn void set_alternate_coordinate(char altc)
      //! \brief Alternate coordinates: alternative to be used
      //! \param altc Alternate coordinate value
      static inline void set_alternate_coordinate(char altc);

      //! \fn void set_PDB_model_number(unsigned n)
      //! \brief ID of the model to be loaded frome the PDB file (default is 1)
      //! \param n Number of the model
      static inline void set_PDB_model_number(unsigned n);

      //! \fn void set_loaded_chains(const std::string& chains)
      //! \brief Subset of chains to be loaded : do it for all input PDB files
      //! \param chains Concatenated list of chains
      static inline void set_loaded_chains(const std::string& chains);
      
      static inline std::string get_loaded_chains(void);

      //! \fn void set_loaded_chains(unsigned i, const std::string& chains)
      //! \brief Subset of chains to be loaded : do it for the ith input PDB file
      //! \param i Number of the PDB file for which chains are specified
      //! \param chains Concatenated list of chains
      static inline void set_loaded_chains(unsigned i, const std::string& chains);
      
      static inline std::string get_loaded_chains(unsigned i);

      //! @}
      //! \name Access
      //! @{
    
    public:
      
      //! \fn const std::string& get_input_file_name(void)const
      //! \brief Return the name of the input file when only one is given.
      //! \return The name of the input PDB file.
      inline const std::string& get_input_file_name(void)const;

      //! \fn const std::string& get_input_file_name(unsigned i)const
      //! \brief Return the name of the ith input file.
      //! \param i Number of the input PDB file
      //! \return The name of the ith input PDB file.
      inline const std::string& get_input_file_name(unsigned i)const;

      //! \fn unsigned get_model_number(void)
      //! \brief Return the number of the selected model for the input PDB files
      //! \return Number of the model.
      static inline unsigned get_model_number(void);
      
      //! \fn unsigned get_number_of_loaded_proteins(void)const
      //! \brief Return the number of successfuly loaded PDB files
      //! \return Number of loaded proteins
      inline unsigned get_number_of_loaded_proteins(void)const;

      //! \fn const Protein_representation& get_protein(unsigned i)const
      //! \brief Return the ith loaded protein (const).
      //! \param i number of the protein to return
      //! \return a built instance of SBL::CSB::T_Protein_representation
      inline const Protein_representation& get_protein(unsigned i)const;

      //! \fn Protein_representation& get_protein(unsigned i)
      //! \brief Return the ith loaded protein .
      //! \param i number of the protein to return
      //! \return a built instance of SBL::CSB::T_Protein_representation
      inline Protein_representation& get_protein(unsigned i);

      //! @}
      //! \name Requirements
      //! @{
    
    public:

      //! \copydoc SBL::IO::Loader_base::load
      inline bool load(unsigned verbose = 0, std::ostream& out = std::cout);

      //! \copydoc SBL::IO::Loader_base::get_output_prefix
      inline std::string get_output_prefix(void)const;

      //! \copydoc SBL::IO::Loader_base::get_name
      inline std::string get_name(void)const;

      //! @}
      //! \name Internal
      //! @{
    
    private:

      inline int make_covalent_structure_conformation_mapping(typename Molecular_system::Model& model, Molecular_covalent_structure& structure);

      inline void add_water(typename Molecular_system::Model& model, Molecular_covalent_structure& structure, const MolecularCovalentStructureBuilder& builder, int index);
      
      inline std::string get_output_prefix_from_pdb(const std::string& file_name)const;

      inline bool check_structure_options(const std::string& file_name, std::string& message)const;

      inline bool check_conformations_options(const std::string& file_name, std::string& message)const;

      //TODO: should take a const molecular_system
      inline bool load_covalent_structure(Molecular_system& molecular_system);

      //TODO: should take a const molecular_system
      inline bool load_protein_representation(Molecular_system& molecular_system);
      
      inline std::string get_chain_ids(const std::string& pdb_file_name, unsigned num);

      inline void statistics(std::ostream& out);

      template <class OutputIterator>
      inline OutputIterator gather_missing_residues(typename Molecular_system::Model& model, OutputIterator out)const;

      //! @}

    };//end class T_Protein_representation_loader

    template <class ProteinRepresentation, class MolecularCovalentStructureBuilder>
    unsigned T_Protein_representation_loader <ProteinRepresentation, MolecularCovalentStructureBuilder>::s_coarse_level = 0;
    
    template <class ProteinRepresentation, class MolecularCovalentStructureBuilder>
    double T_Protein_representation_loader <ProteinRepresentation, MolecularCovalentStructureBuilder>::s_max_bond_distance = 3;
    
    template <class ProteinRepresentation, class MolecularCovalentStructureBuilder>
    bool T_Protein_representation_loader <ProteinRepresentation, MolecularCovalentStructureBuilder>::s_allow_incomplete_chains = false;
    
    template <class ProteinRepresentation, class MolecularCovalentStructureBuilder>
    bool T_Protein_representation_loader <ProteinRepresentation, MolecularCovalentStructureBuilder>::s_without_disulfide_bonds = false;
    
    template <class ProteinRepresentation, class MolecularCovalentStructureBuilder>
    boost::program_options::options_description
    T_Protein_representation_loader <ProteinRepresentation, MolecularCovalentStructureBuilder>::
    add_options(void) const
    {
      std::cerr << "add option in Protein_representation" << std::endl;
      auto base_options = Base::add_options();

      boost::program_options::options_description options("Protein representation loader");
      options.add_options()
          ("coarse-level",
              boost::program_options::value<unsigned>(&Self::s_coarse_level)->default_value(0),
              "coarse level (0 : none, 1 : heavy atoms, 2 : residues)")
          ("max-bond-distance",
              boost::program_options::value<double>(&Self::s_max_bond_distance)->default_value(3),
              "Maximal bond distance between C of a residue and N of the next residue (3 Angstrom by default)")
          ("no-ss-bonds",
              boost::program_options::value<bool>(&Self::s_without_disulfide_bonds)->default_value(false)->implicit_value(true),
              "does not perform disulfide bonds calculations")
          ("allow-incomplete-chains",
              boost::program_options::value<bool>(&Self::s_allow_incomplete_chains)->default_value(false)->implicit_value(true),
              "Allows to load residues even if there are missing ones");

      base_options.add(options);

      return base_options;
    }

    //XRT: discuss this with Tom
    template <class ProteinRepresentation, class MolecularCovalentStructureBuilder>
    const std::string&
    T_Protein_representation_loader <ProteinRepresentation, MolecularCovalentStructureBuilder>::
    get_input_file_name(void)const
    {
      return Base::s_file_names[0];
    }

    //XRT: discuss this with Tom
    template <class ProteinRepresentation, class MolecularCovalentStructureBuilder>
    const std::string&
    T_Protein_representation_loader <ProteinRepresentation, MolecularCovalentStructureBuilder>::
    get_input_file_name(unsigned i)const
    {
      assert(i < Base::s_file_names.size());
      return Base::s_file_names[i];
    }

    template <class ProteinRepresentation, class MolecularCovalentStructureBuilder>
    void
    T_Protein_representation_loader <ProteinRepresentation, MolecularCovalentStructureBuilder>::
    add_input_pdb_file(const std::string& file_name)
    {
      Base::s_file_names.push_back(file_name);
    }

    template <class ProteinRepresentation, class MolecularCovalentStructureBuilder>
    void
    T_Protein_representation_loader <ProteinRepresentation, MolecularCovalentStructureBuilder>::
    set_coarse_level(unsigned coarse_level)
    {
      Self::s_coarse_level = coarse_level;
    }

    template <class ProteinRepresentation, class MolecularCovalentStructureBuilder>
    void
    T_Protein_representation_loader <ProteinRepresentation, MolecularCovalentStructureBuilder>::
    set_max_bond_distance(double max_bond_distance)
    {
      Self::s_max_bond_distance = max_bond_distance;
    }

    template <class ProteinRepresentation, class MolecularCovalentStructureBuilder>
    void
    T_Protein_representation_loader <ProteinRepresentation, MolecularCovalentStructureBuilder>::
    set_allow_incomplete_chains(bool with_incomplete_chains)
    {
      Self::s_allow_incomplete_chains = with_incomplete_chains;
    }

    template <class ProteinRepresentation, class MolecularCovalentStructureBuilder>
    void
    T_Protein_representation_loader <ProteinRepresentation, MolecularCovalentStructureBuilder>::
    set_without_disulfide_bonds(bool without_ss)
    {
      Self::s_without_disulfide_bonds = without_ss;
    }
    
    template <class ProteinRepresentation, class MolecularCovalentStructureBuilder>
    unsigned
    T_Protein_representation_loader <ProteinRepresentation, MolecularCovalentStructureBuilder>::
    get_number_of_loaded_proteins(void)const
    {
      return this->m_structures.size();
    }

    template <class ProteinRepresentation, class MolecularCovalentStructureBuilder>
    const ProteinRepresentation&
    T_Protein_representation_loader <ProteinRepresentation, MolecularCovalentStructureBuilder>::
    get_protein(unsigned i)const
    {
      assert(i < this->get_number_of_loaded_proteins());
      return this->m_proteins[i];
    }

    template <class ProteinRepresentation, class MolecularCovalentStructureBuilder>
    ProteinRepresentation&
    T_Protein_representation_loader <ProteinRepresentation, MolecularCovalentStructureBuilder>::
    get_protein(unsigned i)
    {
      assert(i < this->get_number_of_loaded_proteins());
      return this->m_proteins[i];
    }

    template <class ProteinRepresentation, class MolecularCovalentStructureBuilder>
    int
    T_Protein_representation_loader <ProteinRepresentation, MolecularCovalentStructureBuilder>::
    make_covalent_structure_conformation_mapping(typename Molecular_system::Model& model, Molecular_covalent_structure& structure)
    {
      //First initializes all mapping to -1:
      for(unsigned i = 0; i < structure.get_number_of_particles(); i++) {
        structure.set_particle_position(i, -1);
      }

      //Second, for each particle in the model, find the corresponding
      //vertex, and set it to its index in the model, i.e its order of
      //appearence in the PDB file. We need to sort the atoms by their
      //atomic_serial_number :
      std::map<int, const typename Molecular_system::Atom*> index_to_atom;
      for(typename Molecular_system::Model::Atoms_const_iterator it = model.atoms_begin();  it != model.atoms_end(); it++)
      {
        index_to_atom.insert(std::make_pair(it->atom_serial_number(), &*it));
      }
      
      int i = 0;
      for(typename std::map<int, const typename Molecular_system::Atom*> ::const_iterator it = index_to_atom.begin(); it != index_to_atom.end(); it++, i++)
      {
        //Find the atom in the structure.
        std::pair<bool, typename Molecular_covalent_structure::Particle_rep> p = this->m_info_finder(structure, it->second->residue().chain().chain_identifier(), it->second->residue().residue_sequence_number(), it->second->residue().insertion_code(), it->second->atom_name());
        //Set its index.
        if(p.first)
        {
          structure.set_particle_position(p.second, i);
        }
      }
      if(Self::s_without_disulfide_bonds)
        return i;
      
      //Finally add disulfide bonds
      Disulfide_bonds_finder finder;
      finder.add_residues(model.residues_begin(), model.residues_end());
      //TODO : handle the verbosity
      finder.find_disulfide_bonds(1, std::cout);
      this->m_tot_number_of_ss_bonds.back() = finder.get_disulfide_bonds().size();
      
      for(unsigned i = 0; i < finder.get_disulfide_bonds().size(); i++)
      {
        const  typename Disulfide_bonds_finder::Disulfide_bond& bond = finder.get_disulfide_bonds()[i];
        std::pair<bool, typename Molecular_covalent_structure::Particle_rep> p1 = this->m_info_finder(structure, bond.cys_one.chain, bond.cys_one.resid, bond.cys_one.inscode, "SG");
        std::pair<bool, typename Molecular_covalent_structure::Particle_rep> p2 = this->m_info_finder(structure, bond.cys_two.chain, bond.cys_two.resid, bond.cys_two.inscode, "SG");
	  
        if(p1.first && p2.first)
        {
          structure.add_bond(p1.second, p2.second);
          this->m_number_of_ss_bonds.back()++;
        }
      }

      return i;
    }

    template <class ProteinRepresentation, class MolecularCovalentStructureBuilder>
    void
    T_Protein_representation_loader <ProteinRepresentation, MolecularCovalentStructureBuilder>::
    add_water(typename Molecular_system::Model& model, Molecular_covalent_structure& structure, const MolecularCovalentStructureBuilder& builder, int index)
    {
      for(typename Molecular_system::Model::Residues_iterator it = model.residues_begin(); it != model.residues_end(); it++)
      {
        if(it->residue_name().compare("HOH") == 0)
        {
          typename Molecular_covalent_structure::Particle_rep o = builder.add_water(*it, structure);
          structure.set_particle_position(o, index);
          index++;
        }
      }
      
    }
    
    template <class ProteinRepresentation, class MolecularCovalentStructureBuilder>
    std::string
    T_Protein_representation_loader <ProteinRepresentation, MolecularCovalentStructureBuilder>::
    get_output_prefix_from_pdb(const std::string& file_name)const
    {
      boost::filesystem::path path(file_name);
      std::ostringstream prefix_oss;
      prefix_oss << "_cs_pdb_files_"  << path.stem().string() << "_";
      return prefix_oss.str();
    }
    
    template <class ProteinRepresentation, class MolecularCovalentStructureBuilder>
    std::string
    T_Protein_representation_loader <ProteinRepresentation, MolecularCovalentStructureBuilder>::
    get_output_prefix(void)const
    {
      std::ostringstream prefix_oss;
      
      // names of pdb files
      for(unsigned i = 0; i < Base::s_file_names.size(); i++) prefix_oss << this->get_output_prefix_from_pdb(Base::s_file_names[i]);
      // xfc: adding chains spec in output prefix
      for(unsigned i = 0; i < Base::s_loaded_chains.size(); i++)  prefix_oss << "_chains_" << Base::s_loaded_chains[i];
      
      if(Base::s_occupancy_mode != 2)	prefix_oss << "_p_" << Base::s_occupancy_mode << "_";
      if(Base::s_load_water)	prefix_oss << "_w_";
      if(Base::s_load_hetatms)	prefix_oss << "_hetatms_";
      if(Base::s_water_B_factor_limit != 80)	prefix_oss << "_B_" << Base::s_water_B_factor_limit << "_";

      return prefix_oss.str();
    }

    template <class ProteinRepresentation, class MolecularCovalentStructureBuilder>
    std::string
    T_Protein_representation_loader <ProteinRepresentation, MolecularCovalentStructureBuilder>::
    get_name(void)const
    {
      return "SBL::IO::T_Protein_representation_loader";
    }

    template <class ProteinRepresentation, class MolecularCovalentStructureBuilder>
    bool
    T_Protein_representation_loader <ProteinRepresentation, MolecularCovalentStructureBuilder>::
    check_structure_options(const std::string& file_name, std::string& message)const
    {
      std::ostringstream oss;
      oss << "Error: ";
      if(file_name.compare("") == 0)
      {
        oss << " You have to provide a input file name.";
        message = oss.str();
        return false;
      }
      else
      {
        std::ifstream in(file_name.c_str());
        if(!in.is_open())
        {
          oss << "Cannot open " << file_name << " .";
          message = oss.str();
          return false;
        }
        in.close();
      }

      return true;
    }

    template <class ProteinRepresentation, class MolecularCovalentStructureBuilder>
    bool
    T_Protein_representation_loader <ProteinRepresentation, MolecularCovalentStructureBuilder>::
    check_conformations_options(const std::string& file_name, std::string& message)const
    {
      std::ostringstream oss;
      oss << "Error: ";
      if(file_name.compare("") == 0)
      {
        oss << " You have to provide a input file name.";
        message = oss.str();
        return false;
      }
      else
      {
        std::smatch m;
        std::regex e ("\\b(\\d+)-(.*)");
        if(std::regex_match(file_name, m, e))
        {
          std::ifstream in(m[2].str().c_str());
          if(!in.is_open())
          {
            oss << "Cannot open " << file_name << " .";
            message = oss.str();
            return false;
          }
          in.close();
        }
        else
        {
          oss << "Expression not of the form <number>-<path> : " << file_name << " .";
          message = oss.str();
          return false;
        }
      }

      if(Base::s_occupancy_mode > 5)
      {
        oss << " You have to specify a valid occupancy mode.";
        message = oss.str();
        return false;
      }

      return true;
    }

    template <class ProteinRepresentation, class MolecularCovalentStructureBuilder>
    std::string
    T_Protein_representation_loader <ProteinRepresentation, MolecularCovalentStructureBuilder>::
    get_chain_ids(const std::string& pdb_file_name, unsigned num)
    {
      //TODO : to reimplement
      std::string chain_ids;
      //     if(ok){
      // for(typename Molecular_system::Model::Chains_iterator it = systems[0].get_model(Base::s_model_number).chains_begin(); it != systems[0].get_model(Base::s_model_number).chains_end(); it++)
      //   {
      //     std::ostringstream oss;
      //     oss << it->chain_identifier();
      //     chain_ids += oss.str();
      //   }
      //     }
      return chain_ids;
    }

    template <class ProteinRepresentation, class MolecularCovalentStructureBuilder>
    bool
    T_Protein_representation_loader <ProteinRepresentation, MolecularCovalentStructureBuilder>::
    load_covalent_structure(Molecular_system& molecular_system)
    {
      bool ok = false;
      this->m_proteins.push_back(Protein_representation());
      this->m_structures.push_back(std::vector<Molecular_covalent_structure>());
      this->m_number_of_ss_bonds.push_back(0);
      this->m_tot_number_of_ss_bonds.push_back(0);

      // load_covalent_strucutre should not be applied on a molecular_system
      // that didn't load the s_model_number model
      assert(molecular_system.has_model(Base::s_model_number));

      std::vector<std::pair<char, int> > missing_residues;
      this->gather_missing_residues(molecular_system.get_model(Base::s_model_number), std::back_inserter(missing_residues));

      if(!missing_residues.empty()) {
        std::cerr << "There are " << missing_residues.size() << " missing residues (chain id, res id):";
        for(std::size_t i = 0; i < missing_residues.size(); i++) {
          std::cerr << " (" << missing_residues[i].first << ", " << missing_residues[i].second << ")";
        }
        std::cerr << std::endl;
      }

      if(!Self::s_allow_incomplete_chains && !missing_residues.empty()) {
          return false;
      }

      this->m_number_of_loaded_atoms.push_back(molecular_system.get_model(Base::s_model_number).number_of_atoms());
      this->m_number_of_loaded_residues.push_back(molecular_system.get_model(Base::s_model_number).number_of_residues());

      this->m_structures.back().push_back(Molecular_covalent_structure());

      MolecularCovalentStructureBuilder builder(Self::s_coarse_level, Self::s_max_bond_distance);
      bool b = builder(molecular_system.get_model(Base::s_model_number), this->m_structures.back().back());
      if(!b) {
        this->m_structures.back().pop_back();
      } else {
        int index = this->make_covalent_structure_conformation_mapping(molecular_system.get_model(Base::s_model_number), this->m_structures.back().back());
        this->add_water(molecular_system.get_model(Base::s_model_number), this->m_structures.back().back(), builder, index);
      }
      return ok;
    }
    
    template <class ProteinRepresentation, class MolecularCovalentStructureBuilder>
    bool
    T_Protein_representation_loader <ProteinRepresentation, MolecularCovalentStructureBuilder>::
    load_protein_representation(Molecular_system& molecular_system)
    {
      //TODO : checks output and print info message

      this->load_covalent_structure(molecular_system);
      std::cerr << "covalent_structure loaded" << std::endl;
      std::cerr << "this->m_structures.back().size() " << this->m_structures.back().size() << std::endl;
      for(size_t i = 0; i < this->m_structures.back().size(); i++) {
        char current_chain_id = ' ';
        std::vector<FT> coords;
        for(typename Molecular_covalent_structure::Particles_iterator it = this->m_structures.back()[i].particles_begin(); it != this->m_structures.back()[i].particles_end(); it++) {
          current_chain_id = this->m_structures.back()[i].get_graph()[*it].chain_id;
          coords.push_back(this->m_structures.back()[i].get_graph()[*it].atom->x());
          coords.push_back(this->m_structures.back()[i].get_graph()[*it].atom->y());
          coords.push_back(this->m_structures.back()[i].get_graph()[*it].atom->z());
        }

        this->m_conformations_ensembles.push_back(std::vector<Conformation_type>());
        this->m_conformations_ensembles.back().push_back(Conformation_type());

        Conformation_traits::build(coords.size(), coords.begin(), coords.end(), this->m_conformations_ensembles.back().back());
        std::size_t j = i;
        char chain_id = molecular_system.get_model(Base::s_model_number).chains_begin()->chain_identifier();
        std::cerr << "before while" << std::endl;
        //TODO: What does this do ? Seem to look for a new chain_id ?
        while(chain_id != current_chain_id) {
          j++;
          chain_id = molecular_system.get_model(Base::s_model_number).chains_begin()->chain_identifier();
        }
        std::cerr << "after while" << std::endl;
        this->m_proteins.back().create_chain(chain_id, molecular_system.get_model(Base::s_model_number), this->m_structures.back()[i], this->m_conformations_ensembles.back().back());

        //TODO: reintroduce name of protein ?
        // boost::filesystem::path pdb_path(Base::s_file_names[pos]);
        // this->m_proteins.back().get_name() = pdb_path.stem().string();
      }
      return true;
    }

    template <class ProteinRepresentation, class MolecularCovalentStructureBuilder>
    bool
    T_Protein_representation_loader <ProteinRepresentation, MolecularCovalentStructureBuilder>::
    load(unsigned verbose, std::ostream& out)
    {
      // Creates the Molecular_systems
      Base::build();

      for (auto s : Base::molecular_systems) {
        for (auto m : s->models()) {
          for (auto c : m.second.chains()) {
            std::cerr << "nb res : " << c.second.residues().size() << std::endl;
          }
        }
      }

      std::string message;
      if(!Base::check_options(message))
      {
        std::cerr << message << std::endl;
        return false;
      }
      
      for(auto m_s : Base::molecular_systems)
        if(!this->load_protein_representation(*m_s)) {
          return false;
        }

      if(verbose) {
        out << "Covalent Structure File Loader statistics: " << std::endl;
        this->statistics(out);
      }
      
      return true;
    }

    template <class ProteinRepresentation, class MolecularCovalentStructureBuilder>
    void
    T_Protein_representation_loader <ProteinRepresentation, MolecularCovalentStructureBuilder>::
    statistics(std::ostream& out){
      out << "Number of loaded proteins: " << this->get_number_of_loaded_proteins() << std::endl;
      out << "Details for each protein :" << std::endl;

      for(unsigned i = 0; i < this->get_number_of_loaded_proteins(); i++){
	      out << "-- structure " << (i+1) << ":" << std::endl;
	      out << "-- -- Number of loaded atoms: " << this->m_number_of_loaded_atoms[i] << std::endl;
	      out << "-- -- Number of loaded residues: " << this->m_number_of_loaded_residues[i] << std::endl;
	      this->get_protein(i).statistics(out);
	    
	      if (!Self::s_without_disulfide_bonds){
	        out << "-- -- Number of built disulfide bonds: " << this-> m_number_of_ss_bonds[i] << " / " << this->m_tot_number_of_ss_bonds[i] << std::endl;
	      }
	    }
    }

    template <class ProteinRepresentation, class MolecularCovalentStructureBuilder>
    template <class OutputIterator>
    OutputIterator
    T_Protein_representation_loader <ProteinRepresentation, MolecularCovalentStructureBuilder>::
    gather_missing_residues(typename Molecular_system::Model& model, OutputIterator out)const
    {
      for(typename Molecular_system::Model::Chains_const_iterator it = model.chains_begin(); it != model.chains_end(); it++)
      {
        int last_resid = -1;
        for(typename Molecular_system::Model::Chain::Residues_const_iterator jt = it->residues_begin(); jt != it->residues_end(); jt++)
        {
          int resid = jt->residue_sequence_number();
          if(last_resid >= 0)
            for(int id = last_resid + 1; id < jt->residue_sequence_number(); id++)
            {
              *out = std::make_pair(it->chain_identifier(), id);
            }
          last_resid = resid;
        }
      }

      return out;
    }

    template <class ProteinRepresentation, class MolecularCovalentStructureBuilder>
    unsigned
    T_Protein_representation_loader <ProteinRepresentation, MolecularCovalentStructureBuilder>::
    get_model_number(void)
    {
      return Base::s_model_number;
    }

  }//end namespace IO

}//end namespace SBL
