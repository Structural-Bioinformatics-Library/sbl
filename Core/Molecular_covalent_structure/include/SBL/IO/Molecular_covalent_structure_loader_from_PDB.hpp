// Copyright (c) 2008-2014 Inria Sophia Antipolis - Méditerranée (France).
// All rights reserved.
//
// This file is part of the STRUCTURAL BIOINFORMATICS LIBRARY (SBL, see http://sbl.inria.fr).
// Inria freely grants, for the duration of the copyright, the worldwide non-exclusive right
// to use this file for non-commercial research purposes only.
// This file remains at your institution and is not published, distributed, 
// or otherwise transferred or made available to other than institution employees
// and students involved in research under your supervision.
//
// NO COMMERCIAL USE, EXPLOITATION NOR DISTRIBUTION IS AUTHORIZED BY THIS LICENSE. 
// PLEASE CONTACT Inria IF SUCH USE IS DESIRED (sbl-contact@inria.fr).
//
// This file is provided "as is" and user undertakes to use the file on its own and entire liability. 
// Any express or implied warranties, including, but not limited to, the implied warranties of merchantability 
// and fitness for a particular purpose are disclaimed.
//
// You should have received a copy of the license along with SBL (see LICENSE.txt). 
// If not, see <http://sbl.inria.fr/license>
//
// Author(s)     : Frédéric Cazals <frederic.cazals@inria.fr>
//                 Tom Dreyfus <tom.dreyfus@inria.fr>
//                
//                

#ifndef _SBL_MODELS_MOLECULAR_COVALENT_STRUCTURE_LOADER_FROM_PDB_HPP_
#define _SBL_MODELS_MOLECULAR_COVALENT_STRUCTURE_LOADER_FROM_PDB_HPP_

/** \file Molecular_covalent_structure_loader_from_PDB.hpp
   \brief Loader for covalent structures from PDB files.
   \author Frederic Cazals and Tom Dreyfus
   \details 
   <b>Namespace</b>: None\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :

   \li ESBTL
*/

#ifndef _SBL_MODULE_LOADER_BASE_HPP_
#include <SBL/IO/Loader_base.hpp>
#endif

#ifndef _ESBTL_DEFAULT_H_
#define _ESBTL_DEFAULT_H_
#include <ESBTL/default.h>
#endif

#ifndef _ESBTL_CGAL_EPIC_KERNEL_WITH_ATOM_H_
#define _ESBTL_CGAL_EPIC_KERNEL_WITH_ATOM_H_
#include <ESBTL/CGAL/EPIC_kernel_with_atom.h>
#endif

#ifndef _BOOST_FILESYSTEM_HPP_
#define _BOOST_FILESYSTEM_HPP_
#include <boost/filesystem.hpp>
#endif

#ifndef _ESBTL_LINE_READER_WITH_INFO_H_
#define _ESBTL_LINE_READER_WITH_INFO_H_
#include <ESBTL/line_reader_with_info.h>
#endif

#ifndef _SBL_CSB_MOLECULAR_COVALENT_STRUCTURE_HPP_
#include <SBL/CSB/Molecular_covalent_structure.hpp>
#endif

#ifndef _SBL_CSB_PARTICLE_INFO_FOR_PROTEINS_HPP_
#include <SBL/CSB/Particle_info_for_proteins.hpp>
#endif

#ifndef _SBL_CSB_MOLECULAR_COVALENT_STRUCTURE_BUILDER_FOR_PROTEINS_HPP_
#include <SBL/CSB/Molecular_covalent_structure_builder_for_proteins.hpp>
#endif

#ifndef _SBL_MODELS_ATOM_WITH_HIERARCHICAL_INFO_TRAITS_HPP_
#include <SBL/Models/Atom_with_hierarchical_info_traits.hpp>
#endif

#ifndef _SBL_CSB_DISULFIDE_BONDS_FINDER_HPP_
#include <SBL/CSB/Disulfide_bonds_finder.hpp>
#endif

namespace SBL
{

  namespace IO
  {

    //List of classes
    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class PDBLineFormat>
    class T_Molecular_covalent_structure_loader_from_PDB;

    /**
       \sbl_add_package_main_class{Molecular_covalent_structure, T_Molecular_covalent_structure_loader_from_PDB,
       Loader for covalent structures from PDB files using ESBTL,

       Loader for covalent structures from PDB files using ESBTL; For now\, it loads everything except heteroatoms and water molecules.

       \tparam ParticleTraits Traits class providing the particle type

       \tparam MolecularCovalentStructure Graph representation of a covalent structure.

       \tparam MolecularCovalentStructureBuilder Builder of the covalent structure.

       \tparam PDBLineFormat Format of a line in a PDB file\, determining wether a field of a line is mandatory or not (default is  ESBTL::Line_format<>)
       }
    */
    template <class ParticleTraits,
	      class MolecularCovalentStructure = SBL::CSB::T_Molecular_covalent_structure<SBL::CSB::T_Particle_info_for_proteins<ParticleTraits> >,
	      class MolecularCovalentStructureBuilder = SBL::CSB::T_Molecular_covalent_structure_builder_for_proteins<MolecularCovalentStructure>,
	      class PDBLineFormat = ESBTL::PDB::Line_format<> >
    class T_Molecular_covalent_structure_loader_from_PDB : public SBL::IO::Loader_base
    {

      //Types

    public:
  
      typedef T_Molecular_covalent_structure_loader_from_PDB
      <ParticleTraits,
       MolecularCovalentStructure,
       MolecularCovalentStructureBuilder,
       PDBLineFormat>                                                     Self;

	  //! \copydoc SBL::IO::Loader_base
      typedef SBL::IO::Loader_base                                        Base;
	  //! Representation of the number type.
      typedef typename ESBTL::CGAL::EPIC_kernel_with_atom::FT             FT;

      
      typedef typename ParticleTraits::Molecular_system                  Molecular_system;
    
      //! Builder of ESBTL molecular systems including all atoms that are read.
      typedef ESBTL::All_atom_system_builder<Molecular_system>       All_atom_system_builder;

      struct Is_loaded_atom;

      //! Selector checking wheter an atom has to be included in a ESBTL molecular system or not.
      typedef ESBTL::Generic_line_selector<Is_loaded_atom>            PDB_line_selector_one_system;

      typedef typename MolecularCovalentStructure::Particle_info      Particle_info;

      typedef SBL::CSB::T_Particle_info_traits<Particle_info>         Particle_info_traits;

      //XRT: To replace the particle traits from below, see this with Tom
      typedef typename Particle_info_traits::Particle_traits          Particle_traits;
      
      typedef typename Particle_info_traits::Finder                   Particle_info_finder;

      // typedef SBL::Models::T_Atom_with_hierarchical_info_traits
      // <ESBTL::CGAL::EPIC_kernel_with_atom,
      //  ESBTL::Default_system_items>                                   Particle_traits;
      
      typedef SBL::CSB::T_Disulfide_bonds_finder<ParticleTraits>      Disulfide_bonds_finder;

      //! Enumeration of the different policies for the occupancy of an atom.
      enum Occ_pol 
	{
	  OP_ALL = 1,
	  OP_FORBIDDEN = 2,
	  OP_NONE = 3,
	  OP_MAX = 4,
	  OP_MIN = 5,
	  OP_LIST = 6
	}; //enum to select the occupancy policy
  
      //! Occupancy policy: there is no occupancy.
      typedef ESBTL::No_occupancy_policy<PDBLineFormat>                  No_occupancy_policy;
  
      //! Occupancy policy: all kind of occupancy is accepted.
      typedef ESBTL::Accept_all_occupancy_policy<PDBLineFormat>          Accept_all_occupancy_policy;
  
      //! Occupancy policy: accept only if there is no occupancy.
      typedef ESBTL::Accept_none_occupancy_policy<PDBLineFormat>         Accept_none_occupancy_policy;
  
      //! Occupancy policy: accept only atoms with their maximal occupancy.
      typedef ESBTL::Max_occupancy_policy<PDBLineFormat>                 Max_occupancy_policy;
  
      //! Occupancy policy: accept only atoms with their minimal occupancy.
      typedef ESBTL::Min_occupancy_policy<PDBLineFormat>                 Min_occupancy_policy;

      //! \name Attributes
      //! @{


      //! File names for pdb, one per conformations ensemble.
      static std::vector<std::string>                    s_pdb_file_names;

      static bool                                        s_is_loaded_water;

      static bool                                        s_is_loaded_hetatoms;

      static bool                                        s_allow_incomplete_chains;
      
      static unsigned                                    s_coarse_level;
            
      static double                                      s_max_bond_distance;
      
      static bool                                        s_without_disulfide_bonds;

      //! Occupancy policy mode.
      static unsigned                                    s_occupancy_mode;

      //! List of chains to be loaded (if empty, all of them are loaded).
      static std::vector<std::string>                    s_loaded_chains;

      std::vector<std::vector<Molecular_system> >        m_systems;
      
      //! Collection of loaded structures.
      std::vector<MolecularCovalentStructure>            m_structures;
      
      std::vector<unsigned>                              m_number_of_loaded_atoms;
      
      std::vector<unsigned>                              m_number_of_ss_bonds;
      
      std::vector<unsigned>                              m_tot_number_of_ss_bonds;

      Particle_info_finder                               m_info_finder;
      
      //! @}
      //! \name Parameters
      //! @{


      inline boost::program_options::options_description add_options(void)const;

      //! Return the name of the input file when only one is given.
      //inline const std::string& get_input_file_name(void)const;

      //! Return the name of the ith input file.
      //inline const std::string& get_input_file_name(unsigned i)const;

      //! \brief Add manually the name of an input PDB file.
      static inline void add_input_file_name(const std::string& file_name);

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
      
      //! \fn void set_loaded_hetatoms(bool with_hetatoms)
      //! \brief Configure the loader to load or not the hetero-atoms
      //! \param with_hetatoms Tag to set with or without hetero-atoms
      static inline void set_loaded_hetatoms(bool with_hetatoms);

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

      //! \fn void set_loaded_chains(const std::string& chains)
      //! \brief Subset of chains to be loaded : do it for all input PDB files
      //! \param chains Concatenated list of chains
      static inline void set_loaded_chains(const std::string& chains);

      //! \fn void set_loaded_chains(unsigned i, const std::string& chains)
      //! \brief Subset of chains to be loaded : do it for the ith input PDB file
      //! \param i Number of the PDB file for which chains are specified
      //! \param chains Concatenated list of chains
      static inline void set_loaded_chains(unsigned i, const std::string& chains);

      //! @}
      //! \name Access
      //! @{


      //! Number of loaded covalent structures.
      inline unsigned get_number_of_loaded_covalent_structures(void)const;

      //! ith covalent structure (const).
      inline const MolecularCovalentStructure& get_covalent_structure(unsigned i)const;

      //! ith covalent structure.
      inline MolecularCovalentStructure& get_covalent_structure(unsigned i);

      //! @}
      //! \name Requirements
      //! @{


      //! \copydoc SBL::IO::Loader_base::load
      inline bool load(unsigned verbose = false, std::ostream& out = std::cout);

      //! \copydoc SBL::IO::Loader_base::get_output_prefix
      inline std::string get_output_prefix(void)const;

      //! \copydoc SBL::IO::Loader_base::get_name
      inline std::string get_name(void)const;

      //! \copydoc SBL::IO::Loader_base::check_options
      inline bool check_options(std::string& message)const;

      //! @}
      //! \name Internal
      //! @{


      inline int make_covalent_structure_conformation_mapping(const typename Molecular_system::Model& model, MolecularCovalentStructure& structure);

      inline void add_water(typename Molecular_system::Model& model, MolecularCovalentStructure& structure, const MolecularCovalentStructureBuilder& builder, int index);
      
      inline std::string get_output_prefix_from_pdb(const std::string& file_name)const;

      inline bool check_options(const std::string& file_name, std::string& message)const;

      inline bool load_covalent_structure_from_pdb(const std::string& pdb_file_name);
      
      inline void statistics(std::ostream& out);

      template <class OutputIterator>
      inline OutputIterator gather_missing_residues(const typename Molecular_system::Model& model, OutputIterator out)const;

      //! @}

    };//end class T_Molecular_covalent_structure_loader_from_PDB

    //Implementation

    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class PDBLineFormat>
    struct T_Molecular_covalent_structure_loader_from_PDB<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, PDBLineFormat>::
      Is_loaded_atom
    {
      bool m_load_water;

      bool m_load_hydrogen;

      bool m_load_heteroatom;

      std::string m_loaded_chains;

      inline Is_loaded_atom(bool load_water, bool load_hydrogen, bool load_heteroatom, const std::string& loaded_chains = "")
	: m_load_water(load_water),
	  m_load_hydrogen(load_hydrogen),
	  m_load_heteroatom(load_heteroatom),
	  m_loaded_chains(loaded_chains)
      {
      }

      template <class Atom>
      inline  bool operator()(const Atom& atom)const
      {
	if(!this->m_loaded_chains.empty())
	  if(this->m_loaded_chains.find_first_of(ESBTL::get_chain_identifier(atom)) == std::string::npos)
	    return false;
	
	if(ESBTL::is_hydrogen(atom))
	  return this->m_load_hydrogen;
	else if(ESBTL::is_water(atom))
	  return this->m_load_water;
	else if(atom.first.is_hetatm())
	  return this->m_load_heteroatom;

	return true;
      }
    };//end struct Is_loaded_atom

    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class PDBLineFormat>
    std::vector<std::string> T_Molecular_covalent_structure_loader_from_PDB<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, PDBLineFormat>::s_pdb_file_names;

    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class PDBLineFormat>
    unsigned T_Molecular_covalent_structure_loader_from_PDB<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, PDBLineFormat>::s_coarse_level = 0;
    
    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class PDBLineFormat>
    double T_Molecular_covalent_structure_loader_from_PDB<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, PDBLineFormat>::s_max_bond_distance = 3;
    
    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class PDBLineFormat>
    bool T_Molecular_covalent_structure_loader_from_PDB<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, PDBLineFormat>::s_is_loaded_water = false;
    
    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class PDBLineFormat>
    bool T_Molecular_covalent_structure_loader_from_PDB<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, PDBLineFormat>::s_is_loaded_hetatoms = false;
    
    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class PDBLineFormat>
    bool T_Molecular_covalent_structure_loader_from_PDB<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, PDBLineFormat>::s_allow_incomplete_chains = false;
    
    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class PDBLineFormat>
    bool T_Molecular_covalent_structure_loader_from_PDB<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, PDBLineFormat>::s_without_disulfide_bonds = false;
    
    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class PDBLineFormat>
    unsigned T_Molecular_covalent_structure_loader_from_PDB<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, PDBLineFormat>::s_occupancy_mode = 2;
    
    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class PDBLineFormat>
    std::vector<std::string> T_Molecular_covalent_structure_loader_from_PDB<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, PDBLineFormat>::s_loaded_chains;
    
    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class PDBLineFormat>
    boost::program_options::options_description
    T_Molecular_covalent_structure_loader_from_PDB<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, PDBLineFormat>::
    add_options(void)const
    {
      boost::program_options::options_description options("Covalent structures loader");
      options.add_options()
	("cs-pdb-files",
	 boost::program_options::value<std::vector<std::string> >(&Self::s_pdb_file_names),
	 "PDB files from which covalent structures are deduced.")
	("cs-load-water",
	 boost::program_options::value<bool>(&Self::s_is_loaded_water)->default_value(false)->implicit_value(true),
	 "loads water molecules")
	("cs-load-hetatoms",
	 boost::program_options::value<bool>(&Self::s_is_loaded_hetatoms)->default_value(false)->implicit_value(true),
	 "loads hetero atoms")
	("coarse-level",
	 boost::program_options::value<unsigned>(&Self::s_coarse_level)->default_value(0),
	 "coarse level (0 : none, 1 : heavy atoms, 2 : residues)")
	("max-bond-distance",
	 boost::program_options::value<double>(&Self::s_max_bond_distance)->default_value(3),
	 "Maximal bond distance between C of a residue and N of the next residue (3 Angstrom by default)")
	("no-ss-bonds",
	 boost::program_options::value<bool>(&Self::s_without_disulfide_bonds)->default_value(false)->implicit_value(true),
	 "does not perform disulfide bonds calculations")
	("occupancy-policy,p", 
	 boost::program_options::value<unsigned>(&Self::s_occupancy_mode)->default_value(2), 
	 "Selection policy for atoms with no alternate location and occupancy not equal to 1.\nAllowed values are:\n -p 1 (all) \n -p 2 (forbbiden, default)\n -p 3 (none)\n -p 4 (max)\n -p 5 (min)\n")
	("load-chains", 
	 boost::program_options::value<std::vector<std::string> >(&Self::s_loaded_chains), 
	 "Subset of chains to be loaded.")
	("allow-incomplete-chains", 
 boost::program_options::value<bool>(&Self::s_allow_incomplete_chains)->default_value(false)->implicit_value(true),
	 "Allows to load residues even if there are missing ones");

      return options;
    }

    //XRT: discuss this with Tom
    // template <class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class ESBTLMolecularSystem, class PDBLineFormat>
    // const std::string&
    // T_Molecular_covalent_structure_loader_from_PDB<MolecularCovalentStructure, MolecularCovalentStructureBuilder, ESBTLMolecularSystem, PDBLineFormat>::
    // get_input_file_name(void)const
    // {
    //   return this->s_pdb_file_names[0]; 
    // }

    //XRT: discuss this with Tom
    // template <class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class ESBTLMolecularSystem, class PDBLineFormat>
    // const std::string& 
    // T_Molecular_covalent_structure_loader_from_PDB<MolecularCovalentStructure, MolecularCovalentStructureBuilder, ESBTLMolecularSystem, PDBLineFormat>::
    // get_input_file_name(unsigned i)const
    // {
    //   assert(i < this->s_pdb_file_names.size());
    //   return this->s_pdb_file_names[i];
    // }

    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class PDBLineFormat>
    void
    T_Molecular_covalent_structure_loader_from_PDB<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, PDBLineFormat>::
    add_input_file_name(const std::string& file_name)
    {
      Self::s_pdb_file_names.push_back(file_name);
    }


    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class PDBLineFormat>
    void
    T_Molecular_covalent_structure_loader_from_PDB<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, PDBLineFormat>::
    set_coarse_level(unsigned coarse_level)
    {
      Self::s_coarse_level = coarse_level;
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class PDBLineFormat>
    void
    T_Molecular_covalent_structure_loader_from_PDB<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, PDBLineFormat>::
    set_max_bond_distance(double max_bond_distance)
    {
      Self::s_max_bond_distance = max_bond_distance;
    }
      

    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class PDBLineFormat>
    void
    T_Molecular_covalent_structure_loader_from_PDB<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, PDBLineFormat>::
    set_loaded_water(bool with_water)
    {
      Self::s_is_loaded_water = with_water;
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class PDBLineFormat>
    void
    T_Molecular_covalent_structure_loader_from_PDB<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, PDBLineFormat>::
    set_loaded_hetatoms(bool with_hetatoms)
    {
      Self::s_is_loaded_hetatoms = with_hetatoms;
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class PDBLineFormat>
    void
    T_Molecular_covalent_structure_loader_from_PDB<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, PDBLineFormat>::
    set_allow_incomplete_chains(bool with_incomplete_chains)
    {
      Self::s_allow_incomplete_chains = with_incomplete_chains;
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class PDBLineFormat>
    void
    T_Molecular_covalent_structure_loader_from_PDB<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, PDBLineFormat>::
    set_without_disulfide_bonds(bool without_ss)
    {
      Self::s_without_disulfide_bonds = without_ss;
    }
    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class PDBLineFormat>
    void
    T_Molecular_covalent_structure_loader_from_PDB<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, PDBLineFormat>::
    set_occupancy_factor(unsigned i)
    {
      Self::s_occupancy_mode = i;
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class PDBLineFormat>
    void
    T_Molecular_covalent_structure_loader_from_PDB<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, PDBLineFormat>::
    set_loaded_chains(const std::string& chains)
    {
      if(Self::s_loaded_chains.empty())
	Self::s_loaded_chains.push_back(chains);
      else
	Self::s_loaded_chains[0] = chains;
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class PDBLineFormat>
    void
    T_Molecular_covalent_structure_loader_from_PDB<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, PDBLineFormat>::
    set_loaded_chains(unsigned i, const std::string& chains)
    {
      while(Self::s_loaded_chains.size() < i)
	Self::s_loaded_chains.push_back("");

      if(Self::s_loaded_chains.size() == i)
	Self::s_loaded_chains.push_back(chains);
      else
	Self::s_loaded_chains[i] = chains;
    }


    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class PDBLineFormat>
    unsigned
    T_Molecular_covalent_structure_loader_from_PDB<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, PDBLineFormat>::
    get_number_of_loaded_covalent_structures(void)const
    {
      return this->m_structures.size();
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class PDBLineFormat>
    const MolecularCovalentStructure&
    T_Molecular_covalent_structure_loader_from_PDB<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, PDBLineFormat>::
    get_covalent_structure(unsigned i)const
    {
      assert(i < this->get_number_of_loaded_covalent_structures());
      return this->m_structures[i];
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class PDBLineFormat>
    MolecularCovalentStructure&
    T_Molecular_covalent_structure_loader_from_PDB<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, PDBLineFormat>::
    get_covalent_structure(unsigned i)
    {
      assert(i < this->get_number_of_loaded_covalent_structures());
      return this->m_structures[i];
    }

    // Input:
    // Molecular_system::Model: contains the ESBTL pieces of information (in particular the geometry)
    // MolecularCovalentStructure: covalent structure, whose mapping (data member) is built
    // mapping: key -> value
    // NB: keys of the mapping are integers from 0 to N-1
    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class PDBLineFormat>
    int
    T_Molecular_covalent_structure_loader_from_PDB<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, PDBLineFormat>::
    make_covalent_structure_conformation_mapping(const typename Molecular_system::Model& model, MolecularCovalentStructure& structure)
    {
      //First initializes all mapping to -1:
      for(unsigned i = 0; i < structure.get_number_of_particles(); i++)
	structure.set_particle_position(i, -1);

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
      // (TOD) Bug correction:  systematic incrementation i++ not correct for particles not present in the conformation
      // See comment on DS1 and DS3 in Molecular_covalent_structure.hpp
      // for(typename std::map<int, const typename Molecular_system::Atom*> ::const_iterator it = index_to_atom.begin(); it != index_to_atom.end(); it++, i++)
     for(typename std::map<int, const typename Molecular_system::Atom*> ::const_iterator it = index_to_atom.begin(); it != index_to_atom.end(); it++)//, i++)
	{
	  //Find the atom in the structure.	  
	  std::pair<bool, typename MolecularCovalentStructure::Particle_rep> p = this->m_info_finder(structure, it->second->residue().chain().chain_identifier(), it->second->residue().residue_sequence_number(), it->second->residue().insertion_code(), it->second->atom_name());
          //Set its index only if particle found, as checked with p.first
          if(p.first){
              structure.set_particle_position(p.second, i);
              i++;
            }
	}
      if(Self::s_without_disulfide_bonds)
	return i;
      
      //Finally add disulfide bonds
      Disulfide_bonds_finder finder;
      finder.add_residues(model.residues_begin(), model.residues_end());
      finder.find_disulfide_bonds();
      this->m_tot_number_of_ss_bonds.push_back(finder.get_disulfide_bonds().size());
      this->m_number_of_ss_bonds.push_back(0);
      
      for(unsigned i = 0; i < finder.get_disulfide_bonds().size(); i++)
	{
	  const  typename Disulfide_bonds_finder::Disulfide_bond& bond = finder.get_disulfide_bonds()[i];
	  std::pair<bool, typename MolecularCovalentStructure::Particle_rep> p1 = this->m_info_finder(structure, bond.cys_one.chain, bond.cys_one.resid, bond.cys_one.inscode, "SG");
	  std::pair<bool, typename MolecularCovalentStructure::Particle_rep> p2 = this->m_info_finder(structure, bond.cys_two.chain, bond.cys_two.resid, bond.cys_two.inscode, "SG");
	  
	  if(p1.first && p2.first)
	    {
	      structure.add_bond(p1.second, p2.second);
	      this->m_number_of_ss_bonds.back()++;
	    }
	}

      return i;
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class PDBLineFormat>
    void
    T_Molecular_covalent_structure_loader_from_PDB<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, PDBLineFormat>::
    add_water(typename Molecular_system::Model& model, MolecularCovalentStructure& structure, const MolecularCovalentStructureBuilder& builder, int index)
    {
      for(typename Molecular_system::Model::Residues_iterator it = model.residues_begin(); it != model.residues_end(); it++)
	{
	  if(it->residue_name().compare("HOH") == 0)
	    {
	      typename MolecularCovalentStructure::Particle_rep o = builder.add_water(*it, structure);
	      structure.set_particle_position(o, index);
	      index++;
	    }
	}
      
    }
    
    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class PDBLineFormat>
    std::string
    T_Molecular_covalent_structure_loader_from_PDB<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, PDBLineFormat>::
    get_output_prefix_from_pdb(const std::string& file_name)const
    {
      boost::filesystem::path path(file_name);
      std::ostringstream prefix_oss;
      prefix_oss << "_cs_pdb_files_"  << path.stem().string() << "_";
      return prefix_oss.str();
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class PDBLineFormat>
    std::string
    T_Molecular_covalent_structure_loader_from_PDB<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, PDBLineFormat>::
    get_output_prefix(void)const
    {
      std::ostringstream prefix_oss;
      for(unsigned i = 0; i < Self::s_pdb_file_names.size(); i++)
	prefix_oss << this->get_output_prefix_from_pdb(Self::s_pdb_file_names[i]);
      if(Self::s_occupancy_mode != 2)
	prefix_oss << "_p_" << Self::s_occupancy_mode << "_";

      return prefix_oss.str();
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class PDBLineFormat>
    std::string
    T_Molecular_covalent_structure_loader_from_PDB<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, PDBLineFormat>::
    get_name(void)const
    {
      return "SBL::IO::T_Molecular_covalent_structure_loader_from_PDB";
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class PDBLineFormat>
    bool
    T_Molecular_covalent_structure_loader_from_PDB<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, PDBLineFormat>::
    check_options(const std::string& file_name, std::string& message)const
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

      if(Self::s_occupancy_mode > 5)
	{
	  oss << " You have to specify a valid occupancy mode.";
	  message = oss.str();
	  return false;
	}

      return true;
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class PDBLineFormat>
    bool
    T_Molecular_covalent_structure_loader_from_PDB<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, PDBLineFormat>::
    check_options(std::string& message)const
    {
      for(unsigned i = 0; i < Self::s_pdb_file_names.size(); i++)
	if(!this->check_options(Self::s_pdb_file_names[i], message))
	  return false;
      
      std::ostringstream oss;
      oss << "Error: ";
  
      return true;
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class PDBLineFormat>
    bool
    T_Molecular_covalent_structure_loader_from_PDB<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, PDBLineFormat>::
    load_covalent_structure_from_pdb(const std::string& pdb_file_name)
    {
      this->m_systems.push_back(std::vector<Molecular_system>());
      PDB_line_selector_one_system selector(Is_loaded_atom(Self::s_is_loaded_water, true, false, (Self::s_loaded_chains.size() >= this->m_systems.size()) ? Self::s_loaded_chains[this->m_systems.size() - 1] : ""));
      All_atom_system_builder system_builder(this->m_systems.back(), selector.max_nb_systems());
      ESBTL::Line_reader_with_info<PDBLineFormat, PDB_line_selector_one_system, All_atom_system_builder> reader(selector,system_builder);
      bool reading_ok = false;
      switch((Occ_pol)Self::s_occupancy_mode)
	{
	case OP_FORBIDDEN: 
	  reading_ok = reader.template read<ESBTL::ASCII>(pdb_file_name,
							  No_occupancy_policy(),
							  ' ');
	  break;
	case OP_ALL:
	  reading_ok = reader.template read<ESBTL::ASCII>(pdb_file_name,
							  Accept_all_occupancy_policy(),
							  ' ');
	  break;      
	case OP_NONE:
	  reading_ok = reader.template read<ESBTL::ASCII>(pdb_file_name,
							  Accept_none_occupancy_policy(),
							  ' ');
	  break;
	case OP_MAX:
	  reading_ok = reader.template read<ESBTL::ASCII>(pdb_file_name,
							  Max_occupancy_policy(),
							  ' ');
	  break;
	case OP_MIN:
	  reading_ok = reader.template read<ESBTL::ASCII>(pdb_file_name,
							  Min_occupancy_policy(),
							  ' ');
	  break;
	case OP_LIST:
	  reading_ok = false;
	  break;
	}
      if(reading_ok)
	{
	  std::vector<std::pair<char, int> > missing_residues;
	  this->gather_missing_residues(this->m_systems.back()[0].get_model(1), std::back_inserter(missing_residues));
	  if(!missing_residues.empty())
	    {
	      std::cerr << "There are " << missing_residues.size() << " missing residues (chain id, res id):";
	      for(std::size_t i = 0; i < missing_residues.size(); i++)
		std::cerr << " (" << missing_residues[i].first << ", " << missing_residues[i].second << ")";
	      std::cerr << std::endl;
	    }
	  if(!Self::s_allow_incomplete_chains && !missing_residues.empty())
	    {
	      return false;
	    }
	  this->m_number_of_loaded_atoms.push_back(this->m_systems.back()[0].get_model(1).number_of_atoms());
	  this->m_structures.push_back(MolecularCovalentStructure());
	  MolecularCovalentStructureBuilder builder(Self::s_coarse_level, Self::s_max_bond_distance);
	  builder(this->m_systems.back()[0].get_model(1), this->m_structures.back());

	  int index = this->make_covalent_structure_conformation_mapping(this->m_systems.back()[0].get_model(1), this->m_structures.back());

	  this->add_water(this->m_systems.back()[0].get_model(1), this->m_structures.back(), builder, index);
	}
      return reading_ok;
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class PDBLineFormat>
    bool
    T_Molecular_covalent_structure_loader_from_PDB<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, PDBLineFormat>::
    load(unsigned verbose, std::ostream& out)
    {
      std::string message;
      if(!this->check_options(message))
	{
	  std::cerr << message << std::endl;
	  return false;
	}
      for(unsigned i = 0; i < Self::s_pdb_file_names.size(); i++)
	if(!this->load_covalent_structure_from_pdb(Self::s_pdb_file_names[i]))
	  {
	    std::cerr << "Problem while parsing file " << Self::s_pdb_file_names[i] << std::endl;
	    return false;
	  }
      if(verbose)
	{
	  out << "Covalent Structure File Loader statistics: " << std::endl;
	  this->statistics(out);
	}
      
      return true;
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class PDBLineFormat>
    void
    T_Molecular_covalent_structure_loader_from_PDB<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, PDBLineFormat>::
    statistics(std::ostream& out)
    {
      out << "Number of loaded covalent structures: " << this->get_number_of_loaded_covalent_structures() << std::endl;
      out << "Details for each covalent structure :" << std::endl;

      for(unsigned i = 0; i < this->get_number_of_loaded_covalent_structures(); i++)
	{
	  out << "-- structure " << (i+1) << ":" << std::endl;
      	  out << "-- -- Number of loaded chains: " << this->m_systems[i][0].get_model(1).number_of_chains() << std::endl;
      	  out << "-- -- Number of loaded atoms: " << this->m_number_of_loaded_atoms[i] << std::endl;
      	  out << "-- -- Number of particles: " << this->get_covalent_structure(i).get_number_of_particles() << std::endl;
      	  out << "-- -- Number of embedded particles: " << this->get_covalent_structure(i).get_number_of_embedded_particles() << std::endl;
      	  out << "-- -- Number of bonds: " << this->get_covalent_structure(i).get_number_of_bonds() << std::endl;
      	  out << "-- -- Number of embedded bonds: " << this->get_covalent_structure(i).get_number_of_embedded_bonds() << std::endl;
	  if(!Self::s_without_disulfide_bonds)
	    {
	      out << "-- -- Number of built disulfide bonds: " << this-> m_number_of_ss_bonds[i] << " / " << this->m_tot_number_of_ss_bonds[i] << std::endl;

	    }
	}

    }


  template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class PDBLineFormat>
  template <class OutputIterator>
  OutputIterator
  T_Molecular_covalent_structure_loader_from_PDB<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, PDBLineFormat>::
  gather_missing_residues(const typename Molecular_system::Model& model, OutputIterator out)const
  {
    for(typename Molecular_system::Model::Chains_const_iterator it = model.chains_begin(); it != model.chains_end(); it++)
      {
	int last_resid = -1;
	for(typename Molecular_system::Model::Chain::Residues_const_iterator jt = it->residues_begin(); jt != it->residues_end(); jt++)
	  {
	    if(jt->residue_name().compare("HOH") == 0)
	      continue;
	    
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
  
  }//end namespace IO

}//end namespace SBL

#endif
