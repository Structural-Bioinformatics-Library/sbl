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

#ifndef _SBL_IO_PROTEIN_REPRESENTATION_LOADER_HPP_
#define _SBL_IO_PROTEIN_REPRESENTATION_LOADER_HPP_

/** \file Protein_representation_loader.hpp
   \brief Loader for covalent structures and molecular geometry from PDB files and D-Point files.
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

#ifndef _STL_SSTREAM_
#define _STL_SSTREAM_
#include <sstream>
#endif

#ifndef _STL_IOSTREAM_
#define _STL_IOSTREAM_
#include <iostream>
#endif

#ifndef _STL_REGEX_
#define _STL_REGEX_
#include <regex>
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

#ifndef _SBL_MODELS_CONFORMATIONS_FILE_LOADER_HPP_
#include <SBL/Models/Conformations_file_loader.hpp>
#endif

#ifndef _SBL_MODELS_CONFORMATION_TRAITS_VECTOR_HPP_
#include <SBL/Models/Conformation_traits_vector.hpp>
#endif

namespace SBL
{

  namespace IO
  {

    //List of classes
    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class ConformationType, class PDBLineFormat>
    class T_Protein_representation_loader;

    /**
       \sbl_add_package_main_class{Molecular_covalent_structure, T_Protein_representation_loader,
       Loader for covalent structures from PDB files using ESBTL,

       Loader for covalent structures from PDB files using ESBTL; For now\, it loads everything except heteroatoms and water molecules.

       \tparam ParticleTraits Traits class providing the particle type

       \tparam MolecularCovalentStructure Graph representation of a covalent structure.

       \tparam MolecularCovalentStructureBuilder Builder of the covalent structure.

       \tparam ConformationType Representation of a conformation as a point in dimension D\, where D is three times the number of particles in the conformation.

       \tparam PDBLineFormat Format of a line in a PDB file\, determining wether a field of a line is mandatory or not (default is  ESBTL::Line_format<>)
       }
    */
    template <class ParticleTraits,
	      class MolecularCovalentStructure = SBL::CSB::T_Molecular_covalent_structure<SBL::CSB::T_Particle_info_for_proteins<ParticleTraits> >,
	      class MolecularCovalentStructureBuilder = SBL::CSB::T_Molecular_covalent_structure_builder_for_proteins<MolecularCovalentStructure>,
	      class ConformationType = std::vector<ESBTL::CGAL::EPIC_kernel_with_atom::FT>,
	      class PDBLineFormat = ESBTL::PDB::Line_format<> >
    class T_Protein_representation_loader : public SBL::IO::Loader_base
    {

      //Types

    public:
  
      typedef T_Protein_representation_loader
      <ParticleTraits,
       MolecularCovalentStructure,
       MolecularCovalentStructureBuilder,
       ConformationType,
       PDBLineFormat>                                                     Self;

      typedef SBL::IO::Loader_base                                        Base;

      typedef typename ESBTL::CGAL::EPIC_kernel_with_atom::FT             FT;
      
    private:

      typedef SBL::Models::T_Conformation_traits<ConformationType>       Conformation_traits;
      
      typedef typename ParticleTraits::Molecular_system                  Molecular_system;

      typedef typename Molecular_system::Model                           Molecular_geometric_model;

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

    private:

      //! File name for pdb, one per covalent structure.
      static std::vector<std::string>                    s_pdb_file_names;
      
      //! File names for pdb, one list per conformations ensemble.
      static std::vector<std::string>                    s_pdb_list_file_names;

      //! File names for points, one per conformations ensemble.
      static std::vector<std::string>                    s_points_file_names;

      static bool                                        s_is_loaded_water;

      static bool                                        s_is_loaded_hetatoms;

      static bool                                        s_allow_incomplete_chains;
      
      static unsigned                                    s_coarse_level;
      
      static bool                                        s_without_disulfide_bonds;

      //! Occupancy policy mode.
      static unsigned                                    s_occupancy_mode;

      //! Specification of an alternate selection.
      static char                                        s_alternate_selected;
  
      //! Temperature threshold for loading the atoms.
      static double                                      s_water_B_factor_limit;

      //! When several models are in a PDB file, select one of them.
      static unsigned                                    s_model_number;

      //! List of chains to be loaded (if empty, all of them are loaded).
      static std::vector<std::string>                    s_loaded_chains;

      std::vector<std::vector<Molecular_system> >        m_systems;
      
      //! Collection of loaded structures.
      std::vector<MolecularCovalentStructure>            m_structures;
      
      std::vector<std::vector<ConformationType> >        m_conformations_ensembles;

      std::vector<std::pair<std::string, std::string> >  m_type_to_conformations_file;
      
      std::vector<unsigned>                              m_number_of_loaded_atoms;
      
      std::vector<unsigned>                              m_number_of_ss_bonds;
      
      std::vector<unsigned>                              m_tot_number_of_ss_bonds;

      Particle_info_finder                               m_info_finder;
      
      //! @}
      //! \name Parameters
      //! @{
    
    public:

      inline boost::program_options::options_description add_options(void)const;

      //! Return the name of the input file when only one is given.
      inline const std::string& get_input_file_name(void)const;

      //! Return the name of the ith input file.
      inline const std::string& get_input_file_name(unsigned i)const;

      //! \brief Add manually the name of an input PDB file for loading a covalent structure.
      static inline void add_input_pdb_file(const std::string& file_name);

      //! \brief Add manually the name of an input PDB list file for loading conformations corresponding to the nth covalent structure (starting at 1).
      static inline void add_input_pdb_list_file(unsigned pos, const std::string& file_name);

      //! \brief Add manually the name of an input D-Point file for loading conformations corresponding to the nth covalent structure (starting at 1).
      static inline void add_input_points_file(unsigned pos, const std::string& file_name);

      //! Number of the model used in the PDB files.
      static inline unsigned get_model_number(void);

      //! Set the coarse level.
      static inline void set_coarse_level(unsigned coarse_level);
      
      //! Set the loaded water tag.
      static inline void set_loaded_water(bool with_water);
      
      //! Set the loaded hetatoms tag.
      static inline void set_loaded_hetatoms(bool with_hetatoms);

      //! Set the load incomplete residues tag.
      static inline void set_allow_incomplete_chains(bool with_incomplete_chains);
      
      //! Set the without disulfide bonds tag.
      static inline void set_without_disulfide_bonds(bool without_ss);

      //! Set the occupancy factor for all input PDB
      static inline void set_occupancy_factor(unsigned i);

      //! Set the loaded chains (if only one or none were given)
      static inline void set_loaded_chains(const std::string& chains);

      //! Set the loaded chains (if as many as loaded PDB files)
      static inline void set_loaded_chains(unsigned i, const std::string& chains);

      //! @}
      //! \name Access
      //! @{
    
    public:

      //! Get the i-th system (const)
      inline const std::vector<Molecular_system>& get_system_ensemble(unsigned i)const;

      //! Get the i-th system
      inline std::vector<Molecular_system>& get_system_ensemble(unsigned i);

      //! Number of loaded covalent structures.
      inline unsigned get_number_of_loaded_covalent_structures(void)const;

      //! ith covalent structure (const).
      inline const MolecularCovalentStructure& get_covalent_structure(unsigned i)const;

      //! ith covalent structure.
      inline MolecularCovalentStructure& get_covalent_structure(unsigned i);

      //! ith conformations ensemble (const).
      inline const std::vector<ConformationType>& get_conformations_ensemble(unsigned i)const;

      //! ith conformations ensemble.
      inline std::vector<ConformationType>& get_conformations_ensemble(unsigned i);

      //! Number of loaded PDB files.
      inline unsigned get_number_of_loaded_geometric_models(void)const;

      //! n-th ESBTL molecular model from the ith ESBTL system
      //! corresponding to the ith loaded PDB file (const).
      //! \pre there are at least (i+1) loaded PDB files.
      //! \pre there are at least n models in the i-th loaded PDB file.
      inline const Molecular_geometric_model& get_geometric_model(unsigned i, unsigned n) const;
      
      //! n-th ESBTL molecular model from the ith ESBTL system
      //! corresponding to the ith loaded PDB file (const).
      //! \pre there are at least (i+1) loaded PDB files.
      //! \pre there are at least n models in the i-th loaded PDB file.
      inline Molecular_geometric_model& get_geometric_model(unsigned i, unsigned n);
      
      //! ith ESBTL system corresponding to the ith loaded PDB file (const).
      //! \pre there are at least (i+1) loaded PDB files.
      inline const Molecular_geometric_model& get_geometric_model(unsigned i)const;

      //! ith ESBTL system corresponding to the ith loaded PDB file.
      //! \pre there are at least (i+1) loaded PDB files.
      inline Molecular_geometric_model& get_geometric_model(unsigned i);

      //! ESBTL system containing the atoms of the loaded PDB file (const).
      //! \pre Only one PDB file name was given.
      inline const Molecular_geometric_model& get_geometric_model(void)const;

      //! ESBTL system containing the atoms of the loaded PDB file.
      //! \pre Only one PDB file name was given.
      inline Molecular_geometric_model& get_geometric_model(void);

      //! @}
      //! \name Requirements
      //! @{
    
    public:

      inline bool load(unsigned verbose = false, std::ostream& out = std::cout);

      inline std::string get_output_prefix(void)const;

      inline std::string get_name(void)const;

      inline bool check_options(std::string& message)const;

      //! @}
      //! \name Internal
      //! @{
    
    private:

      inline int make_covalent_structure_conformation_mapping(const typename Molecular_system::Model& model, MolecularCovalentStructure& structure);

      inline void add_water(const typename Molecular_system::Model& model, MolecularCovalentStructure& structure, const MolecularCovalentStructureBuilder& builder, int index);
      
      inline std::string get_output_prefix_from_pdb(const std::string& file_name)const;

      inline bool check_options(const std::string& file_name, std::string& message)const;

      inline bool check_structure_options(const std::string& file_name, std::string& message)const;

      inline bool check_conformations_options(const std::string& file_name, std::string& message)const;

      inline bool load_covalent_structure_from_pdb(const std::string& pdb_file_name);
      
      inline bool load_protein_representation(std::size_t pos);
      
      inline std::pair<bool, std::vector<Molecular_system> > load_pdb_file(const std::string& pdb_file_name);

      //! Order all input conformations file and classify them. Returns false iff there are more input conformations file than covalent structures or two conformations file are associated to the same covalent structure.
      inline bool prepare_conformations_file(void);
      
      inline void statistics(std::ostream& out);

      template <class OutputIterator>
      inline OutputIterator gather_missing_residues(const typename Molecular_system::Model& model, OutputIterator out)const;

      //! @}

    };//end class T_Protein_representation_loader

    //Implementation

    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class ConformationType, class PDBLineFormat>
    struct T_Protein_representation_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, ConformationType, PDBLineFormat>::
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

    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class ConformationType, class PDBLineFormat>
    std::vector<std::string> T_Protein_representation_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, ConformationType, PDBLineFormat>::s_pdb_file_names;

    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class ConformationType, class PDBLineFormat>
    std::vector<std::string> T_Protein_representation_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, ConformationType, PDBLineFormat>::s_pdb_list_file_names;

    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class ConformationType, class PDBLineFormat>
    std::vector<std::string> T_Protein_representation_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, ConformationType, PDBLineFormat>::s_points_file_names;

    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class ConformationType, class PDBLineFormat>
    unsigned T_Protein_representation_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, ConformationType, PDBLineFormat>::s_coarse_level = 0;
    
    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class ConformationType, class PDBLineFormat>
    bool T_Protein_representation_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, ConformationType, PDBLineFormat>::s_is_loaded_water = false;
    
    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class ConformationType, class PDBLineFormat>
    bool T_Protein_representation_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, ConformationType, PDBLineFormat>::s_is_loaded_hetatoms = false;
    
    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class ConformationType, class PDBLineFormat>
    bool T_Protein_representation_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, ConformationType, PDBLineFormat>::s_allow_incomplete_chains = false;
    
    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class ConformationType, class PDBLineFormat>
    bool T_Protein_representation_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, ConformationType, PDBLineFormat>::s_without_disulfide_bonds = false;
    
    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class ConformationType, class PDBLineFormat>
    unsigned T_Protein_representation_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, ConformationType, PDBLineFormat>::s_occupancy_mode = 2;
       
    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class ConformationType, class PDBLineFormat>
    char T_Protein_representation_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, ConformationType, PDBLineFormat>::s_alternate_selected = ' ';
    
    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class ConformationType, class PDBLineFormat>
    double T_Protein_representation_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, ConformationType, PDBLineFormat>::s_water_B_factor_limit = 80;
    
    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class ConformationType, class PDBLineFormat>
    unsigned T_Protein_representation_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, ConformationType, PDBLineFormat>::s_model_number = 1;

    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class ConformationType, class PDBLineFormat>
    std::vector<std::string> T_Protein_representation_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, ConformationType, PDBLineFormat>::s_loaded_chains;
    
    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class ConformationType, class PDBLineFormat>
    boost::program_options::options_description
    T_Protein_representation_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, ConformationType, PDBLineFormat>::
    add_options(void)const
    {
      boost::program_options::options_description options("Protein representation loader");
      options.add_options()
	("pdb-file",
	 boost::program_options::value<std::vector<std::string> >(&Self::s_pdb_file_names),
	 "PDB file from which a covalent structure is deduced.")
	("pdb-list-file",
	 boost::program_options::value<std::vector<std::string> >(&Self::s_pdb_list_file_names),
	 "List of PDB files from which conformations are loaded preceded by the number of the corresponding covalent struture starting at 1 (e.g : 1-/path/to/list/of/pdb.txt).")
	("point-d-file",
	 boost::program_options::value<std::vector<std::string> >(&Self::s_points_file_names),
	 "Point-d file from which conformations are loaded preceded by the number of the corresponding covalent struture starting at 1 (e.g : 1-/path/to/list/of/points.txt).")
	("water",
	 boost::program_options::value<bool>(&Self::s_is_loaded_water)->default_value(false)->implicit_value(true),
	 "loads water molecules")
	("hetatoms",
	 boost::program_options::value<bool>(&Self::s_is_loaded_hetatoms)->default_value(false)->implicit_value(true),
	 "loads hetero atoms")
	("coarse-level",
	 boost::program_options::value<unsigned>(&Self::s_coarse_level)->default_value(0),
	 "coarse level (0 : none, 1 : heavy atoms, 2 : residues)")
	("no-ss-bonds",
	 boost::program_options::value<bool>(&Self::s_without_disulfide_bonds)->default_value(false)->implicit_value(true),
	 "does not perform disulfide bonds calculations")
	("occupancy-policy", 
	 boost::program_options::value<unsigned>(&Self::s_occupancy_mode)->default_value(2), 
	 "Selection policy for atoms with no alternate location and occupancy not equal to 1.\nAllowed values are:\n -p 1 (all) \n -p 2 (forbbiden, default)\n -p 3 (none)\n -p 4 (max)\n -p 5 (min)\n")
	("alternate",
	 boost::program_options::value<char>(&Self::s_alternate_selected)->default_value(' '),
	 "Alternate coordinates: alternative to be used (char).")
	// ("B-factor-limit",
	//  boost::program_options::value<double>(&Self::s_water_B_factor_limit)->default_value(80),
	//  "Threshold for temperature factors (default max value is 80).")

	("model-number", 
	 boost::program_options::value<unsigned>(&Self::s_model_number)->default_value(1), 
	 "ID of the model to be loaded from the PDB file (default is 1).")
	("chains", 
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
    // T_Protein_representation_loader<MolecularCovalentStructure, MolecularCovalentStructureBuilder, ESBTLMolecularSystem, PDBLineFormat>::
    // get_input_file_name(void)const
    // {
    //   return this->s_pdb_file_names[0]; 
    // }

    //XRT: discuss this with Tom
    // template <class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class ESBTLMolecularSystem, class PDBLineFormat>
    // const std::string& 
    // T_Protein_representation_loader<MolecularCovalentStructure, MolecularCovalentStructureBuilder, ESBTLMolecularSystem, PDBLineFormat>::
    // get_input_file_name(unsigned i)const
    // {
    //   assert(i < this->s_pdb_file_names.size());
    //   return this->s_pdb_file_names[i];
    // }

    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class ConformationType, class PDBLineFormat>
    void
    T_Protein_representation_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, ConformationType, PDBLineFormat>::
    add_input_pdb_file(const std::string& file_name)
    {
      Self::s_pdb_file_names.push_back(file_name);
    }
    
    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class ConformationType, class PDBLineFormat>
    void
    T_Protein_representation_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, ConformationType, PDBLineFormat>::
    add_input_pdb_list_file(unsigned pos, const std::string& file_name)
    {
      std::ostringstream oss;
      oss << pos << "-" << file_name;
      Self::s_pdb_list_file_names.push_back(oss.str());
    }

    
    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class ConformationType, class PDBLineFormat>
    void
    T_Protein_representation_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, ConformationType, PDBLineFormat>::
    add_input_points_file(unsigned pos, const std::string& file_name)
    {
      std::ostringstream oss;
      oss << pos << "-" << file_name;
      Self::s_points_file_names.push_back(oss.str());
    }


    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class ConformationType, class PDBLineFormat>
    void
    T_Protein_representation_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, ConformationType, PDBLineFormat>::
    set_coarse_level(unsigned coarse_level)
    {
      Self::s_coarse_level = coarse_level;
    }
      

    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class ConformationType, class PDBLineFormat>
    void
    T_Protein_representation_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, ConformationType, PDBLineFormat>::
    set_loaded_water(bool with_water)
    {
      Self::s_is_loaded_water = with_water;
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class ConformationType, class PDBLineFormat>
    void
    T_Protein_representation_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, ConformationType, PDBLineFormat>::
    set_loaded_hetatoms(bool with_hetatoms)
    {
      Self::s_is_loaded_hetatoms = with_hetatoms;
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class ConformationType, class PDBLineFormat>
    void
    T_Protein_representation_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, ConformationType, PDBLineFormat>::
    set_allow_incomplete_chains(bool with_incomplete_chains)
    {
      Self::s_allow_incomplete_chains = with_incomplete_chains;
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class ConformationType, class PDBLineFormat>
    void
    T_Protein_representation_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, ConformationType, PDBLineFormat>::
    set_without_disulfide_bonds(bool without_ss)
    {
      Self::s_without_disulfide_bonds = without_ss;
    }
    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class ConformationType, class PDBLineFormat>
    void
    T_Protein_representation_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, ConformationType, PDBLineFormat>::
    set_occupancy_factor(unsigned i)
    {
      Self::s_occupancy_mode = i;
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class ConformationType, class PDBLineFormat>
    void
    T_Protein_representation_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, ConformationType, PDBLineFormat>::
    set_loaded_chains(const std::string& chains)
    {
      if(Self::s_loaded_chains.empty())
	Self::s_loaded_chains.push_back(chains);
      else
	Self::s_loaded_chains[0] = chains;
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class ConformationType, class PDBLineFormat>
    void
    T_Protein_representation_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, ConformationType, PDBLineFormat>::
    set_loaded_chains(unsigned i, const std::string& chains)
    {
      while(Self::s_loaded_chains.size() < i)
	Self::s_loaded_chains.push_back("");

      if(Self::s_loaded_chains.size() == i)
	Self::s_loaded_chains.push_back(chains);
      else
	Self::s_loaded_chains[i] = chains;
    }


    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class ConformationType, class PDBLineFormat>
    const std::vector<typename ParticleTraits::Molecular_system>&
    T_Protein_representation_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, ConformationType, PDBLineFormat>::
    get_system_ensemble(unsigned i)const
    {
      return this->m_systems[i];
    }
 

    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class ConformationType, class PDBLineFormat>
    std::vector<typename ParticleTraits::Molecular_system>&
    T_Protein_representation_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, ConformationType, PDBLineFormat>::
    get_system_ensemble(unsigned i)
    {
      return this->m_systems[i];
    }
 
    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class ConformationType, class PDBLineFormat>
    unsigned
    T_Protein_representation_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, ConformationType, PDBLineFormat>::
    get_number_of_loaded_covalent_structures(void)const
    {
      return this->m_structures.size();
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class ConformationType, class PDBLineFormat>
    const MolecularCovalentStructure&
    T_Protein_representation_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, ConformationType, PDBLineFormat>::
    get_covalent_structure(unsigned i)const
    {
      assert(i < this->get_number_of_loaded_covalent_structures());
      return this->m_structures[i];
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class ConformationType, class PDBLineFormat>
    MolecularCovalentStructure&
    T_Protein_representation_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, ConformationType, PDBLineFormat>::
    get_covalent_structure(unsigned i)
    {
      assert(i < this->get_number_of_loaded_covalent_structures());
      return this->m_structures[i];
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class ConformationType, class PDBLineFormat>
    const std::vector<ConformationType>&
    T_Protein_representation_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, ConformationType, PDBLineFormat>::
    get_conformations_ensemble(unsigned i)const
    {
      assert(i < this->get_number_of_loaded_covalent_structures());
      return this->m_conformations_ensembles[i];
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class ConformationType, class PDBLineFormat>
    std::vector<ConformationType>&
    T_Protein_representation_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, ConformationType, PDBLineFormat>::
    get_conformations_ensemble(unsigned i)
    {
      assert(i < this->get_number_of_loaded_covalent_structures());
      return this->m_conformations_ensembles[i];
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class ConformationType, class PDBLineFormat>
    int
    T_Protein_representation_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, ConformationType, PDBLineFormat>::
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
      for(typename std::map<int, const typename Molecular_system::Atom*> ::const_iterator it = index_to_atom.begin(); it != index_to_atom.end(); it++, i++)
        {
          //Find the atom in the structure.	  
          std::pair<bool, typename MolecularCovalentStructure::Particle_rep> p = this->m_info_finder(structure, it->second->residue().chain().chain_identifier(), it->second->residue().residue_sequence_number(), it->second->atom_name());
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
      finder.find_disulfide_bonds();
      this->m_tot_number_of_ss_bonds.push_back(finder.get_disulfide_bonds().size());
      this->m_number_of_ss_bonds.push_back(0);
      
      for(unsigned i = 0; i < finder.get_disulfide_bonds().size(); i++)
	{
	  const  typename Disulfide_bonds_finder::Disulfide_bond& bond = finder.get_disulfide_bonds()[i];
	  std::pair<bool, typename MolecularCovalentStructure::Particle_rep> p1 = this->m_info_finder(structure, bond.cys_one.chain, bond.cys_one.resid, "SG");
	  std::pair<bool, typename MolecularCovalentStructure::Particle_rep> p2 = this->m_info_finder(structure, bond.cys_one.chain, bond.cys_one.resid, "SG");
	  
	  if(p1.first && p2.first)
	    {
	      structure.add_bond(p1.second, p2.second);
	      this->m_number_of_ss_bonds.back()++;
	    }
	}

      return i;
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class ConformationType, class PDBLineFormat>
    void
    T_Protein_representation_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, ConformationType, PDBLineFormat>::
    add_water(const typename Molecular_system::Model& model, MolecularCovalentStructure& structure, const MolecularCovalentStructureBuilder& builder, int index)
    {
      for(typename Molecular_system::Model::Residues_const_iterator it = model.residues_begin(); it != model.residues_end(); it++)
	{
	  if(it->residue_name().compare("HOH") == 0)
	    {
	      typename MolecularCovalentStructure::Particle_rep o = builder.add_water(*it, structure);
	      structure.set_particle_position(o, index);
	      index++;
	    }
	}
      
    }
    
    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class ConformationType, class PDBLineFormat>
    std::string
    T_Protein_representation_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, ConformationType, PDBLineFormat>::
    get_output_prefix_from_pdb(const std::string& file_name)const
    {
      boost::filesystem::path path(file_name);
      std::ostringstream prefix_oss;
      prefix_oss << "_cs_pdb_files_"  << path.stem().string() << "_";
      return prefix_oss.str();
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class ConformationType, class PDBLineFormat>
    std::string
    T_Protein_representation_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, ConformationType, PDBLineFormat>::
    get_output_prefix(void)const
    {
      std::ostringstream prefix_oss;
      for(unsigned i = 0; i < Self::s_pdb_file_names.size(); i++)
	prefix_oss << this->get_output_prefix_from_pdb(Self::s_pdb_file_names[i]);
      if(Self::s_occupancy_mode != 2)
	prefix_oss << "_p_" << Self::s_occupancy_mode << "_";
      if(Self::s_is_loaded_water)
	prefix_oss << "_w_";
      if(Self::s_is_loaded_hetatoms)
	prefix_oss << "_hetatms_";
      if(Self::s_water_B_factor_limit != 80)
	prefix_oss << "_B_" << Self::s_water_B_factor_limit << "_";

      return prefix_oss.str();
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class ConformationType, class PDBLineFormat>
    std::string
    T_Protein_representation_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, ConformationType, PDBLineFormat>::
    get_name(void)const
    {
      return "SBL::IO::T_Protein_representation_loader";
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class ConformationType, class PDBLineFormat>
    bool
    T_Protein_representation_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, ConformationType, PDBLineFormat>::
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

    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class ConformationType, class PDBLineFormat>
    bool
    T_Protein_representation_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, ConformationType, PDBLineFormat>::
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

      if(Self::s_occupancy_mode > 5)
	{
	  oss << " You have to specify a valid occupancy mode.";
	  message = oss.str();
	  return false;
	}

      return true;
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class ConformationType, class PDBLineFormat>
    bool
    T_Protein_representation_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, ConformationType, PDBLineFormat>::
    check_options(std::string& message)const
    {
      for(unsigned i = 0; i < Self::s_pdb_file_names.size(); i++)
	if(!this->check_structure_options(Self::s_pdb_file_names[i], message))
	  return false;
      for(unsigned i = 0; i < Self::s_pdb_list_file_names.size(); i++)
	if(!this->check_conformations_options(Self::s_pdb_list_file_names[i], message))
	  return false;
      for(unsigned i = 0; i < Self::s_points_file_names.size(); i++)
	if(!this->check_conformations_options(Self::s_points_file_names[i], message))
	  return false;
      
      std::ostringstream oss;
      oss << "Error: ";

      if(Self::s_water_B_factor_limit <= 0)
	{
	  oss << " You have to specify a positive temperature factor.";
	  message = oss.str();
	  return false;
	}

      if(Self::s_occupancy_mode > 5)
	{
	  oss << " You have to specify a valid occupancy mode.";
	  message = oss.str();
	  return false;
	}
  
      return true;
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class ConformationType, class PDBLineFormat>
    bool
    T_Protein_representation_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, ConformationType, PDBLineFormat>::
    prepare_conformations_file(void)
    {
      this->m_type_to_conformations_file.clear();
      std::map<unsigned, std::pair<std::string, std::string> > ordered_files;
      std::smatch m;
      std::regex e ("\\b(\\d+)-(.*)");
      for(std::size_t i = 0; i < Self::s_pdb_list_file_names.size(); i++)
	if(std::regex_match(Self::s_pdb_list_file_names[i], m, e))
	  {
	    unsigned pos = atoi(m[1].str().c_str());
	    if(ordered_files.find(pos) != ordered_files.end() || pos > Self::s_pdb_file_names.size())
	      return false;
	    ordered_files.insert(std::make_pair(pos, std::make_pair("pdblist", m[2].str())));
	  }
      
      for(std::size_t i = 0; i < Self::s_points_file_names.size(); i++)
	if(std::regex_match(Self::s_points_file_names[i], m, e))
	  {
	    unsigned pos = atoi(m[1].str().c_str());
	    if(ordered_files.find(pos) != ordered_files.end() || pos > Self::s_pdb_file_names.size())
	      return false;
	    ordered_files.insert(std::make_pair(pos, std::make_pair("points", m[2].str())));
	  }

      for(std::size_t i = 0; i < Self::s_pdb_file_names.size(); i++)
	{
	  if(ordered_files.find(i+1) != ordered_files.end())
	    this->m_type_to_conformations_file.push_back(ordered_files.find(i+1)->second);
	  else
	    this->m_type_to_conformations_file.push_back(std::make_pair("pdb", Self::s_pdb_file_names[i]));
	}

      return true;
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class ConformationType, class PDBLineFormat>
    std::pair<bool,
	      std::vector<typename T_Protein_representation_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, ConformationType, PDBLineFormat>::Molecular_system> >
    T_Protein_representation_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, ConformationType, PDBLineFormat>::
    load_pdb_file(const std::string& pdb_file_name)
    {
      std::pair<bool, std::vector<Molecular_system> > systems(false, std::vector<Molecular_system>());
      PDB_line_selector_one_system selector(Is_loaded_atom(Self::s_is_loaded_water, true, false, ""));
      All_atom_system_builder system_builder(systems.second, selector.max_nb_systems());
      ESBTL::Line_reader_with_info<PDBLineFormat, PDB_line_selector_one_system, All_atom_system_builder> reader(selector,system_builder);
      switch((Occ_pol)Self::s_occupancy_mode)
	{
	case OP_FORBIDDEN: 
	  systems.first = reader.template read<ESBTL::ASCII>(pdb_file_name,
							  No_occupancy_policy(),
							   Self::s_alternate_selected);
	  break;
	case OP_ALL:
	  systems.first = reader.template read<ESBTL::ASCII>(pdb_file_name,
							  Accept_all_occupancy_policy(),
							   Self::s_alternate_selected);
	  break;      
	case OP_NONE:
	  systems.first = reader.template read<ESBTL::ASCII>(pdb_file_name,
							  Accept_none_occupancy_policy(),
							   Self::s_alternate_selected);
	  break;
	case OP_MAX:
	  systems.first = reader.template read<ESBTL::ASCII>(pdb_file_name,
							  Max_occupancy_policy(),
							   Self::s_alternate_selected);
	  break;
	case OP_MIN:
	  systems.first = reader.template read<ESBTL::ASCII>(pdb_file_name,
							  Min_occupancy_policy(),
							   Self::s_alternate_selected);
	  break;
	case OP_LIST:
	  systems.first = false;
	  break;
	}
      return systems;
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class ConformationType, class PDBLineFormat>
    bool
    T_Protein_representation_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, ConformationType, PDBLineFormat>::
    load_covalent_structure_from_pdb(const std::string& pdb_file_name)
    {
      std::pair<bool, std::vector<Molecular_system> > systems = load_pdb_file(pdb_file_name);
      if(systems.first)
	{
	  this->m_systems.push_back(systems.second);
	  std::vector<std::pair<char, int> > missing_residues;
	  this->gather_missing_residues(this->m_systems.back()[0].get_model(Self::s_model_number), std::back_inserter(missing_residues));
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
	  this->m_number_of_loaded_atoms.push_back(this->m_systems.back()[0].get_model(Self::s_model_number).number_of_atoms());
	  this->m_structures.push_back(MolecularCovalentStructure());
	  MolecularCovalentStructureBuilder builder(Self::s_coarse_level);
	  builder(this->m_systems.back()[0].get_model(Self::s_model_number), this->m_structures.back());

	  int index = this->make_covalent_structure_conformation_mapping(this->m_systems.back()[0].get_model(Self::s_model_number), this->m_structures.back());

	  this->add_water(this->m_systems.back()[0].get_model(Self::s_model_number), this->m_structures.back(), builder, index);
	}
      return systems.first;
    }
    
    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class ConformationType, class PDBLineFormat>
    bool
    T_Protein_representation_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, ConformationType, PDBLineFormat>::
    load_protein_representation(std::size_t pos)
    {
      bool b = this->load_covalent_structure_from_pdb(Self::s_pdb_file_names[pos]);
      if(!b)
	{
	  std::cerr << "Problem while parsing file " << Self::s_pdb_file_names[pos] << std::endl;
	  return false;
	}

      std::string file_type = this->m_type_to_conformations_file[pos].first;
      std::string file_name = this->m_type_to_conformations_file[pos].second;

      if(file_type.compare("pdb") == 0)
	{
	  std::vector<FT> coords;
	  for(typename MolecularCovalentStructure::Particles_iterator it = this->m_structures.back().particles_begin(); it != this->m_structures.back().particles_end(); it++)
	    {
	      coords.push_back(this->m_structures.back().get_graph()[*it].atom->x());
	      coords.push_back(this->m_structures.back().get_graph()[*it].atom->y());
	      coords.push_back(this->m_structures.back().get_graph()[*it].atom->z());
	    }
	  this->m_conformations_ensembles.push_back(std::vector<ConformationType>());
	  this->m_conformations_ensembles.back().push_back(ConformationType());
	  Conformation_traits::build(coords.size(), coords.begin(), coords.end(), this->m_conformations_ensembles.back().back());
	  
	}
      else if(file_type.compare("pdblist") == 0)
	{
	  this->m_conformations_ensembles.push_back(std::vector<ConformationType>());
	  std::ifstream in(file_name.c_str());
	  while(!in.eof())
	    {
	      std::string pdb_file_name;
	      in >> pdb_file_name;
	      if(in.eof())
		continue;
	      
	      std::pair<bool, std::vector<Molecular_system> > systems = this->load_pdb_file(pdb_file_name);
	      if(systems.first)
		return false;

	      std::map<int, const typename Molecular_system::Atom*> index_to_atom;
	      for(typename Molecular_system::Model::Atoms_iterator it = systems.second[0].get_model(Self::s_model_number).atoms_begin();  it != systems.second[0].get_model(Self::s_model_number).atoms_end(); it++)
		index_to_atom.insert(std::make_pair(it->atom_serial_number(), &*it));
	      
	      std::vector<FT> coords;
	      for(typename std::map<int, const typename Molecular_system::Atom*>::const_iterator it = index_to_atom.begin(); it != index_to_atom.end(); it++)
		{
		  coords.push_back(it->second->x());
		  coords.push_back(it->second->y());
		  coords.push_back(it->second->z());
		}
	      this->m_conformations_ensembles.back().push_back(ConformationType());
	      Conformation_traits::build(coords.size(), coords.begin(), coords.end(), this->m_conformations_ensembles.back().back());
	      
	      
	    }
	  in.close();
	  
	}
      else if(file_type.compare("points") == 0)
	{
	  std::ifstream in(file_name.c_str());
	  this->m_conformations_ensembles.push_back(std::vector<ConformationType>());
	  while(!in.eof())
	    {
	      std::size_t dim;
	      in >> dim;
	      if(dim != this->m_structures[pos].get_number_of_modeled_particles()*3)
		{
		  std::cerr << "Conformations from file have not the same number of particles as the covalent structure" << std::endl;
		  return false;
		}
	      std::vector<FT> coords(dim, 0);
	      for(std::size_t i = 0; i < dim; i++)
		in >> coords[i];
	      
	      this->m_conformations_ensembles.back().push_back(ConformationType());
	      Conformation_traits::build(coords.size(), coords.begin(), coords.end(), this->m_conformations_ensembles.back().back());
		  
	    }
	}
      else
	assert(false);

      
      return b;
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class ConformationType, class PDBLineFormat>
    bool
    T_Protein_representation_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, ConformationType, PDBLineFormat>::
    load(unsigned verbose, std::ostream& out)
    {
      std::string message;
      if(!this->check_options(message))
	{
	  std::cerr << message << std::endl;
	  return false;
	}
      if(!this->prepare_conformations_file())
	{
	  std::cerr << "Error : bad numerotation of conformations vs covalent structures (multiple conformations list for a same covalent structure, or a conformations list is placed out of bound)" << std::endl;
	  return false;
	}
      for(unsigned i = 0; i < Self::s_pdb_file_names.size(); i++)
	if(!this->load_protein_representation(i))
	  return false;
	  
      if(verbose)
	{
	  out << "Covalent Structure File Loader statistics: " << std::endl;
	  this->statistics(out);
	}
      
      return true;
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class ConformationType, class PDBLineFormat>
    void
    T_Protein_representation_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, ConformationType, PDBLineFormat>::
    statistics(std::ostream& out)
    {
      out << "Number of loaded covalent structures: " << this->get_number_of_loaded_covalent_structures() << std::endl;
      out << "Details for each covalent structure :" << std::endl;

      for(unsigned i = 0; i < this->get_number_of_loaded_covalent_structures(); i++)
	{
	  out << "-- structure " << (i+1) << ":" << std::endl;
      	  out << "-- -- Number of loaded atoms: " << this->m_number_of_loaded_atoms[i] << std::endl;
      	  out << "-- -- Number of particles: " << this->get_covalent_structure(i).get_number_of_particles() << std::endl;
      	  out << "-- -- Number of modeled particles: " << this->get_covalent_structure(i).get_number_of_modeled_particles() << std::endl;
      	  out << "-- -- Number of loaded conformations: " << this->get_conformations_ensemble(i).size() << std::endl;
      	  out << "-- -- Number of bonds: " << this->get_covalent_structure(i).get_number_of_bonds() << std::endl;
      	  out << "-- -- Number of modeled bonds: " << this->get_covalent_structure(i).get_number_of_modeled_bonds() << std::endl;
	  if(!Self::s_without_disulfide_bonds)
	    {
	      out << "-- -- Number of built disulfide bonds: " << this-> m_number_of_ss_bonds[i] << " / " << this->m_tot_number_of_ss_bonds[i] << std::endl;

	    }
	}

    }


  template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class ConformationType, class PDBLineFormat>
  template <class OutputIterator>
  OutputIterator
  T_Protein_representation_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, ConformationType, PDBLineFormat>::
  gather_missing_residues(const typename Molecular_system::Model& model, OutputIterator out)const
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

    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class ConformationType, class PDBLineFormat>
    unsigned
    T_Protein_representation_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, ConformationType, PDBLineFormat>::    
    get_model_number(void)
    {
      return Self::s_model_number;
    }
    
    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class ConformationType, class PDBLineFormat>
    unsigned
    T_Protein_representation_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, ConformationType, PDBLineFormat>::    
    get_number_of_loaded_geometric_models(void)const
    {
      return this->m_systems.size();
    }


    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class ConformationType, class PDBLineFormat>    
    const typename T_Protein_representation_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, ConformationType, PDBLineFormat>::
    Molecular_geometric_model&
    T_Protein_representation_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, ConformationType, PDBLineFormat>::
    get_geometric_model(unsigned i, unsigned n)const
    {
      assert(i < this->get_number_of_loaded_geometric_models());
      assert(n <= (this->m_systems[i])[0].number_of_models());
      return (this->m_systems[i])[0].get_or_create_model(n);
    }


    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class ConformationType, class PDBLineFormat>    
    typename T_Protein_representation_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, ConformationType, PDBLineFormat>::
    Molecular_geometric_model&
    T_Protein_representation_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, ConformationType, PDBLineFormat>::
    get_geometric_model(unsigned i, unsigned n)
    {
      assert(i < this->get_number_of_loaded_geometric_models());
      assert(n <= (this->m_systems[i])[0].number_of_models());
      return (this->m_systems[i])[0].get_or_create_model(n);
    }
    
    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class ConformationType, class PDBLineFormat>    
    const typename T_Protein_representation_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, ConformationType, PDBLineFormat>::
    Molecular_geometric_model&
    T_Protein_representation_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, ConformationType, PDBLineFormat>::
    get_geometric_model(unsigned i)const
    {
      return this->get_geometric_model(i, Self::get_model_number());
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class ConformationType, class PDBLineFormat>    
    typename T_Protein_representation_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, ConformationType, PDBLineFormat>::
    Molecular_geometric_model&
    T_Protein_representation_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, ConformationType, PDBLineFormat>::
    get_geometric_model(unsigned i)
    {
      return this->get_geometric_model(i, Self::get_model_number());
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class ConformationType, class PDBLineFormat>    
    const typename T_Protein_representation_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, ConformationType, PDBLineFormat>::
    Molecular_geometric_model&
    T_Protein_representation_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, ConformationType, PDBLineFormat>::
    get_geometric_model(void)const
    {
      return this->get_geometric_model(0, Self::get_model_number());
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class MolecularCovalentStructureBuilder, class ConformationType, class PDBLineFormat>    
    typename T_Protein_representation_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, ConformationType, PDBLineFormat>::
    Molecular_geometric_model&
    T_Protein_representation_loader<ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder, ConformationType, PDBLineFormat>::
    get_geometric_model(void)
    {
      return this->get_geometric_model(0, Self::get_model_number());
    }

  }//end namespace IO

}//end namespace SBL

#endif
