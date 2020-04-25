// Copyright (c) 2008-2018 Inria Sophia Antipolis - Méditerranée (France).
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
   \brief Loader for proteins from PDB files.
   \author Frederic Cazals and Tom Dreyfus and Romain Tetley 
   \details 
   <b>Namespace</b>: IO\n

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

//#ifndef _SBL_MODELS_CONFORMATION_TRAITS_VECTOR_HPP_
//#include <SBL/Models/Conformation_traits_vector.hpp>
//#endif

#ifndef _SBL_CSB_PROTEIN_REPRESENTATION_HPP_
#include <SBL/CSB/Protein_representation.hpp>
#endif

namespace SBL
{

  namespace IO
  {

    //List of classes
    template <class ProteinRepresentation, class MolecularCovalentStructureBuilder, class PDBLineFormat>
    class T_Protein_representation_loader;
    class My_PDB_line_selector_chain;
    
    /**
       \sbl_add_package_main_class{Protein_representation, T_Protein_representation_loader,
       Loader for proteins from PDB files using ESBTL,

       Loader for proteins from PDB files using ESBTL.

       \tparam ProteinRepresentation A model of SBL::CSB::T_Protein_representation

       \tparam MolecularCovalentStructureBuilder Builder of the covalent structure.

       \tparam PDBLineFormat Format of a line in a PDB file\, determining wether a field of a line is mandatory or not (default is  ESBTL::Line_format<>)
       }
    */
    template <class ProteinRepresentation,
	      class MolecularCovalentStructureBuilder = SBL::CSB::T_Molecular_covalent_structure_builder_for_proteins<typename ProteinRepresentation::Polypeptide_chain::Molecular_covalent_structure>,
	      class PDBLineFormat = ESBTL::PDB::Line_format<> >
    class T_Protein_representation_loader : public SBL::IO::Loader_base
    {

      //Types

    public:

      //! The class itself.
      typedef T_Protein_representation_loader
      <ProteinRepresentation,
       MolecularCovalentStructureBuilder,
       PDBLineFormat>                                                     Self;

      //! \copydoc SBL::IO::Loader_base
      typedef SBL::IO::Loader_base                                        Base;

      //! Representation of the number type.
      typedef typename ESBTL::CGAL::EPIC_kernel_with_atom::FT             FT;

      //! \copydoc SBL::CSB::T_Protein_representation .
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

      typedef ESBTL::All_atom_system_builder<Molecular_system>       All_atom_system_builder;

      typedef My_PDB_line_selector_chain                                  PDB_line_selector_chain;

      typedef typename Molecular_covalent_structure::Particle_info    Particle_info;

      typedef SBL::CSB::T_Particle_info_traits<Particle_info>         Particle_info_traits;
      
      typedef typename Particle_info_traits::Finder                   Particle_info_finder;

      typedef SBL::CSB::T_Disulfide_bonds_finder<Particle_traits>      Disulfide_bonds_finder;

      enum Occ_pol 
	{
	  OP_ALL = 1,
	  OP_FORBIDDEN = 2,
	  OP_NONE = 3,
	  OP_MAX = 4,
	  OP_MIN = 5,
	  OP_LIST = 6
	}; //enum to select the occupancy policy
  
      typedef ESBTL::No_occupancy_policy<PDBLineFormat>                  No_occupancy_policy;
  
      typedef ESBTL::Accept_all_occupancy_policy<PDBLineFormat>          Accept_all_occupancy_policy;
  
      typedef ESBTL::Accept_none_occupancy_policy<PDBLineFormat>         Accept_none_occupancy_policy;
  
      typedef ESBTL::Max_occupancy_policy<PDBLineFormat>                 Max_occupancy_policy;
  
      typedef ESBTL::Min_occupancy_policy<PDBLineFormat>                 Min_occupancy_policy;

      //! \name Attributes
      //! @{

    private:

      static std::vector<std::string>                    s_pdb_file_names;

      static bool                                        s_is_loaded_water;

      static bool                                        s_is_loaded_hetatoms;

      static bool                                        s_allow_incomplete_chains;
      
      static unsigned                                    s_coarse_level;
      
      static double                                      s_max_bond_distance;
      
      static bool                                        s_without_disulfide_bonds;

      static unsigned                                    s_occupancy_mode;

      static char                                        s_alternate_selected;
  
      static double                                      s_water_B_factor_limit;

      static unsigned                                    s_model_number;

      static std::vector<std::string>                    s_loaded_chains;

      std::vector<Protein_representation>                m_proteins;
      
      std::vector<std::vector<Molecular_system> >        m_systems;
      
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

      //! \copydoc SBL::IO::Loader_base::check_options
      inline bool check_options(std::string& message)const;

      //! @}
      //! \name Internal
      //! @{
    
    private:

      inline int make_covalent_structure_conformation_mapping(const typename Molecular_system::Model& model, Molecular_covalent_structure& structure, unsigned verbose, std::ostream& out);

      inline void add_water(typename Molecular_system::Model& model, Molecular_covalent_structure& structure, const MolecularCovalentStructureBuilder& builder, int index);
      
      inline std::string get_output_prefix_from_pdb(const std::string& file_name)const;

      inline bool check_options(const std::string& file_name, std::string& message)const;

      inline bool check_structure_options(const std::string& file_name, std::string& message)const;

      inline bool check_conformations_options(const std::string& file_name, std::string& message)const;

      inline bool load_covalent_structure_from_pdb(const std::string& pdb_file_name, unsigned num, unsigned verbose, std::ostream& out);
      
      inline bool load_protein_representation(std::size_t pos, unsigned verbose, std::ostream& out);
      
      inline std::string get_chain_ids(const std::string& pdb_file_name, unsigned num);
      
      inline bool load_pdb_file(const std::string& pdb_file_name, unsigned num);
      
      inline void statistics(std::ostream& out);

      template <class OutputIterator>
      inline OutputIterator gather_missing_residues(const typename Molecular_system::Model& model, OutputIterator out)const;

      //! @}

    };//end class T_Protein_representation_loader
    
    //Implementation
    
    class My_PDB_line_selector_chain : public ESBTL::PDB_line_selector_chain
    {
      typedef ESBTL::PDB_line_selector_chain Base;
      bool _keep_hetatms;
    public:
      template<class Str_iterator>
      My_PDB_line_selector_chain
      (const Str_iterator& begin,const Str_iterator& end,
       bool keep_water=true,bool keep_remaining_chains=false,
       double Water_Bfactorlim=200,bool keep_hydrogen=false, bool keep_hetatms = false):
	Base(begin, end, keep_water, keep_remaining_chains, Water_Bfactorlim, keep_hydrogen), _keep_hetatms(keep_hetatms)
      {
      }
  
        template <class Line_format,class Occupancy_handler>
      int keep(const Line_format& line_format,const std::string& line,Occupancy_handler& occupancy){
	  if(line_format.record_type()==ESBTL::PDB::HETATM)
	    {
	      if(!ESBTL::is_water(std::make_pair(line_format,line)) && !_keep_hetatms)
		return DISCARD;
	    }
	    
	  return Base::keep(line_format, line, occupancy);
	}
    };


    template <class ProteinRepresentation, class MolecularCovalentStructureBuilder, class PDBLineFormat>
    std::vector<std::string> T_Protein_representation_loader <ProteinRepresentation, MolecularCovalentStructureBuilder, PDBLineFormat>::s_pdb_file_names;

    template <class ProteinRepresentation, class MolecularCovalentStructureBuilder, class PDBLineFormat>
    unsigned T_Protein_representation_loader <ProteinRepresentation, MolecularCovalentStructureBuilder, PDBLineFormat>::s_coarse_level = 0;
    
    template <class ProteinRepresentation, class MolecularCovalentStructureBuilder, class PDBLineFormat>
    double T_Protein_representation_loader <ProteinRepresentation, MolecularCovalentStructureBuilder, PDBLineFormat>::s_max_bond_distance = 3;
    
    template <class ProteinRepresentation, class MolecularCovalentStructureBuilder, class PDBLineFormat>
    bool T_Protein_representation_loader <ProteinRepresentation, MolecularCovalentStructureBuilder, PDBLineFormat>::s_is_loaded_water = false;
    
    template <class ProteinRepresentation, class MolecularCovalentStructureBuilder, class PDBLineFormat>
    bool T_Protein_representation_loader <ProteinRepresentation, MolecularCovalentStructureBuilder, PDBLineFormat>::s_is_loaded_hetatoms = false;
    
    template <class ProteinRepresentation, class MolecularCovalentStructureBuilder, class PDBLineFormat>
    bool T_Protein_representation_loader <ProteinRepresentation, MolecularCovalentStructureBuilder, PDBLineFormat>::s_allow_incomplete_chains = false;
    
    template <class ProteinRepresentation, class MolecularCovalentStructureBuilder, class PDBLineFormat>
    bool T_Protein_representation_loader <ProteinRepresentation, MolecularCovalentStructureBuilder, PDBLineFormat>::s_without_disulfide_bonds = false;
    
    template <class ProteinRepresentation, class MolecularCovalentStructureBuilder, class PDBLineFormat>
    unsigned T_Protein_representation_loader <ProteinRepresentation, MolecularCovalentStructureBuilder, PDBLineFormat>::s_occupancy_mode = 2;
       
    template <class ProteinRepresentation, class MolecularCovalentStructureBuilder, class PDBLineFormat>
    char T_Protein_representation_loader <ProteinRepresentation, MolecularCovalentStructureBuilder, PDBLineFormat>::s_alternate_selected = ' ';
    
    template <class ProteinRepresentation, class MolecularCovalentStructureBuilder, class PDBLineFormat>
    double T_Protein_representation_loader <ProteinRepresentation, MolecularCovalentStructureBuilder, PDBLineFormat>::s_water_B_factor_limit = 80;
    
    template <class ProteinRepresentation, class MolecularCovalentStructureBuilder, class PDBLineFormat>
    unsigned T_Protein_representation_loader <ProteinRepresentation, MolecularCovalentStructureBuilder, PDBLineFormat>::s_model_number = 1;

    template <class ProteinRepresentation, class MolecularCovalentStructureBuilder, class PDBLineFormat>
    std::vector<std::string> T_Protein_representation_loader <ProteinRepresentation, MolecularCovalentStructureBuilder, PDBLineFormat>::s_loaded_chains;
    
    template <class ProteinRepresentation, class MolecularCovalentStructureBuilder, class PDBLineFormat>
    boost::program_options::options_description
    T_Protein_representation_loader <ProteinRepresentation, MolecularCovalentStructureBuilder, PDBLineFormat>::
    add_options(void)const
    {
      boost::program_options::options_description options("Protein representation loader");
      options.add_options()
	("pdb-file",
	 boost::program_options::value<std::vector<std::string> >(&Self::s_pdb_file_names),
	 "Input PDB file.")
	("water",
	 boost::program_options::value<bool>(&Self::s_is_loaded_water)->default_value(false)->implicit_value(true),
	 "loads water molecules")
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
    template <class ProteinRepresentation, class MolecularCovalentStructureBuilder, class PDBLineFormat>
    const std::string&
    T_Protein_representation_loader <ProteinRepresentation, MolecularCovalentStructureBuilder, PDBLineFormat>::
    get_input_file_name(void)const
    {
      return this->s_pdb_file_names[0]; 
    }

    //XRT: discuss this with Tom
    template <class ProteinRepresentation, class MolecularCovalentStructureBuilder, class PDBLineFormat>
    const std::string&
    T_Protein_representation_loader <ProteinRepresentation, MolecularCovalentStructureBuilder, PDBLineFormat>::
    get_input_file_name(unsigned i)const
    {
      assert(i < this->s_pdb_file_names.size());
      return this->s_pdb_file_names[i];
    }

    template <class ProteinRepresentation, class MolecularCovalentStructureBuilder, class PDBLineFormat>
    void
    T_Protein_representation_loader <ProteinRepresentation, MolecularCovalentStructureBuilder, PDBLineFormat>::
    add_input_pdb_file(const std::string& file_name)
    {
      Self::s_pdb_file_names.push_back(file_name);
    }

    template <class ProteinRepresentation, class MolecularCovalentStructureBuilder, class PDBLineFormat>
    void
    T_Protein_representation_loader <ProteinRepresentation, MolecularCovalentStructureBuilder, PDBLineFormat>::
    set_coarse_level(unsigned coarse_level)
    {
      Self::s_coarse_level = coarse_level;
    }

    template <class ProteinRepresentation, class MolecularCovalentStructureBuilder, class PDBLineFormat>
    void
    T_Protein_representation_loader <ProteinRepresentation, MolecularCovalentStructureBuilder, PDBLineFormat>::
    set_max_bond_distance(double max_bond_distance)
    {
      Self::s_max_bond_distance = max_bond_distance;
    }
      

    template <class ProteinRepresentation, class MolecularCovalentStructureBuilder, class PDBLineFormat>
    void
    T_Protein_representation_loader <ProteinRepresentation, MolecularCovalentStructureBuilder, PDBLineFormat>::
    set_loaded_water(bool with_water)
    {
      Self::s_is_loaded_water = with_water;
    }

    template <class ProteinRepresentation, class MolecularCovalentStructureBuilder, class PDBLineFormat>
    bool
    T_Protein_representation_loader <ProteinRepresentation, MolecularCovalentStructureBuilder, PDBLineFormat>::
    is_loaded_water(void)
    {
      return Self::s_is_loaded_water;
    }

    template <class ProteinRepresentation, class MolecularCovalentStructureBuilder, class PDBLineFormat>
    void
    T_Protein_representation_loader <ProteinRepresentation, MolecularCovalentStructureBuilder, PDBLineFormat>::
    set_loaded_hetatoms(bool with_hetatoms)
    {
      Self::s_is_loaded_hetatoms = with_hetatoms;
    }

    template <class ProteinRepresentation, class MolecularCovalentStructureBuilder, class PDBLineFormat>
    bool
    T_Protein_representation_loader <ProteinRepresentation, MolecularCovalentStructureBuilder, PDBLineFormat>::
    is_loaded_hetatoms(void)
    {
      return Self::s_is_loaded_hetatoms;
    }

    template <class ProteinRepresentation, class MolecularCovalentStructureBuilder, class PDBLineFormat>
    void
    T_Protein_representation_loader <ProteinRepresentation, MolecularCovalentStructureBuilder, PDBLineFormat>::
    set_allow_incomplete_chains(bool with_incomplete_chains)
    {
      Self::s_allow_incomplete_chains = with_incomplete_chains;
    }

    template <class ProteinRepresentation, class MolecularCovalentStructureBuilder, class PDBLineFormat>
    void
    T_Protein_representation_loader <ProteinRepresentation, MolecularCovalentStructureBuilder, PDBLineFormat>::
    set_without_disulfide_bonds(bool without_ss)
    {
      Self::s_without_disulfide_bonds = without_ss;
    }
    template <class ProteinRepresentation, class MolecularCovalentStructureBuilder, class PDBLineFormat>
    void
    T_Protein_representation_loader <ProteinRepresentation, MolecularCovalentStructureBuilder, PDBLineFormat>::
    set_occupancy_factor(unsigned i)
    {
      Self::s_occupancy_mode = i;
    }
    template <class ProteinRepresentation, class MolecularCovalentStructureBuilder, class PDBLineFormat>
    unsigned
    T_Protein_representation_loader <ProteinRepresentation, MolecularCovalentStructureBuilder, PDBLineFormat>::
    get_occupancy_factor(void)
    {
      return (unsigned)Self::s_occupancy_mode;
    }

    template <class ProteinRepresentation, class MolecularCovalentStructureBuilder, class PDBLineFormat>
    void
    T_Protein_representation_loader <ProteinRepresentation, MolecularCovalentStructureBuilder, PDBLineFormat>::
    set_alternate_coordinate(char altc)
    {
      Self::s_alternate_selected = altc;
    }

    template <class ProteinRepresentation, class MolecularCovalentStructureBuilder, class PDBLineFormat>
    void
    T_Protein_representation_loader <ProteinRepresentation, MolecularCovalentStructureBuilder, PDBLineFormat>::
    set_PDB_model_number(unsigned n)
    {
      Self::s_model_number = n;
    }

    template <class ProteinRepresentation, class MolecularCovalentStructureBuilder, class PDBLineFormat>
    void
    T_Protein_representation_loader <ProteinRepresentation, MolecularCovalentStructureBuilder, PDBLineFormat>::
    set_loaded_chains(const std::string& chains)
    {
      if(Self::s_loaded_chains.empty())
	Self::s_loaded_chains.push_back(chains);
      else
	Self::s_loaded_chains[0] = chains;
    }

    template <class ProteinRepresentation, class MolecularCovalentStructureBuilder, class PDBLineFormat>
    std::string
    T_Protein_representation_loader <ProteinRepresentation, MolecularCovalentStructureBuilder, PDBLineFormat>::
    get_loaded_chains(void)
    {
      if(Self::s_loaded_chains.empty())
	return "";
      else
	return Self::s_loaded_chains[0];
    }

    template <class ProteinRepresentation, class MolecularCovalentStructureBuilder, class PDBLineFormat>
    std::string
    T_Protein_representation_loader <ProteinRepresentation, MolecularCovalentStructureBuilder, PDBLineFormat>::
    get_loaded_chains(unsigned i)
    {
      if(Self::s_loaded_chains.size() < i)
	return "";
      else
	return Self::s_loaded_chains[i];
    }

    template <class ProteinRepresentation, class MolecularCovalentStructureBuilder, class PDBLineFormat>
    void
    T_Protein_representation_loader <ProteinRepresentation, MolecularCovalentStructureBuilder, PDBLineFormat>::
    set_loaded_chains(unsigned i, const std::string& chains)
    {
      while(Self::s_loaded_chains.size() < i)
	Self::s_loaded_chains.push_back("");

      if(Self::s_loaded_chains.size() == i)
	Self::s_loaded_chains.push_back(chains);
      else
	Self::s_loaded_chains[i] = chains;
    }
    
    template <class ProteinRepresentation, class MolecularCovalentStructureBuilder, class PDBLineFormat>
    unsigned
    T_Protein_representation_loader <ProteinRepresentation, MolecularCovalentStructureBuilder, PDBLineFormat>::
    get_number_of_loaded_proteins(void)const
    {
      return this->m_structures.size();
    }

    template <class ProteinRepresentation, class MolecularCovalentStructureBuilder, class PDBLineFormat>
    const ProteinRepresentation&
    T_Protein_representation_loader <ProteinRepresentation, MolecularCovalentStructureBuilder, PDBLineFormat>::
    get_protein(unsigned i)const
    {
      assert(i < this->get_number_of_loaded_proteins());
      return this->m_proteins[i];
    }

    template <class ProteinRepresentation, class MolecularCovalentStructureBuilder, class PDBLineFormat>
    ProteinRepresentation&
    T_Protein_representation_loader <ProteinRepresentation, MolecularCovalentStructureBuilder, PDBLineFormat>::
    get_protein(unsigned i)
    {
      assert(i < this->get_number_of_loaded_proteins());
      return this->m_proteins[i];
    }

    template <class ProteinRepresentation, class MolecularCovalentStructureBuilder, class PDBLineFormat>
    int
    T_Protein_representation_loader <ProteinRepresentation, MolecularCovalentStructureBuilder, PDBLineFormat>::
    make_covalent_structure_conformation_mapping(const typename Molecular_system::Model& model, Molecular_covalent_structure& structure, unsigned verbose, std::ostream& out)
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
      finder.find_disulfide_bonds(verbose, out);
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

    template <class ProteinRepresentation, class MolecularCovalentStructureBuilder, class PDBLineFormat>
    void
    T_Protein_representation_loader <ProteinRepresentation, MolecularCovalentStructureBuilder, PDBLineFormat>::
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
    
    template <class ProteinRepresentation, class MolecularCovalentStructureBuilder, class PDBLineFormat>
    std::string
    T_Protein_representation_loader <ProteinRepresentation, MolecularCovalentStructureBuilder, PDBLineFormat>::
    get_output_prefix_from_pdb(const std::string& file_name)const
    {
      boost::filesystem::path path(file_name);
      std::ostringstream prefix_oss;
      prefix_oss << "_cs_pdb_files_"  << path.stem().string() << "_";
      return prefix_oss.str();
    }
    
    template <class ProteinRepresentation, class MolecularCovalentStructureBuilder, class PDBLineFormat>
    std::string
    T_Protein_representation_loader <ProteinRepresentation, MolecularCovalentStructureBuilder, PDBLineFormat>::
    get_output_prefix(void)const
    {
      std::ostringstream prefix_oss;
      
      // names of pdb files
      for(unsigned i = 0; i < Self::s_pdb_file_names.size(); i++) prefix_oss << this->get_output_prefix_from_pdb(Self::s_pdb_file_names[i]);
      // xfc: adding chains spec in output prefix
      for(unsigned i = 0; i < Self::s_loaded_chains.size(); i++)  prefix_oss << "_chains_" << Self::s_loaded_chains[i];
      
      if(Self::s_occupancy_mode != 2)	prefix_oss << "_p_" << Self::s_occupancy_mode << "_";
      if(Self::s_is_loaded_water)	prefix_oss << "_w_";
      if(Self::s_is_loaded_hetatoms)	prefix_oss << "_hetatms_";
      if(Self::s_water_B_factor_limit != 80)	prefix_oss << "_B_" << Self::s_water_B_factor_limit << "_";

      return prefix_oss.str();
    }

    template <class ProteinRepresentation, class MolecularCovalentStructureBuilder, class PDBLineFormat>
    std::string
    T_Protein_representation_loader <ProteinRepresentation, MolecularCovalentStructureBuilder, PDBLineFormat>::
    get_name(void)const
    {
      return "SBL::IO::T_Protein_representation_loader";
    }

    template <class ProteinRepresentation, class MolecularCovalentStructureBuilder, class PDBLineFormat>
    bool
    T_Protein_representation_loader <ProteinRepresentation, MolecularCovalentStructureBuilder, PDBLineFormat>::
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

    template <class ProteinRepresentation, class MolecularCovalentStructureBuilder, class PDBLineFormat>
    bool
    T_Protein_representation_loader <ProteinRepresentation, MolecularCovalentStructureBuilder, PDBLineFormat>::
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

    template <class ProteinRepresentation, class MolecularCovalentStructureBuilder, class PDBLineFormat>
    bool
    T_Protein_representation_loader <ProteinRepresentation, MolecularCovalentStructureBuilder, PDBLineFormat>::
    check_options(std::string& message)const
    {
      for(unsigned i = 0; i < Self::s_pdb_file_names.size(); i++)
	if(!this->check_structure_options(Self::s_pdb_file_names[i], message))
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

    template <class ProteinRepresentation, class MolecularCovalentStructureBuilder, class PDBLineFormat>
    std::string
    T_Protein_representation_loader <ProteinRepresentation, MolecularCovalentStructureBuilder, PDBLineFormat>::
    get_chain_ids(const std::string& pdb_file_name, unsigned num)
    {
      
      std::vector<Molecular_system> systems;
      bool ok = false;
      ESBTL::PDB_line_selector selector;
      All_atom_system_builder system_builder(systems, selector.max_nb_systems());
      ESBTL::Line_reader_with_info<PDBLineFormat, ESBTL::PDB_line_selector, All_atom_system_builder> reader(selector,system_builder);
      switch((Occ_pol)Self::s_occupancy_mode)
	{
	case OP_FORBIDDEN: 
	  ok = reader.template read<ESBTL::ASCII>(pdb_file_name,
						  No_occupancy_policy(),
						  Self::s_alternate_selected);
	  break;
	case OP_ALL:
	  ok = reader.template read<ESBTL::ASCII>(pdb_file_name,
						  Accept_all_occupancy_policy(),
						  Self::s_alternate_selected);
	  break;      
	case OP_NONE:
	  ok = reader.template read<ESBTL::ASCII>(pdb_file_name,
						  Accept_none_occupancy_policy(),
						  Self::s_alternate_selected);
	  break;
	case OP_MAX:
	  ok = reader.template read<ESBTL::ASCII>(pdb_file_name,
						  Max_occupancy_policy(),
						  Self::s_alternate_selected);
	  break;
	case OP_MIN:
	  ok = reader.template read<ESBTL::ASCII>(pdb_file_name,
						  Min_occupancy_policy(),
						  Self::s_alternate_selected);
	  break;
	case OP_LIST:
	  ok = false;
	  break;
	}

      std::string chain_ids;
      if(ok){
	for(typename Molecular_system::Model::Chains_iterator it = systems[0].get_model(Self::s_model_number).chains_begin(); it != systems[0].get_model(Self::s_model_number).chains_end(); it++)
	  {
	    std::ostringstream oss;
	    oss << it->chain_identifier();
	    chain_ids += oss.str();
	  }
      }
      return chain_ids;
    }

    template <class ProteinRepresentation, class MolecularCovalentStructureBuilder, class PDBLineFormat>
    bool
    T_Protein_representation_loader <ProteinRepresentation, MolecularCovalentStructureBuilder, PDBLineFormat>::
    load_pdb_file(const std::string& pdb_file_name, unsigned num)
    {
      m_systems.push_back(std::vector<Molecular_system>());
      bool ok = false;
      std::string chain_ids;
      if(Self::s_loaded_chains.size() <= num || Self::s_loaded_chains[num].size() == 0)
	chain_ids = get_chain_ids(pdb_file_name, num);
      else
	chain_ids = Self::s_loaded_chains[num];
      std::vector<std::string> vec_chain_ids;
      for(size_t i = 0; i < chain_ids.size(); i++)
	{
	  std::ostringstream oss; oss << chain_ids[i];
	  vec_chain_ids.push_back(oss.str());
	}
      PDB_line_selector_chain selector(vec_chain_ids.begin(), vec_chain_ids.end(), Self::s_is_loaded_water, false, 200., true, Self::s_is_loaded_hetatoms);
      All_atom_system_builder system_builder(m_systems.back(), selector.max_nb_systems());
      ESBTL::Line_reader_with_info<PDBLineFormat, PDB_line_selector_chain, All_atom_system_builder> reader(selector,system_builder);
      switch((Occ_pol)Self::s_occupancy_mode)
	{
	case OP_FORBIDDEN: 
	  ok = reader.template read<ESBTL::ASCII>(pdb_file_name,
						  No_occupancy_policy(),
						  Self::s_alternate_selected);
	  break;
	case OP_ALL:
	  ok = reader.template read<ESBTL::ASCII>(pdb_file_name,
						  Accept_all_occupancy_policy(),
						  Self::s_alternate_selected);
	  break;      
	case OP_NONE:
	  ok = reader.template read<ESBTL::ASCII>(pdb_file_name,
						  Accept_none_occupancy_policy(),
						  Self::s_alternate_selected);
	  break;
	case OP_MAX:
	  ok = reader.template read<ESBTL::ASCII>(pdb_file_name,
						  Max_occupancy_policy(),
						  Self::s_alternate_selected);
	  break;
	case OP_MIN:
	  ok = reader.template read<ESBTL::ASCII>(pdb_file_name,
						  Min_occupancy_policy(),
						  Self::s_alternate_selected);
	  break;
	case OP_LIST:
	  ok = false;
	  break;
	}

      return ok;
    }

    template <class ProteinRepresentation, class MolecularCovalentStructureBuilder, class PDBLineFormat>
    bool
    T_Protein_representation_loader <ProteinRepresentation, MolecularCovalentStructureBuilder, PDBLineFormat>::
    load_covalent_structure_from_pdb(const std::string& pdb_file_name, unsigned num, unsigned verbose, std::ostream& out)
    {
      bool ok = load_pdb_file(pdb_file_name, num);
      if(ok)
	{
	  this->m_proteins.push_back(Protein_representation());
	  this->m_structures.push_back(std::vector<Molecular_covalent_structure>());
	  this->m_number_of_ss_bonds.push_back(0);
	  this->m_tot_number_of_ss_bonds.push_back(0);
	  for(size_t i = 0; i < this->m_systems.back().size(); i++)
	    {	      
	      if(!this->m_systems.back()[i].has_model(Self::s_model_number))
		{
		  std::cerr << "Warning : the loader was not able to load the " << (i+1) << "th chain of the " << this->m_systems.size() << "th PDB file" << std::endl;
		  continue;
		}
	      std::vector<std::pair<char, int> > missing_residues;
	      this->gather_missing_residues(this->m_systems.back()[i].get_model(Self::s_model_number), std::back_inserter(missing_residues));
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
	      if(i == 0){
		this->m_number_of_loaded_atoms.push_back(this->m_systems.back()[0].get_model(Self::s_model_number).number_of_atoms());
		this->m_number_of_loaded_residues.push_back(this->m_systems.back()[0].get_model(Self::s_model_number).number_of_residues());
	      }
	      else{
		this->m_number_of_loaded_atoms.back() += this->m_systems.back()[i].get_model(Self::s_model_number).number_of_atoms();
		this->m_number_of_loaded_residues.back() += this->m_systems.back()[i].get_model(Self::s_model_number).number_of_residues();
	      }

	      this->m_structures.back().push_back(Molecular_covalent_structure());
	      MolecularCovalentStructureBuilder builder(Self::s_coarse_level, Self::s_max_bond_distance);
	      bool b = builder(this->m_systems.back()[i].get_model(Self::s_model_number), this->m_structures.back().back());
	      if(!b)
		{
		  this->m_structures.back().pop_back();
		}
	      else
		{
		  int index = this->make_covalent_structure_conformation_mapping(this->m_systems.back()[i].get_model(Self::s_model_number), this->m_structures.back().back(), verbose, out);
		  this->add_water(this->m_systems.back()[i].get_model(Self::s_model_number), this->m_structures.back().back(), builder, index);
		}
	    }
	}
      return ok;
    }
    
    template <class ProteinRepresentation, class MolecularCovalentStructureBuilder, class PDBLineFormat>
    bool
    T_Protein_representation_loader <ProteinRepresentation, MolecularCovalentStructureBuilder, PDBLineFormat>::
    load_protein_representation(std::size_t pos, unsigned verbose, std::ostream& out)
    {
      bool b = this->load_covalent_structure_from_pdb(Self::s_pdb_file_names[pos], pos, verbose, out);
      if(!b)
	{
	  std::cerr << "Problem while parsing file " << Self::s_pdb_file_names[pos] << std::endl;
	  return false;
	}

      for(size_t i = 0; i < this->m_structures.back().size(); i++)
	{
	  char current_chain_id = ' ';
	  std::vector<FT> coords;
	  for(typename Molecular_covalent_structure::Particles_iterator it = this->m_structures.back()[i].particles_begin(); it != this->m_structures.back()[i].particles_end(); it++)
	    {
	      current_chain_id = this->m_structures.back()[i].get_graph()[*it].chain_id;
	      coords.push_back(this->m_structures.back()[i].get_graph()[*it].atom->x());
	      coords.push_back(this->m_structures.back()[i].get_graph()[*it].atom->y());
	      coords.push_back(this->m_structures.back()[i].get_graph()[*it].atom->z());
	    }
	  this->m_conformations_ensembles.push_back(std::vector<Conformation_type>());
	  this->m_conformations_ensembles.back().push_back(Conformation_type());
	  Conformation_traits::build(coords.size(), coords.begin(), coords.end(), this->m_conformations_ensembles.back().back());
	  std::size_t j = i;
	  char chain_id = this->m_systems.back()[j].get_model(Self::s_model_number).chains_begin()->chain_identifier();
	  while(chain_id != current_chain_id)
	    {
	      j++;
	      chain_id = this->m_systems.back()[j].get_model(Self::s_model_number).chains_begin()->chain_identifier();
	    }
	  this->m_proteins.back().create_chain(chain_id, this->m_systems.back()[j].get_model(Self::s_model_number), this->m_structures.back()[i], this->m_conformations_ensembles.back().back());
	  boost::filesystem::path pdb_path(Self::s_pdb_file_names[pos]);
	  this->m_proteins.back().get_name() = pdb_path.stem().string();
	}
      
      return b;
    }

    template <class ProteinRepresentation, class MolecularCovalentStructureBuilder, class PDBLineFormat>
    bool
    T_Protein_representation_loader <ProteinRepresentation, MolecularCovalentStructureBuilder, PDBLineFormat>::
    load(unsigned verbose, std::ostream& out)
    {
      std::string message;
      if(!this->check_options(message))
	{
	  std::cerr << message << std::endl;
	  return false;
	}
      for(unsigned i = 0; i < Self::s_pdb_file_names.size(); i++)
        if(!this->load_protein_representation(i, verbose, out))
	  return false;
	  
      if(verbose)
        {
          out << "Covalent Structure File Loader statistics: " << std::endl;
          this->statistics(out);
        }
      
      return true;
    }

    template <class ProteinRepresentation, class MolecularCovalentStructureBuilder, class PDBLineFormat>
    void
    T_Protein_representation_loader <ProteinRepresentation, MolecularCovalentStructureBuilder, PDBLineFormat>::
    statistics(std::ostream& out)
    {
      out << "Number of loaded proteins: " << this->get_number_of_loaded_proteins() << std::endl;
      out << "Details for each protein :" << std::endl;

      for(unsigned i = 0; i < this->get_number_of_loaded_proteins(); i++)
	{
	  out << "-- structure " << (i+1) << ":" << std::endl;
      	  out << "-- -- Number of loaded chains: " << this->get_protein(i).get_number_of_chains() << std::endl;
      	  out << "-- -- Number of loaded atoms: " << this->m_number_of_loaded_atoms[i] << std::endl;
	  out << "-- -- Number of loaded residues: " << this->m_number_of_loaded_residues[i] << std::endl;
      	  out << "-- -- Number of particles: " << this->get_protein(i).get_number_of_particles() << std::endl;
      	  out << "-- -- Number of embedded particles: " << this->get_protein(i).get_number_of_embedded_particles() << std::endl;
      	  out << "-- -- Number of bonds: " << this->get_protein(i).get_number_of_bonds() << std::endl;
      	  out << "-- -- Number of embedded bonds: " << this->get_protein(i).get_number_of_embedded_bonds() << std::endl;
	  if(!Self::s_without_disulfide_bonds)
	    {
	      out << "-- -- Number of built disulfide bonds: " << this-> m_number_of_ss_bonds[i] << " / " << this->m_tot_number_of_ss_bonds[i] << std::endl;

	    }
	}

    }


  template <class ProteinRepresentation, class MolecularCovalentStructureBuilder, class PDBLineFormat>
  template <class OutputIterator>
  OutputIterator
  T_Protein_representation_loader <ProteinRepresentation, MolecularCovalentStructureBuilder, PDBLineFormat>::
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

    template <class ProteinRepresentation, class MolecularCovalentStructureBuilder, class PDBLineFormat>
    unsigned
    T_Protein_representation_loader <ProteinRepresentation, MolecularCovalentStructureBuilder, PDBLineFormat>::    
    get_model_number(void)
    {
      return Self::s_model_number;
    }

  }//end namespace IO

}//end namespace SBL

#endif
