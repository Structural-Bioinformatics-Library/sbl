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

#ifndef _SBL_MODELS_CONFORMATIONS_FILE_LOADER_HPP_
#define _SBL_MODELS_CONFORMATIONS_FILE_LOADER_HPP_

/** \file Conformations_file_loader.hpp
   \brief Application allowing to load conformations from a list of PDB files using ESBTL, or from a plain txt file listing the conformations as Point_d.
   \author Frederic Cazals and Tom Dreyfus
   \details 
   <b>Namespace</b>: None\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :

   \li ESBTL
*/

#ifndef _SBL_MODELS_PDB_FILE_LOADER_HPP_
#include <SBL/Models/PDB_file_loader.hpp>
#endif

#ifndef _SBL_MODELS_POINTS_D_FILE_LOADER_HPP_
#include <SBL/Models/Points_d_file_loader.hpp>
#endif

#ifdef SBL_WITH_GROMACS

#ifndef YY
#define SBL_UNDEFINED_YY_MACRO
#endif

#ifndef _GROMACS_XTCIO_H_
//#include <gromacs/xtcio.h>
#include <gromacs/fileio/xtcio.h>

//In new versions of gromacs, a YY macro is defined to be 1, messing
//with boost/quantity using a YY template parameter. We unset it if it
//exists and did not exist before
#ifdef SBL_UNDEFINED_YY_MACRO
#ifdef YY
#undef SBL_UNDEFINED_YY_MACRO
#undef YY
#endif
#endif

#endif
#endif

#ifndef _CGAL_CARTESIAN_D_H_
#define _CGAL_CARTESIAN_D_H_
#include <CGAL/Cartesian_d.h>
#endif

#ifndef _BOOST_REGEX_HPP_
#define _BOOST_REGEX_HPP_
#include <boost/regex.hpp>
#endif

#include<SBL/Models/Conformation_traits.hpp>

namespace SBL
{

  namespace Models
  {

    //List of classes
    template <class ConformationType> class T_Conformation_builder_cartesian_default;
    template <class ConformationType, class ConformationBuilder, class ESBTLMolecularSystem, class PDBLineFormat>
    class T_Conformations_file_loader;

    /**
       \sbl_add_package_internal_class{MolecularGeometryLoader, T_Conformation_builder_cartesian_default,
       Default builder for conformations with cartesian coordinates,

       \details Default builder for conformations with cartesian coordinates.

       \tparam ConformationType Output conformation type.
       }
    */
    template <class ConformationType>
    class T_Conformation_builder_cartesian_default
    {
    public:
      inline T_Conformation_builder_cartesian_default(void){}
      template <class Model>
      inline T_Conformation_builder_cartesian_default(const Model& model){}
      template <class InputIterator>
      inline ConformationType operator()(int dimension, InputIterator begin, InputIterator end)
      {
	ConformationType C;
	SBL::Models::T_Conformation_traits<ConformationType>::build(dimension, begin, end, C);
	return C;
      }
      
    };//end class T_Conformation_builder_cartesian_default


    /**
       \sbl_add_package_main_class{MolecularGeometryLoader, T_Conformations_file_loader,
       Application allowing to load conformations from a list of PDB files using ESBTL\, or from a plain txt file listing the conformations as Point_d.,

       It combines the options from the SBL::Models::T_PDB_file_loader and the SBL::Models::T_Points_d_file_loader

       \tparam ConformationType Representation of a conformation as a point in dimension D\, where D is three times the number of particles in the conformation.

       \tparam ConformationBuilder Functor building a conformation from a dD point or a molecular model from the ESBTL.

       \tparam ESBTLMolecularSystem Representation of a molecular system in ESBTL (default is ESBTL::Default_system)

       \tparam PDBLineFormat Format of a line in a PDB file\, determining wether a field of a line is mandatory or not (default is  ESBTL::Line_format<>)
       }
    */
    template <class ConformationType = CGAL::Cartesian_d<ESBTL::CGAL::EPIC_kernel_with_atom::FT>::Point_d,
	      class ConformationBuilder = T_Conformation_builder_cartesian_default<ConformationType>,
	      class ESBTLMolecularSystem = ESBTL::Molecular_system<ESBTL::Default_system_items, ESBTL::CGAL::EPIC_kernel_with_atom::Point_3>, 
	      class PDBLineFormat = ESBTL::PDB::Line_format<> >
    class T_Conformations_file_loader : public SBL::IO::Loader_base
    {

      //Types

    public:
  
      typedef T_Conformations_file_loader<ConformationType,
					  ConformationBuilder,
					  ESBTLMolecularSystem, 
					  PDBLineFormat>                  Self;

      typedef SBL::IO::Loader_base                                        Base;

      typedef typename ESBTL::CGAL::EPIC_kernel_with_atom::FT             FT;

      typedef ConformationType                                            Molecular_geometric_model;

      typedef std::vector<Molecular_geometric_model>                      Molecular_geometric_model_ensemble;

    private:
  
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

      //! Builder of ESBTL molecular systems including all atoms that are read.
      typedef ESBTL::All_atom_system_builder<ESBTLMolecularSystem>       All_atom_system_builder;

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
      struct Is_loaded_atom;

      //! Selector checking wheter an atom has to be included in a ESBTL molecular system or not.
      typedef ESBTL::Generic_line_selector<Is_loaded_atom>            PDB_line_selector_one_system;

      //! \name Attributes
      //! @{

    private:

      //! File names for pdb, one per conformations ensemble.
      static std::vector<std::string>                    s_pdb_file_names;

      //! File names for points, one per conformations ensemble.
      static std::vector<std::string>                    s_points_file_names;

#ifdef SBL_WITH_GROMACS
      //! XTC file names, one per conformations ensemble.
      static std::vector<std::string>                    s_xtc_file_names;
#endif
      
      //! Tag checking that water molecules are loaded.
      static  bool                                        s_load_water;

      //! Tag checking that atoms not specified for any system are loaded in a supplemental system.
      static  bool                                        s_load_hetatms;

      //! Tag checking that hydrogen is loaded.
      static bool                                        s_load_hydrogens;

      //! Specification of an alternate selection.
      static char                                        s_alternate_selected;

      //! Occupancy policy mode.
      static unsigned                                    s_occupancy_mode;
  
      //! Temperature threshold for loading the atoms.
      static double                                      s_water_B_factor_limit;

      //! When several models are in a PDB file, select one of them.
      static unsigned                                    s_model_number;

      //! Chains to load
      static std::string                                 s_loaded_chains;

      static bool                                        s_pdb_to_points;

      //! Collection of loaded ensembles.
      std::vector<Molecular_geometric_model_ensemble> m_ensembles;

      //! COllection of builders, one per ensemble.
      std::vector<ConformationBuilder>                m_builders;

      //! @}
      //! \name Constructors
      //! @{
    
    public:

      //! Default Constructor
      inline T_Conformations_file_loader(void);

      //! @}
      //! \name Parameters
      //! @{
    
    public:

      inline boost::program_options::options_description add_options(void)const;

      //! Return the name of the input file when only one is given.
      inline const std::string& get_input_file_name(void)const;

      //! Return the name of the ith input file.
      inline const std::string& get_input_file_name(unsigned i)const;

      //! \brief Add manually the name of an input PDB file or a text file PDB list.
      static inline void add_input_pdb_file_name(const std::string& file_name);


      //! \brief Add manually the name of an input Points file.
      static inline void add_input_points_file_name(const std::string& file_name);
      
      //! Return the number of the model used in the PDB files.
      inline unsigned get_model_number(void)const;
      
      static inline void set_model_number(unsigned i);

      inline size_t get_number_of_models(const std::string& pdb_file_name)const;

      inline size_t get_number_of_models()const;

      //! Check that water molecules are loaded.
      inline bool is_loaded_water(void)const;

      inline void set_occupancy_policy(unsigned policy);

      inline void set_loaded_water(bool b);

      //! Check that hydrogen are loaded.
      inline bool is_loaded_hydrogen(void)const;

      inline void set_loaded_hydrogen(bool b);

      inline void set_loaded_chains(const std::string& loaded_chains);

      inline void save_ensembles(void);

      //! @}
      //! \name Access
      //! @{
    
    public:

      //! Number of loaded Conformations ensembles.
      inline unsigned get_number_of_loaded_geometric_model_ensembles(void)const;

      //! ith Conformations ensemble (const).
      inline const Molecular_geometric_model_ensemble& get_geometric_model_ensemble(unsigned i)const;

      //! ith Conformations ensemble.
      inline Molecular_geometric_model_ensemble& get_geometric_model_ensemble(unsigned i);

      //! Conformations ensemble. (use only if one input file was provided) (const).
      inline const Molecular_geometric_model_ensemble& get_geometric_model_ensemble(void)const;

      //! onformations ensemble. (use only if one input file was provided).
      inline Molecular_geometric_model_ensemble& get_geometric_model_ensemble(void);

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

      inline std::string get_output_prefix_from_pdb(const std::string& file_name)const;

      inline std::string get_output_prefix_from_points(const std::string& file_name)const;

      inline bool check_options(const std::string& file_name, std::string& message)const;

      inline std::pair<ConformationType, bool> load_conformation_from_pdb(const std::string& pdb_file_name, ConformationBuilder& builder)const;

      template <class InputIterator>
      inline bool load_ensemble_from_pdb(InputIterator begin, InputIterator end);

      inline bool load_ensemble_from_pdb(const std::string& file_name);

      inline bool load_ensemble_from_points(const std::string& file_name);

#ifdef SBL_WITH_GROMACS
      inline bool load_ensemble_from_xtc(const std::string& file_name);
#endif
      
      inline void statistics(std::ostream& out);

      //! @}

    };//end class T_Conformations_file_loader

    //Implementation

    template <class ConformationType, class ConformationBuilder, class ESBTLMolecularSystem, class PDBLineFormat>
    struct T_Conformations_file_loader<ConformationType, ConformationBuilder, ESBTLMolecularSystem, PDBLineFormat>::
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

      // Operator returning a bool stating whether the atom will be embeded -- depending on its nature
      // and the options passed to the loader
      template <class Atom>
      inline  bool operator()(const Atom& atom)const
      {
          // (TOD) Bug correction: 
          //The particle is checked for being a heteroatom and hydrogen and embedded only if both are authorized
          if(!this->m_loaded_chains.empty())
            if(this->m_loaded_chains.find_first_of(ESBTL::get_chain_identifier(atom)) == std::string::npos)
              return false;
          else if(atom.first.is_hetatm()){
              if(ESBTL::is_hydrogen(atom))
                  return this->m_load_hydrogen && this->m_load_heteroatom;
              return this->m_load_heteroatom;

          }
          else if(ESBTL::is_hydrogen(atom))
          return this->m_load_hydrogen;
          else if(ESBTL::is_water(atom))
            return this->m_load_water;

	return true;
      }
    };//end struct Is_loaded_atom

    template <class ConformationType, class ESBTLMolecularSystem, class PDBLineSelector, class PDBLineFormat>
    std::vector<std::string> T_Conformations_file_loader<ConformationType, ESBTLMolecularSystem, PDBLineSelector, PDBLineFormat>::s_pdb_file_names;

    template <class ConformationType, class ESBTLMolecularSystem, class PDBLineSelector, class PDBLineFormat>
    std::vector<std::string> T_Conformations_file_loader<ConformationType, ESBTLMolecularSystem, PDBLineSelector, PDBLineFormat>::s_points_file_names;

#ifdef SBL_WITH_GROMACS
    template <class ConformationType, class ESBTLMolecularSystem, class PDBLineSelector, class PDBLineFormat>
    std::vector<std::string> T_Conformations_file_loader<ConformationType, ESBTLMolecularSystem, PDBLineSelector, PDBLineFormat>::s_xtc_file_names;
#endif
    
    template <class ConformationType, class ESBTLMolecularSystem, class PDBLineSelector, class PDBLineFormat>
    bool T_Conformations_file_loader<ConformationType, ESBTLMolecularSystem, PDBLineSelector, PDBLineFormat>::s_load_water = false;

    template <class ConformationType, class ESBTLMolecularSystem, class PDBLineSelector, class PDBLineFormat>
    bool T_Conformations_file_loader<ConformationType, ESBTLMolecularSystem, PDBLineSelector, PDBLineFormat>::s_load_hetatms = false;

    template <class ConformationType, class ESBTLMolecularSystem, class PDBLineSelector, class PDBLineFormat>
    bool T_Conformations_file_loader<ConformationType, ESBTLMolecularSystem, PDBLineSelector, PDBLineFormat>::s_load_hydrogens = false;

    template <class ConformationType, class ESBTLMolecularSystem, class PDBLineSelector, class PDBLineFormat>
    char T_Conformations_file_loader<ConformationType, ESBTLMolecularSystem, PDBLineSelector, PDBLineFormat>::s_alternate_selected = ' ';

    template <class ConformationType, class ESBTLMolecularSystem, class PDBLineSelector, class PDBLineFormat>
    unsigned T_Conformations_file_loader<ConformationType, ESBTLMolecularSystem, PDBLineSelector, PDBLineFormat>::s_occupancy_mode = 1;

    template <class ConformationType, class ESBTLMolecularSystem, class PDBLineSelector, class PDBLineFormat>
    double T_Conformations_file_loader<ConformationType, ESBTLMolecularSystem, PDBLineSelector, PDBLineFormat>::s_water_B_factor_limit = 80;

    template <class ConformationType, class ESBTLMolecularSystem, class PDBLineSelector, class PDBLineFormat>
    unsigned T_Conformations_file_loader<ConformationType, ESBTLMolecularSystem, PDBLineSelector, PDBLineFormat>::s_model_number = 1;

    template <class ConformationType, class ESBTLMolecularSystem, class PDBLineSelector, class PDBLineFormat>
    std::string T_Conformations_file_loader<ConformationType, ESBTLMolecularSystem, PDBLineSelector, PDBLineFormat>::s_loaded_chains = "";

    template <class ConformationType, class ESBTLMolecularSystem, class PDBLineSelector, class PDBLineFormat>
    bool T_Conformations_file_loader<ConformationType, ESBTLMolecularSystem, PDBLineSelector, PDBLineFormat>::s_pdb_to_points = false;

    template <class ConformationType, class ESBTLMolecularSystem, class PDBLineSelector, class PDBLineFormat>
    T_Conformations_file_loader<ConformationType, ESBTLMolecularSystem, PDBLineSelector, PDBLineFormat>::
    T_Conformations_file_loader(void)
      : Base()
    {
    }

    template <class ConformationType, class ESBTLMolecularSystem, class PDBLineSelector, class PDBLineFormat>
    boost::program_options::options_description
    T_Conformations_file_loader<ConformationType, ESBTLMolecularSystem, PDBLineSelector, PDBLineFormat>::
    add_options(void)const
    {
      boost::program_options::options_description options("Conformations loader");
      options.add_options()
	("pdb-files",
	 boost::program_options::value<std::vector<std::string> >(&Self::s_pdb_file_names), 
	 "File listing the PDB files of one ensemble.")
	("points-file",
	 boost::program_options::value<std::vector<std::string> >(&Self::s_points_file_names), 
	 "File listing the conformations in Point_d format.")
	
#ifdef SBL_WITH_GROMACS
	("xtc-file",
	 boost::program_options::value<std::vector<std::string> >(&Self::s_xtc_file_names), 
	 "File listing the conformations in xtc format (see Gromacs).")
#endif
	
	("water,w", 
	 boost::program_options::bool_switch(&Self::s_load_water)->implicit_value(true)->default_value(false), 
	 "Load water molecules (default is false).")

	("hetatoms",
	 boost::program_options::bool_switch(&Self::s_load_hetatms)->implicit_value(true)->default_value(false),
	 "Load hetero-atoms (default is false).")

	("hydrogens", 
	 boost::program_options::bool_switch(&Self::s_load_hydrogens)->implicit_value(true)->default_value(false),
	 "Load hydrogens (default is false).")

	("alternate,a",
	 boost::program_options::value<char>(&Self::s_alternate_selected)->default_value(' '),
	 "Alternate coordinates: alternative to be used (char).")

	("occupancy-policy,p", 
	 boost::program_options::value<unsigned>(&Self::s_occupancy_mode)->default_value(1), 
	 "Selection policy for atoms with occupancy not equal to 1.\nAllowed values are:\n -p 1 (all, default) \n -p 2 (forbbiden)\n -p 3 (none)\n -p 4 (max)\n -p 5 (min)\n")

	("B-factor-limit,B",
	 boost::program_options::value<double>(&Self::s_water_B_factor_limit)->default_value(80),
	 "Threshold for temperature factors (default max value is 80).")

	("model-number,m", 
	 boost::program_options::value<unsigned>(&Self::s_model_number)->default_value(1), 
	 "ID of the model to be loaded from the PDB file (default is 1).")
	
	("load-chains", 
	 boost::program_options::value<std::string>(&Self::s_loaded_chains)->default_value(""), 
	 "Subset of chains to be loaded.")
	
	("save-ensembles", 
	 boost::program_options::bool_switch(&Self::s_pdb_to_points)->implicit_value(true)->default_value(false), 
	 "Save each loaded ensemble in Point_d format in a plain text file.");

      return options;
    }


    template <class ConformationType, class ConformationBuilder, class ESBTLMolecularSystem, class PDBLineFormat>
    void
    T_Conformations_file_loader<ConformationType, ConformationBuilder, ESBTLMolecularSystem, PDBLineFormat>::
    add_input_pdb_file_name(const std::string& file_name)
    {
      Self::s_pdb_file_names.push_back(file_name);
    }
    
    template <class ConformationType, class ConformationBuilder, class ESBTLMolecularSystem, class PDBLineFormat>
    void
    T_Conformations_file_loader<ConformationType, ConformationBuilder, ESBTLMolecularSystem, PDBLineFormat>::
    add_input_points_file_name(const std::string& file_name)
    {
      Self::s_points_file_names.push_back(file_name);
    }

    template <class ConformationType, class ConformationBuilder, class ESBTLMolecularSystem, class PDBLineFormat>
    unsigned
    T_Conformations_file_loader<ConformationType, ConformationBuilder, ESBTLMolecularSystem, PDBLineFormat>::
    get_model_number(void)const
    {
      return Self::s_model_number;
    }

    template <class ConformationType, class ConformationBuilder, class ESBTLMolecularSystem, class PDBLineFormat>
    void
    T_Conformations_file_loader<ConformationType, ConformationBuilder, ESBTLMolecularSystem, PDBLineFormat>::
    set_model_number(unsigned i)
    {
      Self::s_model_number = i;
    }

    template <class ConformationType, class ConformationBuilder, class ESBTLMolecularSystem, class PDBLineFormat>
    bool
    T_Conformations_file_loader<ConformationType, ConformationBuilder, ESBTLMolecularSystem, PDBLineFormat>::
    is_loaded_water(void)const
    {
      return Self::s_load_water;
    }

    template <class ConformationType, class ConformationBuilder, class ESBTLMolecularSystem, class PDBLineFormat>
    void
    T_Conformations_file_loader<ConformationType, ConformationBuilder, ESBTLMolecularSystem, PDBLineFormat>::
    set_occupancy_policy(unsigned policy)
    {
      Self::s_occupancy_mode = policy;
    }

    template <class ConformationType, class ConformationBuilder, class ESBTLMolecularSystem, class PDBLineFormat>
    void
    T_Conformations_file_loader<ConformationType, ConformationBuilder, ESBTLMolecularSystem, PDBLineFormat>::
    set_loaded_water(bool b)
    {
      Self::s_load_water = b;
    }

    template <class ConformationType, class ConformationBuilder, class ESBTLMolecularSystem, class PDBLineFormat>
    bool
    T_Conformations_file_loader<ConformationType, ConformationBuilder, ESBTLMolecularSystem, PDBLineFormat>::
    is_loaded_hydrogen(void)const
    {
      return Self::s_load_hydrogens;
    }

    template <class ConformationType, class ConformationBuilder, class ESBTLMolecularSystem, class PDBLineFormat>
    void
    T_Conformations_file_loader<ConformationType, ConformationBuilder, ESBTLMolecularSystem, PDBLineFormat>::
    set_loaded_hydrogen(bool b)
    {
      Self::s_load_hydrogens = b;
    }

    template <class ConformationType, class ConformationBuilder, class ESBTLMolecularSystem, class PDBLineFormat>
    void
    T_Conformations_file_loader<ConformationType, ConformationBuilder, ESBTLMolecularSystem, PDBLineFormat>::
    set_loaded_chains(const std::string& loaded_chains)
    {
      Self::s_loaded_chains = loaded_chains;
    }

    template <class ConformationType, class ConformationBuilder, class ESBTLMolecularSystem, class PDBLineFormat>
    unsigned
    T_Conformations_file_loader<ConformationType, ConformationBuilder, ESBTLMolecularSystem, PDBLineFormat>::
    get_number_of_loaded_geometric_model_ensembles(void)const
    {
      return this->m_ensembles.size();
    }

    template <class ConformationType, class ConformationBuilder, class ESBTLMolecularSystem, class PDBLineFormat>
    const typename T_Conformations_file_loader<ConformationType, ConformationBuilder, ESBTLMolecularSystem, PDBLineFormat>::Molecular_geometric_model_ensemble&
    T_Conformations_file_loader<ConformationType, ConformationBuilder, ESBTLMolecularSystem, PDBLineFormat>::
    get_geometric_model_ensemble(unsigned i)const
    {
      assert(i < this->get_number_of_loaded_geometric_model_ensembles());
      return this->m_ensembles[i];
    }

    template <class ConformationType, class ConformationBuilder, class ESBTLMolecularSystem, class PDBLineFormat>
    typename T_Conformations_file_loader<ConformationType, ConformationBuilder, ESBTLMolecularSystem, PDBLineFormat>::Molecular_geometric_model_ensemble&
    T_Conformations_file_loader<ConformationType, ConformationBuilder, ESBTLMolecularSystem, PDBLineFormat>::
    get_geometric_model_ensemble(unsigned i)
    {
      assert(i < this->get_number_of_loaded_geometric_model_ensembles());
      return this->m_ensembles[i];
    }

    template <class ConformationType, class ConformationBuilder, class ESBTLMolecularSystem, class PDBLineFormat>
    const typename T_Conformations_file_loader<ConformationType, ConformationBuilder, ESBTLMolecularSystem, PDBLineFormat>::Molecular_geometric_model_ensemble&
    T_Conformations_file_loader<ConformationType, ConformationBuilder, ESBTLMolecularSystem, PDBLineFormat>::
    get_geometric_model_ensemble(void)const
    {
      assert(this->get_number_of_loaded_geometric_model_ensembles() == 1);
      return this->m_ensembles.front();
    }

    template <class ConformationType, class ConformationBuilder, class ESBTLMolecularSystem, class PDBLineFormat>
    typename T_Conformations_file_loader<ConformationType, ConformationBuilder, ESBTLMolecularSystem, PDBLineFormat>::Molecular_geometric_model_ensemble&
    T_Conformations_file_loader<ConformationType, ConformationBuilder, ESBTLMolecularSystem, PDBLineFormat>::
    get_geometric_model_ensemble(void)
    {
      assert(this->get_number_of_loaded_geometric_model_ensembles() == 1);
      return this->m_ensembles.front();
    }

    template <class ConformationType, class ConformationBuilder, class ESBTLMolecularSystem, class PDBLineFormat>
    std::string
    T_Conformations_file_loader<ConformationType, ConformationBuilder, ESBTLMolecularSystem, PDBLineFormat>::
    get_output_prefix_from_pdb(const std::string& file_name)const
    {
      boost::filesystem::path path(file_name);
      std::ostringstream prefix_oss;
      prefix_oss << "_pdb_files_"  << path.stem().string() << "_";
      return prefix_oss.str();
    }


    template <class ConformationType, class ConformationBuilder, class ESBTLMolecularSystem, class PDBLineFormat>
    std::string
    T_Conformations_file_loader<ConformationType, ConformationBuilder, ESBTLMolecularSystem, PDBLineFormat>::
    get_output_prefix_from_points(const std::string& file_name)const
    {
      boost::filesystem::path path(file_name);
      std::ostringstream prefix_oss;
      prefix_oss << "_points_file_"  << path.stem().string() << "_";
      return prefix_oss.str();
    }

    template <class ConformationType, class ConformationBuilder, class ESBTLMolecularSystem, class PDBLineFormat>
    std::string
    T_Conformations_file_loader<ConformationType, ConformationBuilder, ESBTLMolecularSystem, PDBLineFormat>::
    get_output_prefix(void)const
    {
      std::ostringstream prefix_oss;
      for(unsigned i = 0; i < Self::s_pdb_file_names.size(); i++)
	prefix_oss << this->get_output_prefix_from_pdb(Self::s_pdb_file_names[i]);
      for(unsigned i = 0; i < Self::s_points_file_names.size(); i++)
	prefix_oss << this->get_output_prefix_from_points(Self::s_points_file_names[i]);
	      
      if(Self::s_load_water)
	prefix_oss << "_w_";
      if(Self::s_load_hetatms)
	prefix_oss << "_hetatms_";
      if(Self::s_load_hydrogens)
	prefix_oss << "_hydrogens_";
      if(Self::s_alternate_selected != ' ')
	prefix_oss << "_a_" << Self::s_alternate_selected << "_";
      if(Self::s_occupancy_mode > 1)
	prefix_oss << "_p_" << Self::s_occupancy_mode << "_";
      if(Self::s_water_B_factor_limit != 80)
	prefix_oss << "_B_" << Self::s_water_B_factor_limit << "_";

      return prefix_oss.str();
    }

    template <class ConformationType, class ConformationBuilder, class ESBTLMolecularSystem, class PDBLineFormat>
    std::string
    T_Conformations_file_loader<ConformationType, ConformationBuilder, ESBTLMolecularSystem, PDBLineFormat>::
    get_name(void)const
    {
      return "SBL::Models::T_Conformations_file_loader";
    }

    template <class ConformationType, class ConformationBuilder, class ESBTLMolecularSystem, class PDBLineFormat>
    bool
    T_Conformations_file_loader<ConformationType, ConformationBuilder, ESBTLMolecularSystem, PDBLineFormat>::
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

      return true;
    }

    template <class ConformationType, class ConformationBuilder, class ESBTLMolecularSystem, class PDBLineFormat>
    bool
    T_Conformations_file_loader<ConformationType, ConformationBuilder, ESBTLMolecularSystem, PDBLineFormat>::
    check_options(std::string& message)const
    {
      for(unsigned i = 0; i < Self::s_pdb_file_names.size(); i++)
	if(!this->check_options(Self::s_pdb_file_names[i], message))
	  return false;
      for(unsigned i = 0; i < Self::s_points_file_names.size(); i++)
	if(!this->check_options(Self::s_points_file_names[i], message))
	  return false;
      
#ifdef SBL_WITH_GROMACS
      for(unsigned i = 0; i < Self::s_xtc_file_names.size(); i++)
	if(!this->check_options(Self::s_xtc_file_names[i], message))
	  return false;
#endif
      
      std::ostringstream oss;
      oss << "Error: ";

      if(Self::s_occupancy_mode > 5)
	{
	  oss << " You have to specify a valid occupancy mode.";
	  message = oss.str();
	  return false;
	}

      if(Self::s_water_B_factor_limit <= 0)
	{
	  oss << " You have to specify a positive temperature factor.";
	  message = oss.str();
	  return false;
	}
  
      return true;
    }

    template <class ConformationType, class ConformationBuilder, class ESBTLMolecularSystem, class PDBLineFormat>
    std::pair<ConformationType, bool>
    T_Conformations_file_loader<ConformationType, ConformationBuilder, ESBTLMolecularSystem, PDBLineFormat>::
    load_conformation_from_pdb(const std::string& pdb_file_name, ConformationBuilder& builder)const
    {
      std::vector<ESBTLMolecularSystem> systems;
      PDB_line_selector_one_system selector(Is_loaded_atom(Self::s_load_water, Self::s_load_hydrogens, Self::s_load_hetatms, Self::s_loaded_chains));
      All_atom_system_builder system_builder(systems, selector.max_nb_systems());
      ESBTL::Line_reader_with_info<PDBLineFormat, PDB_line_selector_one_system, All_atom_system_builder> reader(selector,system_builder);
      bool reading_ok = false;
      switch((Occ_pol)Self::s_occupancy_mode)
	{
	case OP_FORBIDDEN: 
	  reading_ok = reader.template read<ESBTL::ASCII>(pdb_file_name,
							  No_occupancy_policy(),
							  Self::s_alternate_selected);
	  break;
	case OP_ALL:
	  reading_ok = reader.template read<ESBTL::ASCII>(pdb_file_name,
							  Accept_all_occupancy_policy(),
							  Self::s_alternate_selected);
	  break;      
	case OP_NONE:
	  reading_ok = reader.template read<ESBTL::ASCII>(pdb_file_name,
							  Accept_none_occupancy_policy(),
							  Self::s_alternate_selected);
	  break;
	case OP_MAX:
	  reading_ok = reader.template read<ESBTL::ASCII>(pdb_file_name,
							  Max_occupancy_policy(),
							  Self::s_alternate_selected);
	  break;
	case OP_MIN:
	  reading_ok = reader.template read<ESBTL::ASCII>(pdb_file_name,
							  Min_occupancy_policy(),
							  Self::s_alternate_selected);
	  break;
	case OP_LIST:
	  reading_ok = false;
	  break;
	}

      if(reading_ok)
	{
	  std::vector<FT> coordinates;
	  for(typename ESBTLMolecularSystem::Model::Atoms_iterator it = systems[0].get_model(Self::s_model_number).atoms_begin();
	      it != systems[0].get_model(Self::s_model_number).atoms_end(); it++)
	    {
	      coordinates.push_back((*it).x());
	      coordinates.push_back((*it).y());
	      coordinates.push_back((*it).z());
	    }
	  
	  return std::make_pair(builder(coordinates.size(), coordinates.begin(), coordinates.end()), true);
	}
      else
	return std::make_pair(Molecular_geometric_model(), false);
    }

    template <class ConformationType, class ConformationBuilder, class ESBTLMolecularSystem, class PDBLineFormat>
    size_t
    T_Conformations_file_loader<ConformationType, ConformationBuilder, ESBTLMolecularSystem, PDBLineFormat>::
    get_number_of_models(const std::string& pdb_file_name)const
    {
      std::vector<ESBTLMolecularSystem> systems;
      PDB_line_selector_one_system selector(Is_loaded_atom(Self::s_load_water, Self::s_load_hydrogens, Self::s_load_hetatms, Self::s_loaded_chains));
      All_atom_system_builder system_builder(systems, selector.max_nb_systems());
      ESBTL::Line_reader_with_info<PDBLineFormat, PDB_line_selector_one_system, All_atom_system_builder> reader(selector,system_builder);
      bool reading_ok = false;
      switch((Occ_pol)Self::s_occupancy_mode)
        {
        case OP_FORBIDDEN:
          reading_ok = reader.template read<ESBTL::ASCII>(pdb_file_name,
                                                          No_occupancy_policy(),
                                                          Self::s_alternate_selected);
          break;
        case OP_ALL:
          reading_ok = reader.template read<ESBTL::ASCII>(pdb_file_name,
                                                          Accept_all_occupancy_policy(),
                                                          Self::s_alternate_selected);
          break;
        case OP_NONE:
          reading_ok = reader.template read<ESBTL::ASCII>(pdb_file_name,
                                                          Accept_none_occupancy_policy(),
                                                          Self::s_alternate_selected);
          break;
        case OP_MAX:
          reading_ok = reader.template read<ESBTL::ASCII>(pdb_file_name,
                                                          Max_occupancy_policy(),
                                                          Self::s_alternate_selected);
          break;
        case OP_MIN:
          reading_ok = reader.template read<ESBTL::ASCII>(pdb_file_name,
                                                          Min_occupancy_policy(),
                                                          Self::s_alternate_selected);
          break;
        case OP_LIST:
          reading_ok = false;
          break;
        }

      if(reading_ok)
        {
          return systems[0].number_of_models();
        }
      else
        return 0;
    }

    template <class ConformationType, class ConformationBuilder, class ESBTLMolecularSystem, class PDBLineFormat>
    size_t
    T_Conformations_file_loader<ConformationType, ConformationBuilder, ESBTLMolecularSystem, PDBLineFormat>::
    get_number_of_models()const
    {
      assert(Self::s_pdb_file_names.size()==1);
      boost::regex reg("(.*\\.pdb)");
      assert(boost::regex_search(Self::s_pdb_file_names[0], reg));
      std::string pdb_file_name=Self::s_pdb_file_names[0];
      std::vector<ESBTLMolecularSystem> systems;
      PDB_line_selector_one_system selector(Is_loaded_atom(Self::s_load_water, Self::s_load_hydrogens, Self::s_load_hetatms, Self::s_loaded_chains));
      All_atom_system_builder system_builder(systems, selector.max_nb_systems());
      ESBTL::Line_reader_with_info<PDBLineFormat, PDB_line_selector_one_system, All_atom_system_builder> reader(selector,system_builder);
      bool reading_ok = false;
      switch((Occ_pol)Self::s_occupancy_mode)
        {
        case OP_FORBIDDEN:
          reading_ok = reader.template read<ESBTL::ASCII>(pdb_file_name,
                                                          No_occupancy_policy(),
                                                          Self::s_alternate_selected);
          break;
        case OP_ALL:
          reading_ok = reader.template read<ESBTL::ASCII>(pdb_file_name,
                                                          Accept_all_occupancy_policy(),
                                                          Self::s_alternate_selected);
          break;
        case OP_NONE:
          reading_ok = reader.template read<ESBTL::ASCII>(pdb_file_name,
                                                          Accept_none_occupancy_policy(),
                                                          Self::s_alternate_selected);
          break;
        case OP_MAX:
          reading_ok = reader.template read<ESBTL::ASCII>(pdb_file_name,
                                                          Max_occupancy_policy(),
                                                          Self::s_alternate_selected);
          break;
        case OP_MIN:
          reading_ok = reader.template read<ESBTL::ASCII>(pdb_file_name,
                                                          Min_occupancy_policy(),
                                                          Self::s_alternate_selected);
          break;
        case OP_LIST:
          reading_ok = false;
          break;
        }

      if(reading_ok)
        {
          return systems[0].number_of_models();
        }
      else
        return 0;
    }

    template <class ConformationType, class ConformationBuilder, class ESBTLMolecularSystem, class PDBLineFormat>
    template <class InputIterator>
    bool
    T_Conformations_file_loader<ConformationType, ConformationBuilder, ESBTLMolecularSystem, PDBLineFormat>::
    load_ensemble_from_pdb(InputIterator begin, InputIterator end)
    {
      this->m_ensembles.push_back(Molecular_geometric_model_ensemble());
      this->m_builders.push_back(ConformationBuilder());
      for(InputIterator it = begin; it != end; it++)
	{
	  std::pair<Molecular_geometric_model, bool> pair = this->load_conformation_from_pdb(*it, this->m_builders.back());
	  if(!pair.second)
	    return false;
	  this->m_ensembles.back().push_back(pair.first);
	}
      return true;
    }

    template <class ConformationType, class ConformationBuilder, class ESBTLMolecularSystem, class PDBLineFormat>
    bool
    T_Conformations_file_loader<ConformationType, ConformationBuilder, ESBTLMolecularSystem, PDBLineFormat>::
    load_ensemble_from_pdb(const std::string& file_name)
    {
      boost::regex reg("(.*\\.pdb)");
      std::list<std::string> pdb_file_names;
          if(boost::regex_search(file_name, reg))
	{
	  pdb_file_names.push_back(file_name);
	}
	  else
	{
      bool reading_ok = true;
      std::ifstream in(file_name.c_str());
      while(!in.eof() && reading_ok)
	{
	  std::string pdb_file_name;
	  in >> pdb_file_name;
	  if(in.eof())
	    continue;
	  pdb_file_names.push_back(pdb_file_name);
	}
      in.close();
        }
      return this->load_ensemble_from_pdb(pdb_file_names.begin(), pdb_file_names.end());
    }

    template <class ConformationType, class ConformationBuilder, class ESBTLMolecularSystem, class PDBLineFormat>
    bool
    T_Conformations_file_loader<ConformationType, ConformationBuilder, ESBTLMolecularSystem, PDBLineFormat>::
    load_ensemble_from_points(const std::string& file_name)
    {
      this->m_ensembles.push_back(Molecular_geometric_model_ensemble());
      std::ifstream in(file_name.c_str());
      this->m_builders.push_back(ConformationBuilder());
      while(!in.eof())
	{
	  Molecular_geometric_model p;
	  try
	    {
	      //waiting that a better solution is implemented for checking a line format
	      std::string line;
	      std::getline(in, line);
	      if(line.size() < 2)
		continue;
	      std::istringstream iss(line);
	      iss >> p;
	      this->m_ensembles.back().push_back(this->m_builders.back()(SBL::Models::T_Conformation_traits<ConformationType>::dimension(p),
									 SBL::Models::T_Conformation_traits<ConformationType>::begin(p),
									 SBL::Models::T_Conformation_traits<ConformationType>::end(p)));
	    }
	  catch(std::exception e)
	    {
	      return false;
	    }
	}

      return true;
    }

#ifdef SBL_WITH_GROMACS
    template <class ConformationType, class ConformationBuilder, class ESBTLMolecularSystem, class PDBLineFormat>
    bool
    T_Conformations_file_loader<ConformationType, ConformationBuilder, ESBTLMolecularSystem, PDBLineFormat>::
    load_ensemble_from_xtc(const std::string& file_name)
    {
      this->m_builders.push_back(ConformationBuilder());
      this->m_ensembles.push_back(Molecular_geometric_model_ensemble());
      t_fileio * in = open_xtc(file_name.c_str(), "r");
      int natoms;
      int64_t step;
      float time;
      matrix box;
      rvec* x;
      float prec;
      gmx_bool bOK;
      read_first_xtc(in, &natoms, &step, &time, box, &x, &prec, &bOK);
      while(read_next_xtc(in, natoms, &step, &time, box, x, &prec, &bOK))
	{
	  try
	    {
	      std::vector<FT> coordinates;
	      for(int i = 0; i < natoms; i++)
		{
		  coordinates.push_back(x[i][0]);
		  coordinates.push_back(x[i][1]);
		  coordinates.push_back(x[i][2]);
		}
	      this->m_ensembles.back().push_back(this->m_builders.back()(coordinates.size(),
									 coordinates.begin(),
									 coordinates.end()));
	    }
	  catch(std::exception e)
	    {
	      return false;
	    }
	}
      close_xtc(in);

      return true;
    }
#endif

    template <class ConformationType, class ConformationBuilder, class ESBTLMolecularSystem, class PDBLineFormat>
    void
    T_Conformations_file_loader<ConformationType, ConformationBuilder, ESBTLMolecularSystem, PDBLineFormat>::
    save_ensembles(void)
    {
      for(unsigned i = 0; i < this->get_number_of_loaded_geometric_model_ensembles(); i++)
	{
	  std::ostringstream oss;
	  oss << "ensemble_" << this->get_output_prefix() << "__" << i << ".txt";
	  std::ofstream out(oss.str().c_str());
	  for(unsigned j = 0; j < this->get_geometric_model_ensemble(i).size(); j++)
	    out << this->get_geometric_model_ensemble(i)[j] << std::endl;
	  out.close();
	}
    }

    template <class ConformationType, class ConformationBuilder, class ESBTLMolecularSystem, class PDBLineFormat>
    bool
    T_Conformations_file_loader<ConformationType, ConformationBuilder, ESBTLMolecularSystem, PDBLineFormat>::
    load(unsigned verbose, std::ostream& out)
    {
      std::string message;
      if(!this->check_options(message))
	{
	  std::cerr << message << std::endl;
	  return false;
	}
      for(unsigned i = 0; i < Self::s_pdb_file_names.size(); i++)
	if(!this->load_ensemble_from_pdb(Self::s_pdb_file_names[i]))
	  {
	    std::cerr << "Problem while parsing file " << Self::s_pdb_file_names[i] << std::endl;
	    return false;
	  }
      for(unsigned i = 0; i < Self::s_points_file_names.size(); i++)
	if(!this->load_ensemble_from_points(Self::s_points_file_names[i]))
	  {
	    std::cerr << "Problem while parsing file " << Self::s_points_file_names[i] << std::endl;
	    return false;
	  }
#ifdef SBL_WITH_GROMACS
      for(unsigned i = 0; i < Self::s_xtc_file_names.size(); i++)
	if(!this->load_ensemble_from_xtc(Self::s_xtc_file_names[i]))
	  {
	    std::cerr << "Problem while parsing file " << Self::s_xtc_file_names[i] << std::endl;
	    return false;
	  }
#endif
      if(verbose)
	{
	  out << "Conformations File Loader statistics: " << std::endl;
	  this->statistics(out);
	}
      
      if(Self::s_pdb_to_points)
	{
	  if(verbose)
	    out << "Save loaded ensembles as plain text file listing Point_d..." << std::endl;
	  this->save_ensembles();
	}
      return true;
    }

    template <class ConformationType, class ConformationBuilder, class ESBTLMolecularSystem, class PDBLineFormat>
    void
    T_Conformations_file_loader<ConformationType, ConformationBuilder, ESBTLMolecularSystem, PDBLineFormat>::
    statistics(std::ostream& out)
    {
      out << "Number of loaded conformations ensembles: " << this->get_number_of_loaded_geometric_model_ensembles() << std::endl;
      out << "Details for each ensemble:" << std::endl;

      for(unsigned i = 0; i < this->get_number_of_loaded_geometric_model_ensembles(); i++)
	{
	  out << "-- ensemble " << (i+1) << ":" << std::endl;
      	  out << "-- -- Dimension: " << SBL::Models::T_Conformation_traits<ConformationType>::dimension(this->get_geometric_model_ensemble(i).front()) << std::endl;
      	  out << "-- -- Number of conformations: " << this->get_geometric_model_ensemble(i).size() << std::endl;
	}

    }

  }//end namespace Models

}//end namespace SBL

#endif
