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
#ifndef _SBL_MODELS_PDB_FILE_LOADER_HPP_
#define _SBL_MODELS_PDB_FILE_LOADER_HPP_

/** \file PDB_file_loader.hpp
   \brief Loader for one or more PDB files, even listed in a file.
   \author Frederic Cazals and Tom Dreyfus
   \details 
   <b>Namespace</b>: None\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :

   \li ESBTL
*/

#ifndef _SBL_MODULE_LOADER_BASE_HPP_
#include <SBL/Modules/Loader_base.hpp>
#endif

#ifndef _BOOST_FILESYSTEM_HPP_
#define _BOOST_FILESYSTEM_HPP_
#include <boost/filesystem.hpp>
#endif

#ifndef _STL_ASSERT_
#define _STL_ASSERT_
#include <assert.h>
#endif

#ifndef _STL_VECTOR_
#define _STL_VECTOR_
#include <vector>
#endif

#ifndef _ESBTL_DEFAULT_H_
#define _ESBTL_DEFAULT_H_
#include <ESBTL/default.h>
#endif

#ifndef _ESBTL_CGAL_EPIC_KERNEL_WITH_ATOM_H_
#define _ESBTL_CGAL_EPIC_KERNEL_WITH_ATOM_H_
#include <ESBTL/CGAL/EPIC_kernel_with_atom.h>
#endif

#ifndef _ESBTL_LINE_READER_WITH_INFO_H_
#define _ESBTL_LINE_READER_WITH_INFO_H_
#include <ESBTL/line_reader_with_info.h>
#endif

#ifndef _ESBTL_CGAL_EPIC_KERNEL_WITH_ATOM_H_
#define _ESBTL_CGAL_EPIC_KERNEL_WITH_ATOM_H_
#include <ESBTL/CGAL/EPIC_kernel_with_atom.h>
#endif

namespace SBL
{

  namespace Models
  {

    //List of classes
    template <class ESBTLMolecularSystem, class PDBLineSelector, class PDBLineFormat>
    class T_PDB_file_loader;

    /**
       \sbl_add_loader{FileLoader, T_PDB_file_loader,
       Loader for one or more PDB files\, even listed in a file.,

       \details The different options are:

       \li Load of one\, n or a list of PDB files\,

       \li Possibility to discard or not the hydrogen atoms (discarded by default) are discarded\, see
       \sbl_ref{def-atomic-radii\, atomic group radii}.

       \li Possibility to select atoms following their occupancy
       factor. By default\, the atoms are loaded regardless their
       occupancy factor.

       \li In case of alternates\, the first occurrence is the one selected. 

       \li if several models of the structure coexist\, which one do we consider.

       \li the radii of atoms (e.g: the radii of atoms\, the radius
       of the water probe\, if any) 

       \tparam ESBTLMolecularSystem Representation of a molecular system in ESBTL (default is ESBTL::Default_system)

       \tparam PDBLineSelector Predicate for selecting in which system an atom will be included (default is ESBTL::PDB_line_selector_chain)

       \tparam PDBLineFormat Format of a line in a PDB file\, determining wether a field of a line is mandatory or not (default is ESBTL::PDB::Line_format<>)
       }
    */
    template <class ESBTLMolecularSystem = ESBTL::Molecular_system<ESBTL::Default_system_items, ESBTL::CGAL::EPIC_kernel_with_atom::Point_3>, 
	      class PDBLineSelector = ESBTL::PDB_line_selector_chain, 
	      class PDBLineFormat = ESBTL::PDB::Line_format<> >
    class T_PDB_file_loader : public SBL::Modules::Loader_base
    {

      //Types

    public:
  
      typedef T_PDB_file_loader<ESBTLMolecularSystem, PDBLineSelector, PDBLineFormat>  Self;

      typedef SBL::Modules::Loader_base                                                Base;

      typedef ESBTLMolecularSystem                                                     ESBTL_molecular_system;

      //! \name Other Types
      //! @{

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

      //! \cond INTERNAL_PUBLIC_METHODS

      struct Is_loaded_atom;

      //! \endcond

      //! Selector checking wheter an atom has to be included in a ESBTL molecular system or not.
      typedef ESBTL::Generic_line_selector<Is_loaded_atom>            PDB_line_selector_one_system;

      //! @}
      //! \name Attributes
      //! @{

    private:

      // //! Atomic Group Radii file defining new radii for the atoms.
      // std::string                                 m_atomic_group_radii_filename;

      //! List of systems for each loaded PDB file.
      std::vector<std::vector<ESBTLMolecularSystem>*> m_systems;

      //! List of discarded atoms for each loaded PDB file.
      std::vector<int>                                m_atm_discarded;

      //! List of discarded hetero-atoms for each loaded PDB file.
      std::vector<int>                                m_htm_discarded;

      //! List of discarded water molecules for each loaded PDB file.
      std::vector<int>                                m_hoh_discarded;

      //! List of discarded hydrogens for each loaded PDB file.
      std::vector<int>                                m_h_discarded;

      //! File listing PDB file names.
      static std::string                                 s_file_name_list;

      //! List of PDB file names.
      static std::vector<std::string>                    s_file_names;

      //! Tag checking that water molecules are loaded.
      static bool                                        s_no_load_water;

      //! Tag checking that atoms not specified for any system are loaded in a supplemental system.
      static bool                                        s_load_hetatms;

      //! Tag checking that hydrogen is loaded.
      static bool                                        s_load_hydrogens;

      //! Specification of an alternate selection.
      static char                                        s_alternate_selected;

      //! Occupancy policy mode.
      static unsigned                                    s_occupancy_mode;
  
      //! Temperature threshold for loading the atoms.
      static double                                      s_water_B_factor_limit;

      //! Radius of the water probe for Solvent Accessible Models.
      static double                                      s_radius_water;

      //! When several models are in a PDB file, select one of them.
      static unsigned                                    s_model_number;

      //! List of chains to be loaded (if empty, all of them are loaded).
      static std::vector<std::string>                    s_loaded_chains;

      //! \cond INTERNAL_PUBLIC_METHODS

      //! @}
      //! \name Constructors / Destructors
      //! @{
    
    public:

      //! Default Constructor
      inline T_PDB_file_loader(void);

      //! Deletes the systems.
      inline ~T_PDB_file_loader(void);

      //! \endcond

      //! @}
      //! \name Accessors
      //! @{
    
    public:

      //! \brief Name of the input PDB file.
      //! \pre Only one PDB file name was given.
      static inline const std::string& get_input_file_name(void);

      //! \brief Name of the ith input PDB file.
      //! \pre there are at least (i+1) loaded PDB files.
      static inline const std::string& get_input_file_name(unsigned i);

      //! \brief Add manually the name of an input PDB file.
      static inline void add_input_file_name(const std::string& file_name);

      //! Number of the model used in the PDB files.
      static inline unsigned get_model_number(void);

      //! Checks that water molecules are loaded.
      static inline bool is_loaded_water(void);

      //! Checks that hydrogen are loaded.
      static inline bool is_loaded_hydrogen(void);

      //! Radius of the water probe in the Solvent Accessible Model.
      static inline double get_radius_of_water_probe(void);

      //! Loaded chains (if only one or none were given)
      static inline std::string get_loaded_chains(void);

      //! Loaded chains (if as many as loaded PDB files)
      static inline std::string get_loaded_chains(unsigned i);

      // //! File name of the new Atomic Group Radii file.
      // static inline const std::string& get_atomic_group_radii_filename(void);

      //! Number of loaded PDB files.
      inline unsigned get_number_of_data(void)const;

      //! ith ESBTL system corresponding to the ith loaded PDb file (const).
      //! \pre there are at least (i+1) loaded PDB files.
      inline const ESBTLMolecularSystem& get_data(unsigned i)const;

      //! ith ESBTL system corresponding to the ith loaded PDb file.
      //! \pre there are at least (i+1) loaded PDB files.
      inline ESBTLMolecularSystem& get_data(unsigned i);

      //! ESBTL system containing the atoms of the loaded PDB file (const).
      //! \pre Only one PDB file name was given.
      inline const ESBTLMolecularSystem& get_data(void)const;

      //! ESBTL system containing the atoms of the loaded PDB file.
      //! \pre Only one PDB file name was given.
      inline ESBTLMolecularSystem& get_data(void);

      //! @}
      //! \name Modifiers
      //! @{
    
    public:

      //! Checks that water molecules are loaded.
      static inline void set_loaded_water(bool b);

      //! @}
      //! \name Mandatory Requirements
      //! @{
    
    public:

      //! \copydoc SBL::Modules::Loader_base::add_options
      inline boost::program_options::options_description add_options(void)const;

      //! \copydoc SBL::Modules::Loader_base::load
      inline bool load(bool verbose, std::ostream& out);

      //! \copydoc SBL::Modules::Loader_base::check_options
      inline bool check_options(std::string& message)const;

      //! \copydoc SBL::Modules::Loader_base::get_output_prefix
      inline std::string get_output_prefix(void)const;

      //! \copydoc SBL::Modules::Loader_base::get_name
      inline std::string get_name(void)const;

      //! @}
      //! \name Internal Methods
      //! @{
    
    private:

      //! Checks that the input file name is valid for this loader.
      inline bool check_options(const std::string& file_name, std::string& message)const;

      //! Constructs the output prefix of this loader for one file name.
      inline std::string get_output_prefix(const std::string& file_name)const;

      //! Builds one ESBTL system containing all loaded particles from the input PDB file.
      inline bool build(const std::string& pdb_filename, std::vector<ESBTLMolecularSystem>& systems, const std::string& loaded_chains);

      //! Builds one ESBTL system containing all loaded particles, for each input PDB file.
      inline bool build(void);

      //! Print high level statistics on the loaded PDB files.
      inline void statistics(std::ostream& out);

      //! @}

    };//end class T_PDB_file_loader

    //Implementation

    //! \cond INTERNAL_PUBLIC_METHODS

    template <class ESBTLMolecularSystem, class PDBLineSelector, class PDBLineFormat>
    struct T_PDB_file_loader<ESBTLMolecularSystem, PDBLineSelector, PDBLineFormat>::
      Is_loaded_atom
    {
      bool m_no_load_water;

      bool m_load_hydrogen;

      bool m_load_heteroatom;

      std::string m_loaded_chains;

      inline Is_loaded_atom(bool no_load_water, bool load_hydrogen, bool load_heteroatom, const std::string& loaded_chains = "")
	: m_no_load_water(no_load_water),
	  m_load_hydrogen(load_hydrogen),
	  m_load_heteroatom(load_heteroatom),
	  m_loaded_chains(loaded_chains)
      {
      }

      template <class Atom>
      inline  bool operator()(const Atom& atom)const
      {
	if(ESBTL::is_hydrogen(atom))
	  return this->m_load_hydrogen;
	else if(ESBTL::is_water(atom))
	  return !this->m_no_load_water;
	else if(atom.first.is_hetatm())
	  return this->m_load_heteroatom;
	else if(!this->m_loaded_chains.empty())
	  return this->m_loaded_chains.find_first_of(ESBTL::get_chain_identifier(atom)) != std::string::npos;

	return true;
      }
    };//end struct Is_loaded_atom

    template <class ESBTLMolecularSystem, class PDBLineSelector, class PDBLineFormat>
    std::vector<std::string> T_PDB_file_loader<ESBTLMolecularSystem, PDBLineSelector, PDBLineFormat>::s_file_names;

    template <class ESBTLMolecularSystem, class PDBLineSelector, class PDBLineFormat>
    std::string T_PDB_file_loader<ESBTLMolecularSystem, PDBLineSelector, PDBLineFormat>::s_file_name_list = "";

    template <class ESBTLMolecularSystem, class PDBLineSelector, class PDBLineFormat>
    bool T_PDB_file_loader<ESBTLMolecularSystem, PDBLineSelector, PDBLineFormat>::s_no_load_water = false;

    template <class ESBTLMolecularSystem, class PDBLineSelector, class PDBLineFormat>
    bool T_PDB_file_loader<ESBTLMolecularSystem, PDBLineSelector, PDBLineFormat>::s_load_hetatms = false;

    template <class ESBTLMolecularSystem, class PDBLineSelector, class PDBLineFormat>
    bool T_PDB_file_loader<ESBTLMolecularSystem, PDBLineSelector, PDBLineFormat>::s_load_hydrogens = false;

    template <class ESBTLMolecularSystem, class PDBLineSelector, class PDBLineFormat>
    char T_PDB_file_loader<ESBTLMolecularSystem, PDBLineSelector, PDBLineFormat>::s_alternate_selected = ' ';

    template <class ESBTLMolecularSystem, class PDBLineSelector, class PDBLineFormat>
    unsigned T_PDB_file_loader<ESBTLMolecularSystem, PDBLineSelector, PDBLineFormat>::s_occupancy_mode = 1;

    template <class ESBTLMolecularSystem, class PDBLineSelector, class PDBLineFormat>
    double T_PDB_file_loader<ESBTLMolecularSystem, PDBLineSelector, PDBLineFormat>::s_water_B_factor_limit = 80;

    template <class ESBTLMolecularSystem, class PDBLineSelector, class PDBLineFormat>
    double T_PDB_file_loader<ESBTLMolecularSystem, PDBLineSelector, PDBLineFormat>::s_radius_water = 1.4;

    template <class ESBTLMolecularSystem, class PDBLineSelector, class PDBLineFormat>
    unsigned T_PDB_file_loader<ESBTLMolecularSystem, PDBLineSelector, PDBLineFormat>::s_model_number = 1;

    template <class ESBTLMolecularSystem, class PDBLineSelector, class PDBLineFormat>
    std::vector<std::string> T_PDB_file_loader<ESBTLMolecularSystem, PDBLineSelector, PDBLineFormat>::s_loaded_chains;

    template <class ESBTLMolecularSystem, class PDBLineSelector, class PDBLineFormat>
    T_PDB_file_loader<ESBTLMolecularSystem, PDBLineSelector, PDBLineFormat>::
    T_PDB_file_loader(void)
      : Base()
    {
    }

    template <class ESBTLMolecularSystem, class PDBLineSelector, class PDBLineFormat>
    T_PDB_file_loader<ESBTLMolecularSystem, PDBLineSelector, PDBLineFormat>::
    ~T_PDB_file_loader(void)
    {
      for(unsigned i = 0; i < this->m_systems.size(); i++)
	delete this->m_systems[i];
      this->m_systems.clear();
    }

    //! \endcond

    template <class ESBTLMolecularSystem, class PDBLineSelector, class PDBLineFormat>
    unsigned
    T_PDB_file_loader<ESBTLMolecularSystem, PDBLineSelector, PDBLineFormat>::
    get_model_number(void)
    {
      return Self::s_model_number;
    }

    template <class ESBTLMolecularSystem, class PDBLineSelector, class PDBLineFormat>
    bool
    T_PDB_file_loader<ESBTLMolecularSystem, PDBLineSelector, PDBLineFormat>::
    is_loaded_water(void)
    {
      return !Self::s_no_load_water;
    }

    template <class ESBTLMolecularSystem, class PDBLineSelector, class PDBLineFormat>
    bool
    T_PDB_file_loader<ESBTLMolecularSystem, PDBLineSelector, PDBLineFormat>::
    is_loaded_hydrogen(void)
    {
      return Self::s_load_hydrogens;
    }

    template <class ESBTLMolecularSystem, class PDBLineSelector, class PDBLineFormat>
    double
    T_PDB_file_loader<ESBTLMolecularSystem, PDBLineSelector, PDBLineFormat>::
    get_radius_of_water_probe(void)
    {
      return Self::s_radius_water;
    }

    template <class ESBTLMolecularSystem, class PDBLineSelector, class PDBLineFormat>
    std::string
    T_PDB_file_loader<ESBTLMolecularSystem, PDBLineSelector, PDBLineFormat>::
    get_loaded_chains(void)
    {
      if(Self::s_loaded_chains.empty())
	return "";
      else
	return Self::s_loaded_chains[0];
    }

    template <class ESBTLMolecularSystem, class PDBLineSelector, class PDBLineFormat>
    std::string
    T_PDB_file_loader<ESBTLMolecularSystem, PDBLineSelector, PDBLineFormat>::
    get_loaded_chains(unsigned i)
    {
      assert(Self::s_loaded_chains.empty() || i < Self::s_loaded_chains.size());
      if(Self::s_loaded_chains.empty())
	return "";
      else
	return Self::s_loaded_chains[i];
    }

    // template <class ESBTLMolecularSystem, class PDBLineSelector, class PDBLineFormat>
    // const std::string&
    // T_PDB_file_loader<ESBTLMolecularSystem, PDBLineSelector, PDBLineFormat>::
    // get_atomic_group_radii_filename(void)
    // {
    //   return Self::s_atomic_group_radii_filename;
    // }

    template <class ESBTLMolecularSystem, class PDBLineSelector, class PDBLineFormat>
    const std::string&
    T_PDB_file_loader<ESBTLMolecularSystem, PDBLineSelector, PDBLineFormat>::
    get_input_file_name(void)
    {
      if(Self::s_file_name_list.compare("") != 0)
	return Self::s_file_name_list;
      else
	{
	  assert(Self::s_file_names.size() == 1);
	  return Self::s_file_names.front();
	}
    }

    template <class ESBTLMolecularSystem, class PDBLineSelector, class PDBLineFormat>
    const std::string&
    T_PDB_file_loader<ESBTLMolecularSystem, PDBLineSelector, PDBLineFormat>::
    get_input_file_name(unsigned i)
    {
      assert(i < Self::s_file_names.size());
      return Self::s_file_names[i];
    }

    template <class ESBTLMolecularSystem, class PDBLineSelector, class PDBLineFormat>
    void
    T_PDB_file_loader<ESBTLMolecularSystem, PDBLineSelector, PDBLineFormat>::
    add_input_file_name(const std::string& file_name)
    {
      Self::s_file_names.push_back(file_name);
    }

    template <class ESBTLMolecularSystem, class PDBLineSelector, class PDBLineFormat>
    unsigned
    T_PDB_file_loader<ESBTLMolecularSystem, PDBLineSelector, PDBLineFormat>::
    get_number_of_data(void)const
    {
      return this->m_systems.size();
    }

    template <class ESBTLMolecularSystem, class PDBLineSelector, class PDBLineFormat>
    const ESBTLMolecularSystem&
    T_PDB_file_loader<ESBTLMolecularSystem, PDBLineSelector, PDBLineFormat>::
    get_data(unsigned i)const
    {
      assert(i < this->get_number_of_data());
      return (*this->m_systems[i])[0];
    }

    template <class ESBTLMolecularSystem, class PDBLineSelector, class PDBLineFormat>
    ESBTLMolecularSystem&
    T_PDB_file_loader<ESBTLMolecularSystem, PDBLineSelector, PDBLineFormat>::
    get_data(unsigned i)
    {
      assert(i < this->get_number_of_data());
      return (*this->m_systems[i])[0];
    }

    template <class ESBTLMolecularSystem, class PDBLineSelector, class PDBLineFormat>
    const ESBTLMolecularSystem&
    T_PDB_file_loader<ESBTLMolecularSystem, PDBLineSelector, PDBLineFormat>::
    get_data(void)const
    {
      assert(this->get_number_of_data() == 1);
      return (*this->m_systems.front())[0];
    }

    template <class ESBTLMolecularSystem, class PDBLineSelector, class PDBLineFormat>
    ESBTLMolecularSystem&
    T_PDB_file_loader<ESBTLMolecularSystem, PDBLineSelector, PDBLineFormat>::
    get_data(void)
    {
      assert(this->get_number_of_data() == 1);
      return (*this->m_systems.front())[0];
    }

    template <class ESBTLMolecularSystem, class PDBLineSelector, class PDBLineFormat>
    void
    T_PDB_file_loader<ESBTLMolecularSystem, PDBLineSelector, PDBLineFormat>::
    set_loaded_water(bool b)
    {
      Self::s_no_load_water = !b;
    }

    template <class ESBTLMolecularSystem, class PDBLineSelector, class PDBLineFormat>
    boost::program_options::options_description
    T_PDB_file_loader<ESBTLMolecularSystem, PDBLineSelector, PDBLineFormat>::
    add_options(void)const
    {
      boost::program_options::options_description options("PDB loader");
      options.add_options()
	("filename,f",
	 boost::program_options::value<std::vector<std::string> >(&Self::s_file_names), 
	 "PDB file name.")

	("filename-list",
	 boost::program_options::value<std::string>(&Self::s_file_name_list)->default_value(""), 
	 "File containing a list of PDB files.")

	("no-water", 
	 boost::program_options::value<bool>(&Self::s_no_load_water)->implicit_value(true)->default_value(false), 
	 "Do not load water molecules (default is false).")

	("hetatoms",
	 boost::program_options::value<bool>(&Self::s_load_hetatms)->implicit_value(true)->default_value(false),
	 "Load hetero-atoms (default is false).")

	("hydrogens", 
	 boost::program_options::value<bool>(&Self::s_load_hydrogens)->implicit_value(true)->default_value(false),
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

	("radius-water,r", 
	 boost::program_options::value<double>(&Self::s_radius_water)->default_value(1.4), 
	 "Radius of the water probe for SAS model (default is 1.4).")

	("model-number,m", 
	 boost::program_options::value<unsigned>(&Self::s_model_number)->default_value(1), 
	 "ID of the model to be loaded from the PDB file (default is 1).")

	("load-chains", 
	 boost::program_options::value<std::vector<std::string> >(&Self::s_loaded_chains), 
	 "Subset of chains to be loaded.");

      return options;
    }

    template <class ESBTLMolecularSystem, class PDBLineSelector, class PDBLineFormat>
    bool
    T_PDB_file_loader<ESBTLMolecularSystem, PDBLineSelector, PDBLineFormat>::
    load(bool verbose, std::ostream& out)
    {
      std::string message;
      if(!this->check_options(message))
	{
	  std::cerr << message << std::endl;
	  return false;
	}
      bool ok = this->build();
      if(!ok) 
	{
	  std::cerr << "Problem while parsing input file" << std::endl;
	  return false;
	}
      if(verbose)
	this->statistics(out);
      return true;
    }

    template <class ESBTLMolecularSystem, class PDBLineSelector, class PDBLineFormat>
    bool
    T_PDB_file_loader<ESBTLMolecularSystem, PDBLineSelector, PDBLineFormat>::
    check_options(std::string& message)const
    {
      std::ostringstream oss;
      oss << "Error: ";
     
      if(Self::s_file_name_list.compare("") != 0 && Self::s_file_names.size() > 0)
	{
	  oss << " You cannot specify a file name list, and PDB file names at the same time.";
	  message = oss.str();
	  return false;
	}


      if(Self::s_file_name_list.compare("") != 0)
	{
	  if(!this->check_options(Self::s_file_name_list, message))
	    return false;
	}
      else
	{
	  if(Self::s_file_names.empty())
	    {
	      message = " You have to specify a file name list, or at least one PDB file name.";
	      return false;
	    }
	  else
	    for(unsigned i = 0; i < Self::s_file_names.size(); i++)
	      if(!this->check_options(Self::s_file_names[i], message))
		return false;

	  if(!Self::s_loaded_chains.empty() && Self::s_loaded_chains.size() != Self::s_file_names.size())
	    {
	      message = " You have to specify loaded chains for each loaded molecule.";
	      return false;
	    }
	}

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

      // if(Self::s_atomic_group_radii_filename.compare("") != 0)
      // 	{
      // 	  std::ifstream in(Self::s_atomic_group_radii_filename.c_str());
      // 	  if(!in.is_open())
      // 	    {
      // 	      oss << "Cannot open " << Self::s_atomic_group_radii_filename << " .";
      // 	      message = oss.str();
      // 	      return false;
      // 	    }
      // 	  in.close();
      // 	}
  
      return true;
    }

    template <class ESBTLMolecularSystem, class PDBLineSelector, class PDBLineFormat>
    std::string
    T_PDB_file_loader<ESBTLMolecularSystem, PDBLineSelector, PDBLineFormat>::
    get_output_prefix(const std::string& file_name)const
    {
      boost::filesystem::path path(file_name);
      std::ostringstream prefix_oss;
      prefix_oss << "_f_"  << path.stem().string() << "_";
      return prefix_oss.str();
    }

    template <class ESBTLMolecularSystem, class PDBLineSelector, class PDBLineFormat>
    std::string
    T_PDB_file_loader<ESBTLMolecularSystem, PDBLineSelector, PDBLineFormat>::
    get_name(void)const
    {
      return "SBL::Models::T_PDB_file_loader";
    }

    template <class ESBTLMolecularSystem, class PDBLineSelector, class PDBLineFormat>
    std::string
    T_PDB_file_loader<ESBTLMolecularSystem, PDBLineSelector, PDBLineFormat>::
    get_output_prefix(void)const
    {
      std::ostringstream prefix_oss;
      if(Self::s_file_name_list.compare("") != 0)
	prefix_oss << this->get_output_prefix(Self::s_file_name_list);
      else
	for(unsigned i = 0; i < Self::s_file_names.size(); i++)
	  prefix_oss << this->get_output_prefix(Self::s_file_names[i]);
	      
      if(Self::s_no_load_water)
	prefix_oss << "_no_water_";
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

      if(Self::s_radius_water != 1.4)
	{
	  std::ostringstream oss;
	  oss << Self::s_radius_water;
	  std::string radius = oss.str();
	  int i = radius.find_first_of('.');
	  if(i != std::string::npos)
	    radius = radius.replace(i, 1, "_dot_");
	  prefix_oss << "_r_" << radius << "_";
	}

      // if(Self::s_atomic_group_radii_filename.compare("") != 0)
      // 	{
      // 	  int i = Self::s_atomic_group_radii_filename.find_last_of('/');
      // 	  if(i == std::string::npos) i = 0;
      // 	  else i+=1;
      // 	  int j = Self::s_atomic_group_radii_filename.find_last_of('.');
      // 	  if(j == std::string::npos)  j = Self::s_atomic_group_radii_filename.size();
      // 	  std::string sub_file_name = Self::s_atomic_group_radii_filename.substr(i, j - i);
      // 	  prefix_oss << "_atomic_group_radii_" << sub_file_name << "_";
      // 	}

      return prefix_oss.str();
    }

    template <class ESBTLMolecularSystem, class PDBLineSelector, class PDBLineFormat>
    bool
    T_PDB_file_loader<ESBTLMolecularSystem, PDBLineSelector, PDBLineFormat>::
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

    template <class ESBTLMolecularSystem, class PDBLineSelector, class PDBLineFormat>
    bool
    T_PDB_file_loader<ESBTLMolecularSystem, PDBLineSelector, PDBLineFormat>::
    build(const std::string& pdb_filename, std::vector<ESBTLMolecularSystem>& systems, const std::string& loaded_chains)
    {
      PDB_line_selector_one_system selector(Is_loaded_atom(Self::s_no_load_water, Self::s_load_hydrogens, Self::s_load_hetatms, loaded_chains));
      All_atom_system_builder system_builder(systems, selector.max_nb_systems());
      ESBTL::Line_reader_with_info<PDBLineFormat, PDB_line_selector_one_system, All_atom_system_builder> reader(selector,system_builder);
      bool reading_ok = false;
      switch((Occ_pol)Self::s_occupancy_mode)
	{
	case OP_FORBIDDEN: 
	  reading_ok = reader.template read<ESBTL::ASCII>(pdb_filename,
							  No_occupancy_policy(),
							  Self::s_alternate_selected);
	  break;
	case OP_ALL:
	  reading_ok = reader.template read<ESBTL::ASCII>(pdb_filename,
							  Accept_all_occupancy_policy(),
							  Self::s_alternate_selected);
	  break;      
	case OP_NONE:
	  reading_ok = reader.template read<ESBTL::ASCII>(pdb_filename,
							  Accept_none_occupancy_policy(),
							  Self::s_alternate_selected);
	  break;
	case OP_MAX:
	  reading_ok = reader.template read<ESBTL::ASCII>(pdb_filename,
							  Max_occupancy_policy(),
							  Self::s_alternate_selected);
	  break;
	case OP_MIN:
	  reading_ok = reader.template read<ESBTL::ASCII>(pdb_filename,
							  Min_occupancy_policy(),
							  Self::s_alternate_selected);
	  break;
	case OP_LIST:
	  reading_ok = false;
	  break;
	}

      this->m_atm_discarded.push_back(reader.atm_discarded);
      this->m_htm_discarded.push_back(reader.htm_discarded);
      this->m_h_discarded.push_back(reader.h_discarded);
      this->m_hoh_discarded.push_back(reader.hoh_discarded);

      return reading_ok;
    }

    template <class ESBTLMolecularSystem, class PDBLineSelector, class PDBLineFormat>
    bool
    T_PDB_file_loader<ESBTLMolecularSystem, PDBLineSelector, PDBLineFormat>::
    build(void)
    {
      for(unsigned i = 0; i < this->m_systems.size(); i++)
	delete this->m_systems[i];
      this->m_systems.clear();
      bool reading_ok = true;

      if(Self::s_file_name_list.compare("") != 0)
	{
	  unsigned index = 0;
	  std::ifstream in(Self::s_file_name_list.c_str());
	  while(!in.eof() && reading_ok)
	    {
	      std::string pdb_filename;
	      in >> pdb_filename;
	      if(in.eof())
		continue;
	      Self::s_file_names.push_back(pdb_filename);
	      this->m_systems.push_back(new std::vector<ESBTLMolecularSystem>());
	      std::string loaded_chains = Self::get_loaded_chains();
	      if(index > 0)
		loaded_chains = Self::get_loaded_chains(index);
	      if(!this->build(pdb_filename, *this->m_systems.back(), loaded_chains))
		reading_ok = false;
	      index++;
	    }
	  in.close();
	}
      else
	for(unsigned i = 0; i < Self::s_file_names.size(); i++)
	{
	  std::ifstream in(Self::s_file_names[i].c_str());
	  this->m_systems.push_back(new std::vector<ESBTLMolecularSystem>());
	  std::string loaded_chains = Self::get_loaded_chains();
	  if(i > 0)
	    loaded_chains = Self::get_loaded_chains(i);
	  if(!this->build(Self::s_file_names[i], *this->m_systems.back(), loaded_chains))
	    reading_ok = false;
	  in.close();
	}

      return reading_ok;
    }

    template <class ESBTLMolecularSystem, class PDBLineSelector, class PDBLineFormat>
    void
    T_PDB_file_loader<ESBTLMolecularSystem, PDBLineSelector, PDBLineFormat>::
    statistics(std::ostream& out)
    {
      out << "Number of loaded PDB files: " << this->get_number_of_data() << std::endl;
      out << "Details for each file:" << std::endl;

      for(unsigned i = 0; i < this->get_number_of_data(); i++)
	{
	  out << "-- file " << (i+1) << ":" << std::endl;
      	  out << "-- -- Number of loaded atoms: "
	      << std::distance
	    (this->get_data(i).get_or_create_model(Self::s_model_number).atoms_begin(),
	     this->get_data(i).get_or_create_model(Self::s_model_number).atoms_end())
	      << std::endl;

	  //stats on discarded atoms / hetatoms / hydrogens
	  out << "-- -- Number of discarded atoms: " << this->m_atm_discarded[i] << std::endl;
	  out << "-- -- Number of discarded waters: " << this->m_hoh_discarded[i] << std::endl;
	  out << "-- -- Number of discarded hydrogens: " << this->m_h_discarded[i] << std::endl;
	  out << "-- -- Number of other discarded hetatoms: " << this->m_htm_discarded[i] << std::endl;
	}

    }

  }//end namespace Models

}//end namespace SBL

#endif
