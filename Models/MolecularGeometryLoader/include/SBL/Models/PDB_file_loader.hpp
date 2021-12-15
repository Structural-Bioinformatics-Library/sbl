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
#include <SBL/IO/Loader_base.hpp>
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

    //If particular situations occur, we should warn them (for
    //example, more than 1 model, possible alternate locations,
    //etc..., occupancy less than 1, etc...)

    //List of classes
    template <class ESBTLMolecularSystem, class PDBLineFormat>
    class T_PDB_file_loader;

    /**
       \sbl_add_loader{MolecularGeometryLoader, T_PDB_file_loader,
       Loader for one or more PDB files\, even listed in a file.,
       Loader for one or more PDB files\, even listed in a file.
       \details The different options are:

       \li Load of one\, n or a list of PDB files\,

       \li Possibility to discard or not the hydrogen atoms (discarded by default) are discarded\, 

       \li Possibility to select atoms following their occupancy
       factor. By default\, the atoms are loaded regardless their
       occupancy factor.

       \li In case of alternates\, the first occurrence is the one selected. 

       \li if several models of the structure coexist\, which one do we consider.
       Important Note about hetero atoms: When dealing with hetero
       atoms\, these ones may be associated to a chain. If the chain is
       associated to a partner\, these hetero atoms will be also associated to
       this partner.

       \li The classification of atoms used is such that hydrogen atoms are discarded\, see
       \sbl_ref{def-atomic-radii\, atomic group radii} above.

       \li For PDB models\, all occupancy factors to be equal to 1. If not and for
       a more elaborate processing\, the user should retrieve the binary
       program\, learn about the strategies offered in case of factors < 1\,
       and proceed accordingly.
       
       \li In case of alternates\, the first occurrence is the one selected.
       
       \tparam ESBTLMolecularSystem Representation of a molecular system in ESBTL (default is ESBTL::Default_system)

       \tparam PDBLineFormat Format of a line in a PDB file\, determining wether a field of a line is mandatory or not (default is ESBTL::PDB::Line_format<>)
       }
    */
    template <class ESBTLMolecularSystem = ESBTL::Molecular_system<ESBTL::Default_system_items, ESBTL::CGAL::EPIC_kernel_with_atom::Point_3>, 
	      class PDBLineFormat = ESBTL::PDB::Line_format<> >
    class T_PDB_file_loader : public SBL::IO::Loader_base
    {

      //Types

    public:
  
      typedef T_PDB_file_loader<ESBTLMolecularSystem, PDBLineFormat>  Self;

      typedef SBL::IO::Loader_base                                                     Base;

      typedef ESBTLMolecularSystem                                                     ESBTL_molecular_system;

      //! \name Other Types
      //! @{

      typedef typename ESBTL_molecular_system::Model                     Molecular_geometric_model;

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

      std::vector<std::set<char> >                    m_altlocs;

      std::vector<std::vector<std::string> >          m_atoms_not_full_occupancy;

      std::vector<int>                                m_atoms_null_occupancy;

      std::vector<char>                               m_selected_altlocs;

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


      //! When several models are in a PDB file, select one of them.
      static unsigned                                    s_model_number;

      //! Tag for checking if the PDB is coherent.
      static unsigned                                    s_pdb_checker;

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

      //! Loaded chains (if only one or none were given)
      static inline std::string get_loaded_chains(void);

      //! Loaded chains (if as many as loaded PDB files)
      static inline std::string get_loaded_chains(unsigned i);

      //! Number of loaded PDB files.
      inline unsigned get_number_of_loaded_geometric_models(void)const;

      //! Number of models in the ith PDB file
      inline unsigned get_number_of_models_in_loaded_PDB(unsigned i)const;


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
      //! \name Modifiers
      //! @{
    
    public:

      //! Set the occupancy factor for all input PDB
      static inline void set_occupancy_factor(unsigned i);

      //! Set the loaded chains (if only one or none were given)
      static inline void set_loaded_chains(const std::string& chains);

      //! Set the loaded chains (if as many as loaded PDB files)
      static inline void set_loaded_chains(unsigned i, const std::string& chains);

      //! Checks that water molecules are loaded.
      static inline void set_loaded_water(bool b);

      //! Checks that water molecules are loaded.
      static inline void set_loaded_hetatoms(bool b);

      //! @}
      //! \name Mandatory Requirements
      //! @{
    
    public:

      //! \copydoc SBL::IO::Loader_base::add_options
      inline boost::program_options::options_description add_options(void)const;

      //! \copydoc SBL::IO::Loader_base::load
      inline bool load(unsigned verbose, std::ostream& out);

      //! \copydoc SBL::IO::Loader_base::check_options
      inline bool check_options(std::string& message)const;

      //! \copydoc SBL::IO::Loader_base::get_output_prefix
      inline std::string get_output_prefix(void)const;

      //! \copydoc SBL::IO::Loader_base::get_name
      inline std::string get_name(void)const;

      //! @}
      //! \name Internal Methods
      //! @{
    
    private:

      //! Checks that the loaded PDB files are coherent.
      inline void check_pdb(std::ostream& out)const;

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

    template <class ESBTLMolecularSystem, class PDBLineFormat>
    struct T_PDB_file_loader<ESBTLMolecularSystem, PDBLineFormat>::
      Is_loaded_atom
    {
      bool m_no_load_water;

      bool m_load_hydrogen;

      bool m_load_heteroatom;

      std::string m_loaded_chains;

      double m_water_B_factor_limit;

      inline Is_loaded_atom(bool no_load_water, bool load_hydrogen, bool load_heteroatom, double water_B_factor_limit, const std::string& loaded_chains = "")
	: m_no_load_water(no_load_water),
	  m_load_hydrogen(load_hydrogen),
	  m_load_heteroatom(load_heteroatom),
	  m_loaded_chains(loaded_chains),
	  m_water_B_factor_limit(water_B_factor_limit)
      {
      }

      template <class Atom>
      inline  bool operator()(const Atom& atom)const
      {
	bool b = true;

	if(!this->m_loaded_chains.empty() && (this->m_loaded_chains.find_first_of(ESBTL::get_chain_identifier(atom)) == std::string::npos))
	  {
	    b = false;
	  }

	if(ESBTL::is_water(atom) && this->m_no_load_water)
	  {
	   b = false;
	  }

        if(ESBTL::is_hydrogen(atom) && !this->m_load_hydrogen)
	  {
	   b = false;
	  }

	if(!ESBTL::is_water(atom) && !ESBTL::is_hydrogen(atom) && atom.first.is_hetatm() && !this->m_load_heteroatom)
	  {
	    b = false;
	  }

	if(ESBTL::is_water(atom) && this->m_water_B_factor_limit <= ESBTL::get_temperature_factor(atom))
	  {
	    b = false;
	  }

	return b;
      }

    };//end struct Is_loaded_atom

    template <class ESBTLMolecularSystem, class PDBLineFormat>
    std::vector<std::string> T_PDB_file_loader<ESBTLMolecularSystem, PDBLineFormat>::s_file_names;

    template <class ESBTLMolecularSystem, class PDBLineFormat>
    std::string T_PDB_file_loader<ESBTLMolecularSystem, PDBLineFormat>::s_file_name_list = "";

    template <class ESBTLMolecularSystem, class PDBLineFormat>
    bool T_PDB_file_loader<ESBTLMolecularSystem, PDBLineFormat>::s_no_load_water = false;

    template <class ESBTLMolecularSystem, class PDBLineFormat>
    bool T_PDB_file_loader<ESBTLMolecularSystem, PDBLineFormat>::s_load_hetatms = false;

    template <class ESBTLMolecularSystem, class PDBLineFormat>
    bool T_PDB_file_loader<ESBTLMolecularSystem, PDBLineFormat>::s_load_hydrogens = false;

    template <class ESBTLMolecularSystem, class PDBLineFormat>
    char T_PDB_file_loader<ESBTLMolecularSystem, PDBLineFormat>::s_alternate_selected = ' ';

    template <class ESBTLMolecularSystem, class PDBLineFormat>
    unsigned T_PDB_file_loader<ESBTLMolecularSystem, PDBLineFormat>::s_occupancy_mode = 2;

    template <class ESBTLMolecularSystem, class PDBLineFormat>
    double T_PDB_file_loader<ESBTLMolecularSystem, PDBLineFormat>::s_water_B_factor_limit = 80;

    template <class ESBTLMolecularSystem, class PDBLineFormat>
    unsigned T_PDB_file_loader<ESBTLMolecularSystem, PDBLineFormat>::s_model_number = 1;

    template <class ESBTLMolecularSystem, class PDBLineFormat>
    unsigned T_PDB_file_loader<ESBTLMolecularSystem, PDBLineFormat>::s_pdb_checker = 0;

    template <class ESBTLMolecularSystem, class PDBLineFormat>
    std::vector<std::string> T_PDB_file_loader<ESBTLMolecularSystem, PDBLineFormat>::s_loaded_chains;

    template <class ESBTLMolecularSystem, class PDBLineFormat>
    T_PDB_file_loader<ESBTLMolecularSystem, PDBLineFormat>::
    T_PDB_file_loader(void)
      : Base()
    {
    }

    template <class ESBTLMolecularSystem, class PDBLineFormat>
    T_PDB_file_loader<ESBTLMolecularSystem, PDBLineFormat>::
    ~T_PDB_file_loader(void)
    {
      for(unsigned i = 0; i < this->m_systems.size(); i++)
	delete this->m_systems[i];
      this->m_systems.clear();
    }

    //! \endcond

    template <class ESBTLMolecularSystem, class PDBLineFormat>
    unsigned
    T_PDB_file_loader<ESBTLMolecularSystem, PDBLineFormat>::
    get_model_number(void)
    {
      return Self::s_model_number;
    }

    template <class ESBTLMolecularSystem, class PDBLineFormat>
    bool
    T_PDB_file_loader<ESBTLMolecularSystem, PDBLineFormat>::
    is_loaded_water(void)
    {
      return !Self::s_no_load_water;
    }

    template <class ESBTLMolecularSystem, class PDBLineFormat>
    bool
    T_PDB_file_loader<ESBTLMolecularSystem, PDBLineFormat>::
    is_loaded_hydrogen(void)
    {
      return Self::s_load_hydrogens;
    }

    template <class ESBTLMolecularSystem, class PDBLineFormat>
    std::string
    T_PDB_file_loader<ESBTLMolecularSystem, PDBLineFormat>::
    get_loaded_chains(void)
    {
      if(Self::s_loaded_chains.empty())
	return "";
      else
	return Self::s_loaded_chains[0];
    }

    template <class ESBTLMolecularSystem, class PDBLineFormat>
    std::string
    T_PDB_file_loader<ESBTLMolecularSystem, PDBLineFormat>::
    get_loaded_chains(unsigned i)
    {
      assert(Self::s_loaded_chains.empty() || i < Self::s_loaded_chains.size());
      if(Self::s_loaded_chains.empty())
	return "";
      else
	return Self::s_loaded_chains[i];
    }

    template <class ESBTLMolecularSystem, class PDBLineFormat>
    const std::string&
    T_PDB_file_loader<ESBTLMolecularSystem, PDBLineFormat>::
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

    template <class ESBTLMolecularSystem, class PDBLineFormat>
    const std::string&
    T_PDB_file_loader<ESBTLMolecularSystem, PDBLineFormat>::
    get_input_file_name(unsigned i)
    {
      assert(i < Self::s_file_names.size());
      return Self::s_file_names[i];
    }

    template <class ESBTLMolecularSystem, class PDBLineFormat>
    void
    T_PDB_file_loader<ESBTLMolecularSystem, PDBLineFormat>::
    add_input_file_name(const std::string& file_name)
    {
      Self::s_file_names.push_back(file_name);
    }

    template <class ESBTLMolecularSystem, class PDBLineFormat>
    unsigned
    T_PDB_file_loader<ESBTLMolecularSystem, PDBLineFormat>::
    get_number_of_loaded_geometric_models(void)const
    {
      return this->m_systems.size();
    }

    template <class ESBTLMolecularSystem, class PDBLineFormat>
    unsigned
    T_PDB_file_loader<ESBTLMolecularSystem, PDBLineFormat>::
    get_number_of_models_in_loaded_PDB(unsigned i)const
    {
      assert(i < this->get_number_of_loaded_geometric_models());
      return (*this->m_systems[i])[0].number_of_models();
    }

    template <class ESBTLMolecularSystem, class PDBLineFormat>
    const typename T_PDB_file_loader<ESBTLMolecularSystem, PDBLineFormat>::Molecular_geometric_model&
    T_PDB_file_loader<ESBTLMolecularSystem, PDBLineFormat>::
    get_geometric_model(unsigned i, unsigned n)const
    {
      assert(i < this->get_number_of_loaded_geometric_models());
      assert(n <= (*this->m_systems[i])[0].number_of_models());
      return (*this->m_systems[i])[0].get_or_create_model(n);
    }

    template <class ESBTLMolecularSystem, class PDBLineFormat>
    typename T_PDB_file_loader<ESBTLMolecularSystem, PDBLineFormat>::Molecular_geometric_model&
    T_PDB_file_loader<ESBTLMolecularSystem, PDBLineFormat>::
    get_geometric_model(unsigned i, unsigned n)
    {
      assert(i < this->get_number_of_loaded_geometric_models());
      assert(n <= (*this->m_systems[i])[0].number_of_models());
      return (*this->m_systems[i])[0].get_or_create_model(n);
    }

    template <class ESBTLMolecularSystem, class PDBLineFormat>
    const typename T_PDB_file_loader<ESBTLMolecularSystem, PDBLineFormat>::Molecular_geometric_model&
    T_PDB_file_loader<ESBTLMolecularSystem, PDBLineFormat>::
    get_geometric_model(unsigned i)const
    {
      return this->get_geometric_model(i, Self::get_model_number());
    }

    template <class ESBTLMolecularSystem, class PDBLineFormat>
    typename T_PDB_file_loader<ESBTLMolecularSystem, PDBLineFormat>::Molecular_geometric_model&
    T_PDB_file_loader<ESBTLMolecularSystem, PDBLineFormat>::
    get_geometric_model(unsigned i)
    {
      return this->get_geometric_model(i, Self::get_model_number());
    }

    template <class ESBTLMolecularSystem, class PDBLineFormat>
    const typename T_PDB_file_loader<ESBTLMolecularSystem, PDBLineFormat>::Molecular_geometric_model&
    T_PDB_file_loader<ESBTLMolecularSystem, PDBLineFormat>::
    get_geometric_model(void)const
    {
      return this->get_geometric_model(0, Self::get_model_number());
    }

    template <class ESBTLMolecularSystem, class PDBLineFormat>
    typename T_PDB_file_loader<ESBTLMolecularSystem, PDBLineFormat>::Molecular_geometric_model&
    T_PDB_file_loader<ESBTLMolecularSystem, PDBLineFormat>::
    get_geometric_model(void)
    {
      return this->get_geometric_model(0, Self::get_model_number());
    }

    template <class ESBTLMolecularSystem, class PDBLineFormat>
    void
    T_PDB_file_loader<ESBTLMolecularSystem, PDBLineFormat>::
    set_occupancy_factor(unsigned i)
    {
      Self::s_occupancy_mode = i;
    }

    template <class ESBTLMolecularSystem, class PDBLineFormat>
    void
    T_PDB_file_loader<ESBTLMolecularSystem, PDBLineFormat>::
    set_loaded_chains(const std::string& chains)
    {
      if(Self::s_loaded_chains.empty())
	Self::s_loaded_chains.push_back(chains);
      else
	Self::s_loaded_chains[0] = chains;
    }


    template <class ESBTLMolecularSystem, class PDBLineFormat>
    void
    T_PDB_file_loader<ESBTLMolecularSystem, PDBLineFormat>::
    set_loaded_chains(unsigned i, const std::string& chains)
    {
      while(Self::s_loaded_chains.size() < i)
	Self::s_loaded_chains.push_back("");

      if(Self::s_loaded_chains.size() == i)
	Self::s_loaded_chains.push_back(chains);
      else
	Self::s_loaded_chains[i] = chains;
    }

    template <class ESBTLMolecularSystem, class PDBLineFormat>
    void
    T_PDB_file_loader<ESBTLMolecularSystem, PDBLineFormat>::
    set_loaded_water(bool b)
    {
      Self::s_no_load_water = !b;
    }


    template <class ESBTLMolecularSystem, class PDBLineFormat>
    void
    T_PDB_file_loader<ESBTLMolecularSystem, PDBLineFormat>::
    set_loaded_hetatoms(bool b)
    {
      Self::s_load_hetatms = b;
    }

    template <class ESBTLMolecularSystem, class PDBLineFormat>
    boost::program_options::options_description
    T_PDB_file_loader<ESBTLMolecularSystem, PDBLineFormat>::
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
	 boost::program_options::bool_switch(&Self::s_no_load_water)->implicit_value(true)->default_value(false), 
	 "Do not load water molecules (default is false).")

	("hetatoms",
	 boost::program_options::bool_switch(&Self::s_load_hetatms)->implicit_value(true)->default_value(false),
	 "Load hetero-atoms (default is false).")

	("hydrogens", 
	 boost::program_options::bool_switch(&Self::s_load_hydrogens)->implicit_value(true)->default_value(false),
	 "Load hydrogens (default is false).")

	("alternate,a",
	 boost::program_options::value<char>(&Self::s_alternate_selected)->default_value(' '),
	 "Alternate coordinates: alternative to be used (default is : first found is used).")

	("occupancy-policy,p", 
	 boost::program_options::value<unsigned>(&Self::s_occupancy_mode)->default_value(2), 
	 "Selection policy for atoms with no alternate location and occupancy not equal to 1.\nAllowed values are:\n -p 1 (all) \n -p 2 (forbbiden, default)\n -p 3 (none)\n -p 4 (max)\n -p 5 (min)\n")

	("B-factor-limit,B",
	 boost::program_options::value<double>(&Self::s_water_B_factor_limit)->default_value(80, "80"),
	 "Threshold for temperature factors (default max value is 80).")

	("model-number,m", 
	 boost::program_options::value<unsigned>(&Self::s_model_number)->default_value(1), 
	 "Default ID of the model to be loaded from the PDB file (default is 1).")

	("load-chains", 
	 boost::program_options::value<std::vector<std::string> >(&Self::s_loaded_chains), 
	 "Subset of chains to be loaded.")

	("pdb-checker", 
	 boost::program_options::value<unsigned>(&Self::s_pdb_checker)->default_value(0), 
	 "Checks if the PDB is coherent. Allowed values are:\n 0 (no check, default) \n 1 (warning)\n 2 (error)");

      return options;
    }

    template <class ESBTLMolecularSystem, class PDBLineFormat>
    bool
    T_PDB_file_loader<ESBTLMolecularSystem, PDBLineFormat>::
    load(unsigned verbose, std::ostream& out)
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
            
      if(Self::s_pdb_checker > 0)
	{
	  if(verbose)
	    out << "Checking PDB file..." << std::endl;
	  this->check_pdb(out);
	}
      
      if(verbose)
	this->statistics(out);
      return true;
    }

    template <class ESBTLMolecularSystem, class PDBLineFormat>
    void
    T_PDB_file_loader<ESBTLMolecularSystem, PDBLineFormat>::
    check_pdb(std::ostream& out)const
    {
      for(unsigned i = 0; i < this->m_systems.size(); i++)
	{
	  const Molecular_geometric_model& model = this->get_geometric_model(i, Self::get_model_number());
	  //Count the number of residues, check that each residue has
	  //a C alpha, and compares the res ids to the number of
	  //residues.
	  std::set<int> res_ids;
	  for(typename Molecular_geometric_model::Residues_const_iterator it = model.residues_begin(); it != model.residues_end(); it++)
	    {
	      res_ids.insert(it->residue_sequence_number());
	      bool has_ca = false;
	      for(typename Molecular_geometric_model::Chain::Residue::Atoms_const_iterator jt = it->atoms_begin(); !has_ca && jt != it->atoms_end(); jt++)
		has_ca = (jt->atom_name().compare("CA") == 0);
	      if(!has_ca)
		{
		  if(Self::s_pdb_checker == 1)
		    out << "Warning : " << i << "th PDB file, model " << Self::get_model_number() << ", residue " << it->residue_name() << " (" << it->residue_sequence_number() << ") has no c-alpha." << std::endl;
		  else
		    {
		      out << "Fatal error : " << i << "th PDB file, model " << Self::get_model_number() << ", residue " << it->residue_name() << " (" << it->residue_sequence_number() << ") has no c-alpha." << std::endl;
		      exit(EXIT_FAILURE);		      
		    }
		}		
	    }

	  //Get the missing residues, if any
	  int ss = res_ids.size();
	  if(*res_ids.rbegin() > ss)
	    {
	      std::ostringstream oss;
	      int id = 1;
	      for(typename std::set<int>::const_iterator it = res_ids.begin(); it != res_ids.end(); it++, id++)
		{
		  if(id < *it)
		    {
		      oss << "(" << id << ", " << (*it-1) << ") ";
		      id = *it;
		    }
		}
	      
	      if(Self::s_pdb_checker == 1)
		out << "Warning : " << i << "th PDB file, model " << Self::get_model_number() << ", missing residues in range(s) : " << oss.str() << std::endl;
	      else
		{
		out << "Fatal error : " << i << "th PDB file, model " << Self::get_model_number() << ", missing residues in range(s) : " << oss.str() << std::endl;
		  exit(EXIT_FAILURE);		      
		}

	    }
	}
    }

    template <class ESBTLMolecularSystem, class PDBLineFormat>
    bool
    T_PDB_file_loader<ESBTLMolecularSystem, PDBLineFormat>::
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
  
      return true;
    }

    template <class ESBTLMolecularSystem, class PDBLineFormat>
    std::string
    T_PDB_file_loader<ESBTLMolecularSystem, PDBLineFormat>::
    get_output_prefix(const std::string& file_name)const
    {
      boost::filesystem::path path(file_name);
      std::ostringstream prefix_oss;
      prefix_oss << "_f_"  << path.stem().string() << "_";
      return prefix_oss.str();
    }

    template <class ESBTLMolecularSystem, class PDBLineFormat>
    std::string
    T_PDB_file_loader<ESBTLMolecularSystem, PDBLineFormat>::
    get_name(void)const
    {
      return "SBL::Models::T_PDB_file_loader";
    }

    template <class ESBTLMolecularSystem, class PDBLineFormat>
    std::string
    T_PDB_file_loader<ESBTLMolecularSystem, PDBLineFormat>::
    get_output_prefix(void)const
    {
      std::ostringstream prefix_oss;
      if(Self::s_file_name_list.compare("") != 0)
	prefix_oss << this->get_output_prefix(Self::s_file_name_list);
      else
	for(unsigned i = 0; i < Self::s_file_names.size(); i++){
	  prefix_oss << this->get_output_prefix(Self::s_file_names[i]);
	  // xfc: added for for project on Multiple Interface String  Alignment MISA
	  if  (get_loaded_chains(i) != "")
	    prefix_oss << "_loaded_chains_" + get_loaded_chains(i) + "_";
	  }

      if(Self::s_no_load_water)
	prefix_oss << "_no_water_";
      if(Self::s_load_hetatms)
	prefix_oss << "_hetatms_";
      if(Self::s_load_hydrogens)
	prefix_oss << "_hydrogens_";
      if(Self::s_alternate_selected != ' ')
	prefix_oss << "_a_" << Self::s_alternate_selected << "_";
      if(Self::s_occupancy_mode != 2)
	prefix_oss << "_p_" << Self::s_occupancy_mode << "_";
      if(Self::s_water_B_factor_limit != 80)
	prefix_oss << "_B_" << Self::s_water_B_factor_limit << "_";

      return prefix_oss.str();
    }

    template <class ESBTLMolecularSystem, class PDBLineFormat>
    bool
    T_PDB_file_loader<ESBTLMolecularSystem, PDBLineFormat>::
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
    
    //! Builds one ESBTL system containing all loaded particles from the input PDB file.
    template <class ESBTLMolecularSystem, class PDBLineFormat>
    bool
    T_PDB_file_loader<ESBTLMolecularSystem, PDBLineFormat>::
    build(const std::string& pdb_filename, std::vector<ESBTLMolecularSystem>& systems, const std::string& loaded_chains)
    {
      Is_loaded_atom is_loaded_atom(Self::s_no_load_water, Self::s_load_hydrogens, Self::s_load_hetatms, Self::s_water_B_factor_limit, loaded_chains);
      PDB_line_selector_one_system selector(is_loaded_atom);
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
      this->m_altlocs.push_back(reader.altlocs);
      this->m_atoms_not_full_occupancy.push_back(reader.atoms_not_full_occupancy);
      this->m_atoms_null_occupancy.push_back(reader.atoms_null_occupancy);
      this->m_selected_altlocs.push_back(reader.selected_altloc);

      return reading_ok;
    }
    //! Builds one ESBTL system containing all loaded particles, for each input PDB file.
    template <class ESBTLMolecularSystem, class PDBLineFormat>
    bool
    T_PDB_file_loader<ESBTLMolecularSystem, PDBLineFormat>::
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

    template <class ESBTLMolecularSystem, class PDBLineFormat>
    void
    T_PDB_file_loader<ESBTLMolecularSystem, PDBLineFormat>::
    statistics(std::ostream& out)
    {
      out << "Number of loaded PDB files: " << this->get_number_of_loaded_geometric_models() << std::endl;
      out << "Details for each file:" << std::endl;

      for(unsigned i = 0; i < this->get_number_of_loaded_geometric_models(); i++)
	{
	  out << "-- file " << (i+1) << " " << Self::s_file_names[i] << ":" << std::endl;
      	  out << "-- -- Number of models: " << (*this->m_systems[i])[0].number_of_models() << std::endl;
      	  out << "-- -- Number of loaded atoms: "
	      << std::distance(this->get_geometric_model(i).atoms_begin(),  this->get_geometric_model(i).atoms_end())
	      << std::endl;
      	  out << "-- -- Number of loaded SS bonds: " << (*this->m_systems[i])[0].number_of_ss_bonds() << std::endl;

	  //stats on discarded atoms / hetatoms / hydrogens
	  out << "-- -- Number of discarded waters: " << this->m_hoh_discarded[i] << std::endl;
	  out << "-- -- Number of discarded hetatoms: " << this->m_htm_discarded[i] << std::endl;
	  out << "-- -- Number of discarded hydrogens: " << this->m_h_discarded[i] << std::endl;
	  out << "-- -- Number of discarded atoms: " << this->m_atm_discarded[i] << std::endl;

	  //if an atom has different alternate locations, we show it:
	  if(this->m_altlocs[i].empty())
	    out << "-- -- No alternate location" << std::endl;
	  else
	    {
	      out << "-- -- " << this->m_altlocs[i].size() << " alternate locations:";
	      for(typename std::set<char>::const_iterator it = this->m_altlocs[i].begin(); it != this->m_altlocs[i].end(); it++)
		out << " " << *it;
	      out << std::endl;
	      out << "-- -- Selected alternate location: " << this->m_selected_altlocs[i] << std::endl;	      
	    }
	  out << "-- -- Number of atoms with not null occupancy < 1: " << (this->m_atoms_not_full_occupancy[i].size() - this->m_atoms_null_occupancy[i]) << std::endl;
	  out << "-- -- Number of atoms with null occupancy: " << this->m_atoms_null_occupancy[i] << std::endl;
	  if(!this->m_atoms_not_full_occupancy[i].empty())
	    {
	      for(unsigned j = 0; j < this->m_atoms_not_full_occupancy[i].size(); j++)
		out << this->m_atoms_not_full_occupancy[i][j] << std::endl; 
	    }
	}
      
    }

  }//end namespace Models

}//end namespace SBL

#endif
