#ifndef _PDB_FILE_LOADER_HPP_
#define _PDB_FILE_LOADER_HPP_

/** \file PDB_file_loader.hpp
   \brief Application allowing to load a PDB file using ESBTL.
   \author Tom Dreyfus
   \details 
   <b>Namespace</b>: None\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :

   \li ESBTL
*/

#ifndef _BOOST_PROGRAM_OPTIONS_HPP_
#define _BOOST_PROGRAM_OPTIONS_HPP_
#include <boost/program_options.hpp>
#endif

#ifndef _STL_ASSERT_
#define _STL_ASSERT_
#include <assert>
#endif

#ifndef _STL_VECTOR_
#define _STL_VECTOR_
#include <vector>
#endif

#ifndef _ESBTL_DEFAULT_H_
#define _ESBTL_DEFAULT_H_
#include <ESBTL/default.h>
#endif

//List of classes
template <class ESBTLMolecularSystem, class PDBLineSelector, class PDBLineFormat>
class T_PDB_file_loader;

  /**
     \addPackageComponent{Vorlume,
     
     \class T_PDB_file_loader
     
     \brief Generic application allowing to load a PDB file into molecular systems.

     }     
  */
template <class ESBTLMolecularSystem = ESBTL::Default_system, 
	  class PDBLineSelector = ESBTL::PDB_line_selector_chain, 
	  class PDBLineFormat = ESBTL::PDB::Line_format<> >
class T_PDB_file_loader
{

  //Types

public:
  
  typedef T_PDB_file_loader<ESBTLMolecularSystem, 
				   PDBLineSelector,
				   PDBLineFormat>                    Self;
  
  typedef ESBTL::No_occupancy_policy<PDBLineFormat>                  No_occupancy_policy;
  
  typedef ESBTL::Accept_all_occupancy_policy<PDBLineFormat>          Accept_all_occupancy_policy;
  
  typedef ESBTL::Accept_none_occupancy_policy<PDBLineFormat>         Accept_none_occupancy_policy;
  
  typedef ESBTL::Max_occupancy_policy<PDBLineFormat>                 Max_occupancy_policy;
  
  typedef ESBTL::Min_occupancy_policy<PDBLineFormat>                 Min_occupancy_policy;

  typedef ESBTL::All_atom_system_builder<ESBTLMolecularSystem>       All_atom_system_builder;

  enum Occ_pol 
    {
      OP_FORBIDDEN,
      OP_ALL,
      OP_NONE,
      OP_MAX,
      OP_MIN,
      OP_LIST
    }; //enum to select the occupancy policy

  //! \name Attributes
  //! @{

private:

  //input

  boost::program_options::options_description m_description;

  char*                                       m_file_name;

  bool                                        m_load_water;

  bool                                        m_load_extra;

  bool                                        m_load_hydrogens;

  char                                        m_alternate_selected;

  Occ_pol                                     m_occupancy_mode;
  
  double                                      m_water_B_factor_limit;
  //output

  std::vector<ESBTLMolecularSystem>           m_systems;

  //! @}
  //! \name Constructors
  //! @{
    
public:

  inline T_PDB_file_loader(void);

  //! @}
  //! \name Accessors
  //! @{
    
public:

  inline const std::vector<ESBTLMolecularSystem>& get_ESBTL_systems(void)const;

  inline std::vector<ESBTLMolecularSystem>& get_ESBTL_systems(void);

  inline const boost::program_options::options_description& get_options_description(void)const;

  inline boost::program_options::options_description& get_options_description(void);

  //! @}
  //! \name Query
  //! @{
    
public:

  inline bool is_valid_options(std::string& message)const;

  //! @}
  //! \name Methods
  //! @{
    
public:

  //! build the ESBTL systems where each system is specified by labels in the range [begin, end).
  template <class InputIterator>
  inline bool build_systems(InputIterator begin, InputIterator end);

};//end class T_PDB_file_loader

//Implementation

template <class ESBTLMolecularSystem, class PDBLineSelector, class PDBLineFormat>
T_PDB_file_loader<ESBTLMolecularSystem, PDBLineSelector, PDBLineFormat>::
T_PDB_file_loader(void)
  : m_description("PDB loader")
{
    this->m_description.add_options()
      ("filename,f",
       boost::program_options::value<char*>(&this->m_file_name)->default_value(NULL), 
       "Input PDB format file")

      ("water,w", 
       boost::program_options::value<bool>(&this->m_load_water)->implicit_value(true)->default_value(false), 
       "Loading water molecules")

      ("xatms,X",
       boost::program_options::value<bool>(&this->m_load_extra)->implicit_value(true)->default_value(false),
       "Loading atoms of type X")

      ("hydrogens", 
       boost::program_options::value<bool>(&this->m_load_hydrogens)->implicit_value(true)->default_value(false),
       "Loading the hydrogens (default is false)")

      ("alternate,a",
       boost::program_options::value<char>(&this->m_alternate_selected)->default_value(' '),
       "Alternate coordinates: alternative  to be used.")

      ("occupancy_policy,p", 
       boost::program_options::value<Occ_pol>(&this->m_occupancy_mode)->default_value(OP_ALL), 
       "Selecting policy to select atoms with occupancy not equal to 1.\nAllowed values are:\n -p 1 (all, default) \n -p 2 (forbbiden)\n -p 3 (none)\n -p 4 (max)\n -p 5 (min)\n")

      ("B-factor-limit, B",
       boost::program_options::value<double>(&this->m_water_B_factor_limit)->default_value(80),
       "Filtering on temperature factors; default max value is 80.");
  
}

template <class ESBTLMolecularSystem, class PDBLineSelector, class PDBLineFormat>
const std::vector<ESBTLMolecularSystem>&
T_PDB_file_loader<ESBTLMolecularSystem, PDBLineSelector, PDBLineFormat>::
get_ESBTL_systems(void)const
{
  return this->m_systems;
}

template <class ESBTLMolecularSystem, class PDBLineSelector, class PDBLineFormat>
std::vector<ESBTLMolecularSystem>&
T_PDB_file_loader<ESBTLMolecularSystem, PDBLineSelector, PDBLineFormat>::
get_ESBTL_systems(void)
{
  return this->m_systems;
}
    
template <class ESBTLMolecularSystem, class PDBLineSelector, class PDBLineFormat>
const boost::program_options::options_description&
T_PDB_file_loader<ESBTLMolecularSystem, PDBLineSelector, PDBLineFormat>::
get_options_description(void)const
{
  return this->m_description;
}
    
template <class ESBTLMolecularSystem, class PDBLineSelector, class PDBLineFormat>
boost::program_options::options_description&
T_PDB_file_loader<ESBTLMolecularSystem, PDBLineSelector, PDBLineFormat>::
get_options_description(void)
{
  return this->m_description;
}

template <class ESBTLMolecularSystem, class PDBLineSelector, class PDBLineFormat>
bool
T_PDB_file_loader<ESBTLMolecularSystem, PDBLineSelector, PDBLineFormat>::
is_valid_options(std::string& message)const
{
  message = "Error: ";
  if(this->m_file_name == NULL)
    {
      message += " You have to provide a input file name.";
      return false;
    }
  else
    {
      std::ifstream in(this->m_file_name);
      if(!in.is_open())
	{
	  message += "Cannot open " + this->m_file_name + " .";
	  return false;
	}
      in.close();
    }

  if(this->m_water_B_factor_limit <= 0)
    {
      message += " You have to specify a positive temperature factor.";
      return false;
    }

  return true;
}

template <class ESBTLMolecularSystem, class PDBLineSelector, class PDBLineFormat>
template <class InputIterator>
bool
T_PDB_file_loader<ESBTLMolecularSystem, PDBLineSelector, PDBLineFormat>::
build_systems(InputIterator begin, InputIterator end)
{
  std::string message;
  if(!this->is_valid_options(message))
    {
      std::cerr << message << std::endl;
      return false;
    }

  PDBLineSelector selector(begin, end, 
			   this->m_load_water, this->m_load_extra, 
			   this->m_water_B_factor_limit, this->m_load_hydrogens);
  All_atom_system_builder system_builder(this->m_systems, selector.max_nb_systems());
  bool reading_ok;
  switch(this->m_occupancy_mode)
    {
    case OP_FORBIDDEN: 
      reading_ok =  ESBTL::read_a_pdb_file(this->m_file_name, this->m_selector, system_builder, 
					   No_occupancy_policy(),
					   this->m_alternate_selected);
      break;
    case IntervorTraits::OP_ALL:
      reading_ok =  ESBTL::read_a_pdb_file(this->m_file_name, this->m_selector, system_builder, 
					   Accept_all_occupancy_policy(),
					   this->m_alternate_selected);
      break;      
    case IntervorTraits::OP_NONE:
      reading_ok =  ESBTL::read_a_pdb_file(this->m_file_name, this->m_selector, system_builder, 
					   Accept_none_occupancy_policy(),
					   this->m_alternate_selected);
      break;
    case IntervorTraits::OP_MAX:
      reading_ok =  ESBTL::read_a_pdb_file(this->m_file_name, this->m_selector, system_builder, 
					   Max_occupancy_policy(),
					   this->m_alternate_selected);
      break;
    case IntervorTraits::OP_MIN:
      reading_ok =  ESBTL::read_a_pdb_file(this->m_file_name, this->m_selector, system_builder, 
					   Min_occupancy_policy(),
					   this->m_alternate_selected);
      break;
    }

  if(!reading_ok)
    {
      std::cerr << "Error: Cannot read the input file " << this->m_file_name << std::endl;
      return false;
    }

  return reading_ok;
}


#endif
