#ifndef _SBL_MODELS_PDB_FILE_LOADER_HPP_
#define _SBL_MODELS_PDB_FILE_LOADER_HPP_

/** \file PDB_file_loader.hpp
   \brief Application allowing to load a list of PDB files using ESBTL.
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

#ifndef _ESBTL_LINE_READER_WITH_INFO_H_
#define _ESBTL_LINE_READER_WITH_INFO_H_
#include <ESBTL/line_reader_with_info.h>
#endif

namespace SBL
{

  namespace Models
  {

    //List of classes
    template <class ESBTLMolecularSystem, class PDBLineSelector, class PDBLineFormat>
    class T_PDB_file_loader;

    /**
       \addPackageComponent{FileLoader, T_PDB_file_loader,
        Generic application allowing to load one or more PDB files into molecular systems.,

        The different options are:

       \li Load of one\, n or a list of PDB files\,

       \li Possibility to discard or not the hydrogen atoms (discarded by default) are discarded\, see
       \refdef{def-atomic-group-radii\, atomic group radii}.

       \li Possibility to select atoms following their occupancy
       factor. By default\, the atoms are loaded regardless their
       occupancy factor.

       \li In case of alternates\, the first occurrence is the one selected. 

       \li if several models of the structure coexist\, which one do we consider.

       \li the radii of atoms (e.g: the radii of atoms\, the radius
       of the water probe\, if any) 

       \tparam ESBTLMolecularSystem Representation of a molecular system in ESBTL (default is ESBTL::Default_system)

       \tparam PDBLineSelector Predicate for selecting in which system an atom will be included (default is ESBTL::PDB_line_selector_chain)

       \tparam PDBLineFormat Format of a line in a PDB file\, determining wether a field of a line is mandatory or not (default is  ESBTL::Line_format<>)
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
				 PDBLineFormat>                           Self;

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
	  OP_FORBIDDEN,
	  OP_ALL,
	  OP_NONE,
	  OP_MAX,
	  OP_MIN,
	  OP_LIST
	}; //enum to select the occupancy policy

      struct Is_loaded_atom;

      //! Selector checking wheter an atom has to be included in a ESBTL molecular system or not.
      typedef ESBTL::Generic_line_selector<Is_loaded_atom>            PDB_line_selector_one_system;

      //! \name Attributes
      //! @{

    private:

      //! Description of the command line options.
      boost::program_options::options_description m_description;

      //! List of PDB file names.
      std::vector<std::string>                    m_file_names;

      //! File listing PDB file names.
      std::string                                 m_file_name_list;

      //! Tag checking that water molecules are loaded.
      bool                                        m_load_water;

      //! Tag checking that atoms not specified for any system are laoded in a supplemental system.
      bool                                        m_load_extra;

      //! Tag checking that hydrogen is loaded.
      bool                                        m_load_hydrogens;

      //! Specification of an alternate selection.
      char                                        m_alternate_selected;

      //! Occupancy policy mode.
      unsigned                                    m_occupancy_mode;
  
      //! Temperature threshold for loading the atoms.
      double                                      m_water_B_factor_limit;

      //! Radius of the water probe for Solvent Accessible Models.
      double                                      m_radius_water;

      //! When several models are in a PDB file, select one of them.
      unsigned                                    m_model_number;

      //! Atomic Group Radii file defining new radii for the atoms.
      std::string                                 m_atomic_group_radii_filename;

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

      //! @}
      //! \name Constructors
      //! @{
    
    public:

      //! Default Constructor
      inline T_PDB_file_loader(void);

      //! Delete the systems
      inline ~T_PDB_file_loader(void);

      //! @}
      //! \name Options Descriptions
      //! @{
    
    private:

      //! Check that the input file name is valid for this loader.
      inline bool is_valid_options(const std::string& file_name, std::string& message)const;
    
    public:

      //! Return the description of the command line options (const).
      inline const boost::program_options::options_description& get_options_description(void)const;

      //! Return the description of the command line options.
      inline boost::program_options::options_description& get_options_description(void);

      //! Check that the parsed options are valid for this loader.
      inline bool is_valid_options(std::string& message)const;

      //! @}
      //! \name Output Prefix
      //! @{
    
    private:

      //! Construct the output prefix of this loader for one file name.
      inline std::string get_output_prefix(const std::string& file_name)const;
    
    public:

      //! Access to the output prefix of this loader.
      inline std::string get_output_prefix(void)const;

      //! @}
      //! \name Parameters
      //! @{
    
    public:

      //! Return the name of the input file when only one is given.
      inline const std::string& get_input_file_name(void)const;

      //! Return the name of the ith input file.
      inline const std::string& get_input_file_name(unsigned i)const;

      //! Return the number of the model used in the PDB files.
      inline unsigned get_model_number(void)const;

      //! Check that water molecules are loaded.
      inline bool is_loaded_water(void)const;

      //! Check that hydrogen are loaded.
      inline bool is_loaded_hydrogen(void)const;

      //! Return the radius of the water probe in the Solvent Accessible Model.
      inline double get_radius_of_water_probe(void)const;

      //! Return the file name of the new Atomic Group Radii file.
      inline const std::string& get_atomic_group_radii_filename(void)const;

      //! @}
      //! \name Data Management
      //! @{
    
    private:

      //! Build two ESBTL systems, the first one containing all not water atoms, the second containing all water atoms.
      inline bool build(const std::string& pdb_filename, std::vector<ESBTLMolecularSystem>& systems);

      //! Build the ESBTL systems where each system is specified by labels in the range [begin, end).
      template <class InputIterator>
      inline bool build(const std::string& pdb_filename, InputIterator begin, InputIterator end, std::vector<ESBTLMolecularSystem>& systems);
    
    public:

      //! Number of loaded PDB files.
      inline unsigned get_number_of_data(void)const;

      //! ith container of ESBTL molecular systems corresponding to the ith loaded PDB file (const).
      inline const std::vector<ESBTLMolecularSystem>& get_data(unsigned i)const;

      //! ith container of ESBTL molecular systems corresponding to the ith loaded PDB file.
      inline std::vector<ESBTLMolecularSystem>& get_data(unsigned i);

      //! Container of ESBTL molecular systems (use only if one input file was provided) (const).
      inline const std::vector<ESBTLMolecularSystem>& get_data(void)const;

      //! Container of ESBTL molecular systems (use only if one input file was provided).
      inline std::vector<ESBTLMolecularSystem>& get_data(void);

      //! Build two ESBTL systems per file, the first one containing all not water atoms, the second containing all water atoms.
      inline bool build(void);

      //! fore each PDB file, build the ESBTL systems where each system is specified by labels in the range [begin, end).
      template <class InputIterator>
      inline bool build(InputIterator begin, InputIterator end);

      //! Print high level statistics on the loaded PDB files.
      inline void statistics(std::ostream& out, bool verbose = true);

      //! @}

    };//end class T_PDB_file_loader

    //Implementation

    template <class ESBTLMolecularSystem, class PDBLineSelector, class PDBLineFormat>
    struct T_PDB_file_loader<ESBTLMolecularSystem, PDBLineSelector, PDBLineFormat>::
      Is_loaded_atom
    {
      bool m_load_water;

      bool m_load_hydrogen;

      bool m_load_heteroatom;

      inline Is_loaded_atom(bool load_water, bool load_hydrogen, bool load_heteroatom)
	: m_load_water(load_water),
	  m_load_hydrogen(load_hydrogen),
	  m_load_heteroatom(load_heteroatom)
      {
      }

      template <class Atom>
      inline  bool operator()(const Atom& atom)const
      {
	if(ESBTL::is_hydrogen(atom))
	  return this->m_load_hydrogen;
	else if(ESBTL::is_water(atom))
	  return this->m_load_water;
	else if(atom.first.is_hetatm())
	  return this->m_load_heteroatom;

	return true;
      }
    };//end struct Is_loaded_atom

    template <class ESBTLMolecularSystem, class PDBLineSelector, class PDBLineFormat>
    T_PDB_file_loader<ESBTLMolecularSystem, PDBLineSelector, PDBLineFormat>::
    T_PDB_file_loader(void)
      : m_description("PDB loader")
    {
      this->m_description.add_options()
	("filename,f",
	 boost::program_options::value<std::vector<std::string> >(&this->m_file_names), 
	 "PDB file name")

	("filename-list",
	 boost::program_options::value<std::string>(&this->m_file_name_list)->default_value(""), 
	 "File containing a list of PDB files")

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
	 boost::program_options::value<unsigned>(&this->m_occupancy_mode)->default_value(1), 
	 "Selecting policy to select atoms with occupancy not equal to 1.\nAllowed values are:\n -p 1 (all, default) \n -p 2 (forbbiden)\n -p 3 (none)\n -p 4 (max)\n -p 5 (min)\n")

	("B-factor-limit,B",
	 boost::program_options::value<double>(&this->m_water_B_factor_limit)->default_value(80),
	 "Filtering on temperature factors; default max value is 80.")

	("radius-water,r", 
	 boost::program_options::value<double>(&this->m_radius_water)->default_value(1.4), 
	 "Radius of the water probe in SAS model")

	("model-number,m", 
	 boost::program_options::value<unsigned>(&this->m_model_number)->default_value(1), 
	 "Number of the model to consider in the PDB");

      ("atomic-group-radii", 
       boost::program_options::value<std::string>(&this->m_atomic_group_radii_filename)->default_value(""), 
       "Filename defining the atomic group radii to use");
  
    }

    template <class ESBTLMolecularSystem, class PDBLineSelector, class PDBLineFormat>
    T_PDB_file_loader<ESBTLMolecularSystem, PDBLineSelector, PDBLineFormat>::
    ~T_PDB_file_loader(void)
    {
      for(unsigned i = 0; i < this->m_systems.size(); i++)
	delete this->m_systems[i];
      this->m_systems.clear();
    }

    template <class ESBTLMolecularSystem, class PDBLineSelector, class PDBLineFormat>
    unsigned
    T_PDB_file_loader<ESBTLMolecularSystem, PDBLineSelector, PDBLineFormat>::
    get_model_number(void)const
    {
      return this->m_model_number;
    }

    template <class ESBTLMolecularSystem, class PDBLineSelector, class PDBLineFormat>
    bool
    T_PDB_file_loader<ESBTLMolecularSystem, PDBLineSelector, PDBLineFormat>::
    is_loaded_water(void)const
    {
      return this->m_load_water;
    }

    template <class ESBTLMolecularSystem, class PDBLineSelector, class PDBLineFormat>
    bool
    T_PDB_file_loader<ESBTLMolecularSystem, PDBLineSelector, PDBLineFormat>::
    is_loaded_hydrogen(void)const
    {
      return this->m_load_hydrogens;
    }

    template <class ESBTLMolecularSystem, class PDBLineSelector, class PDBLineFormat>
    double
    T_PDB_file_loader<ESBTLMolecularSystem, PDBLineSelector, PDBLineFormat>::
    get_radius_of_water_probe(void)const
    {
      return this->m_radius_water;
    }

    template <class ESBTLMolecularSystem, class PDBLineSelector, class PDBLineFormat>
    const std::string&
    T_PDB_file_loader<ESBTLMolecularSystem, PDBLineSelector, PDBLineFormat>::
    get_atomic_group_radii_filename(void)const
    {
      return this->m_atomic_group_radii_filename;
    }

    template <class ESBTLMolecularSystem, class PDBLineSelector, class PDBLineFormat>
    const std::string&
    T_PDB_file_loader<ESBTLMolecularSystem, PDBLineSelector, PDBLineFormat>::
    get_input_file_name(void)const
    {
      if(this->m_file_name_list.compare("") != 0)
	return this->m_file_name_list;
      else
	{
	  assert(this->m_file_names.size() == 1);
	  return this->m_file_names.front();
	}
    }

    template <class ESBTLMolecularSystem, class PDBLineSelector, class PDBLineFormat>
    const std::string&
    T_PDB_file_loader<ESBTLMolecularSystem, PDBLineSelector, PDBLineFormat>::
    get_input_file_name(unsigned i)const
    {
      assert(i < this->m_files_names.size());
      return this->m_file_names[i];
    }

    template <class ESBTLMolecularSystem, class PDBLineSelector, class PDBLineFormat>
    unsigned
    T_PDB_file_loader<ESBTLMolecularSystem, PDBLineSelector, PDBLineFormat>::
    get_number_of_data(void)const
    {
      return this->m_systems.size();
    }

    template <class ESBTLMolecularSystem, class PDBLineSelector, class PDBLineFormat>
    const std::vector<ESBTLMolecularSystem>&
    T_PDB_file_loader<ESBTLMolecularSystem, PDBLineSelector, PDBLineFormat>::
    get_data(unsigned i)const
    {
      assert(i < this->get_number_of_data());
      return *this->m_systems[i];
    }

    template <class ESBTLMolecularSystem, class PDBLineSelector, class PDBLineFormat>
    std::vector<ESBTLMolecularSystem>&
    T_PDB_file_loader<ESBTLMolecularSystem, PDBLineSelector, PDBLineFormat>::
    get_data(unsigned i)
    {
      assert(i < this->get_number_of_data());
      return *this->m_systems[i];
    }

    template <class ESBTLMolecularSystem, class PDBLineSelector, class PDBLineFormat>
    const std::vector<ESBTLMolecularSystem>&
    T_PDB_file_loader<ESBTLMolecularSystem, PDBLineSelector, PDBLineFormat>::
    get_data(void)const
    {
      assert(this->get_number_of_data() == 1);
      return *this->m_systems.front();
    }

    template <class ESBTLMolecularSystem, class PDBLineSelector, class PDBLineFormat>
    std::vector<ESBTLMolecularSystem>&
    T_PDB_file_loader<ESBTLMolecularSystem, PDBLineSelector, PDBLineFormat>::
    get_data(void)
    {
      assert(this->get_number_of_data() == 1);
      return *this->m_systems.front();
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
    std::string
    T_PDB_file_loader<ESBTLMolecularSystem, PDBLineSelector, PDBLineFormat>::
    get_output_prefix(const std::string& file_name)const
    {
      std::ostringstream prefix_oss;
      int i = file_name.find_last_of('/');
      if(i == std::string::npos) i = 0;
      else i+=1;
      int j = file_name.find_last_of('.');
      if(j == std::string::npos)  j = file_name.size();
      std::string sub_file_name = file_name.substr(i, j - i);
      prefix_oss << "_f_" << sub_file_name << "_";

      return prefix_oss.str();
    }

    template <class ESBTLMolecularSystem, class PDBLineSelector, class PDBLineFormat>
    std::string
    T_PDB_file_loader<ESBTLMolecularSystem, PDBLineSelector, PDBLineFormat>::
    get_output_prefix(void)const
    {
      std::ostringstream prefix_oss;
      if(this->m_file_name_list.compare("") != 0)
	prefix_oss << this->get_output_prefix(this->m_file_name_list);
      else
	for(unsigned i = 0; i < this->m_file_names.size(); i++)
	  prefix_oss << this->get_output_prefix(this->m_file_names[i]);
	      
      if(this->m_load_water)
	prefix_oss << "_w_";
      if(this->m_load_extra)
	prefix_oss << "_X_";
      if(this->m_load_hydrogens)
	prefix_oss << "_hydrogens_";
      if(this->m_alternate_selected != ' ')
	prefix_oss << "_a_" << this->m_alternate_selected << "_";
      if(this->m_occupancy_mode > 1)
	prefix_oss << "_p_" << this->m_occupancy_mode << "_";
      if(this->m_water_B_factor_limit != 80)
	prefix_oss << "_B_" << this->m_water_B_factor_limit << "_";

      if(this->m_radius_water != 1.4)
	{
	  std::ostringstream oss;
	  oss << this->m_radius_water;
	  std::string radius = oss.str();
	  int i = radius.find_first_of('.');
	  if(i != std::string::npos)
	    radius = radius.replace(i, 1, "_dot_");
	  prefix_oss << "_r_" << radius << "_";
	}

      if(this->m_atomic_group_radii_filename.compare("") != 0)
	{
	  int i = this->m_atomic_group_radii_filename.find_last_of('/');
	  if(i == std::string::npos) i = 0;
	  else i+=1;
	  int j = this->m_atomic_group_radii_filename.find_last_of('.');
	  if(j == std::string::npos)  j = this->m_atomic_group_radii_filename.size();
	  std::string sub_file_name = this->m_atomic_group_radii_filename.substr(i, j - i);
	  prefix_oss << "_atomic_group_radii_" << sub_file_name << "_";
	}

      return prefix_oss.str();
    }

    template <class ESBTLMolecularSystem, class PDBLineSelector, class PDBLineFormat>
    bool
    T_PDB_file_loader<ESBTLMolecularSystem, PDBLineSelector, PDBLineFormat>::
    is_valid_options(const std::string& file_name, std::string& message)const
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
    is_valid_options(std::string& message)const
    {
      std::ostringstream oss;
      oss << "Error: ";
     
      if(this->m_file_name_list.compare("") != 0 && this->m_file_names.size() > 0)
	{
	  oss << " You cannot specify a file name list, and PDB file names at the same time.";
	  message = oss.str();
	  return false;
	}


      if(this->m_file_name_list.compare("") != 0)
	{
	  if(!this->is_valid_options(this->m_file_name_list, message))
	    return false;
	}
      else
	for(unsigned i = 0; i < this->m_file_names.size(); i++)
	  if(!this->is_valid_options(this->m_file_names[i], message))
	    return false;

      if(this->m_occupancy_mode > 5)
	{
	  oss << " You have to specify a valid occupancy mode.";
	  message = oss.str();
	  return false;
	}

      if(this->m_water_B_factor_limit <= 0)
	{
	  oss << " You have to specify a positive temperature factor.";
	  message = oss.str();
	  return false;
	}

      if(this->m_atomic_group_radii_filename.compare("") != 0)
	{
	  std::ifstream in(this->m_atomic_group_radii_filename.c_str());
	  if(!in.is_open())
	    {
	      oss << "Cannot open " << this->m_atomic_group_radii_filename << " .";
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
    build(const std::string& pdb_filename, std::vector<ESBTLMolecularSystem>& systems)
    {
      PDB_line_selector_one_system selector(Is_loaded_atom(this->m_load_water, this->m_load_hydrogens, this->m_load_extra));
      All_atom_system_builder system_builder(systems, selector.max_nb_systems());
      ESBTL::Line_reader_with_info<PDBLineFormat, PDB_line_selector_one_system, All_atom_system_builder> reader(selector,system_builder);
      bool reading_ok;
      switch((Occ_pol)this->m_occupancy_mode)
	{
	case OP_FORBIDDEN: 
	  reading_ok = reader.template read<ESBTL::ASCII>(pdb_filename,
							  No_occupancy_policy(),
							  this->m_alternate_selected);
	  break;
	case OP_ALL:
	  reading_ok = reader.template read<ESBTL::ASCII>(pdb_filename,
							  Accept_all_occupancy_policy(),
							  this->m_alternate_selected);
	  break;      
	case OP_NONE:
	  reading_ok = reader.template read<ESBTL::ASCII>(pdb_filename,
							  Accept_none_occupancy_policy(),
							  this->m_alternate_selected);
	  break;
	case OP_MAX:
	  reading_ok = reader.template read<ESBTL::ASCII>(pdb_filename,
							  Max_occupancy_policy(),
							  this->m_alternate_selected);
	  break;
	case OP_MIN:
	  reading_ok = reader.template read<ESBTL::ASCII>(pdb_filename,
							  Min_occupancy_policy(),
							  this->m_alternate_selected);
	  break;
	}

      this->m_atm_discarded.push_back(reader.atm_discarded);
      this->m_htm_discarded.push_back(reader.htm_discarded);
      this->m_h_discarded.push_back(reader.h_discarded);
      this->m_hoh_discarded.push_back(reader.hoh_discarded);

      return reading_ok;
    }

    template <class ESBTLMolecularSystem, class PDBLineSelector, class PDBLineFormat>
    template <class InputIterator>
    bool
    T_PDB_file_loader<ESBTLMolecularSystem, PDBLineSelector, PDBLineFormat>::
    build(const std::string& pdb_filename, InputIterator begin, InputIterator end, std::vector<ESBTLMolecularSystem>& systems)
    {
      if(std::distance(begin, end) == 0)
	return this->build(pdb_filename, systems);
      PDBLineSelector selector(begin, end, 
			       this->m_load_water, this->m_load_extra, 
			       this->m_water_B_factor_limit, this->m_load_hydrogens);
      All_atom_system_builder system_builder(systems, selector.max_nb_systems());
      ESBTL::Line_reader_with_info<PDBLineFormat,PDBLineSelector,All_atom_system_builder> reader(selector,system_builder);
      bool reading_ok;
      switch((Occ_pol)this->m_occupancy_mode)
	{
	case OP_FORBIDDEN: 
	  reading_ok = reader.template read<ESBTL::ASCII>(pdb_filename,
							  No_occupancy_policy(),
							  this->m_alternate_selected);
	  break;
	case OP_ALL:
	  reading_ok = reader.template read<ESBTL::ASCII>(pdb_filename,
							  Accept_all_occupancy_policy(),
							  this->m_alternate_selected);
	  break;      
	case OP_NONE:
	  reading_ok = reader.template read<ESBTL::ASCII>(pdb_filename,
							  Accept_none_occupancy_policy(),
							  this->m_alternate_selected);
	  break;
	case OP_MAX:
	  reading_ok = reader.template read<ESBTL::ASCII>(pdb_filename,
							  Max_occupancy_policy(),
							  this->m_alternate_selected);
	  break;
	case OP_MIN:
	  reading_ok = reader.template read<ESBTL::ASCII>(pdb_filename,
							  Min_occupancy_policy(),
							  this->m_alternate_selected);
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

      if(this->m_file_name_list.compare("") != 0)
	{
	  std::ifstream in(this->m_file_name_list.c_str());
	  while(!in.eof() && reading_ok)
	    {
	      std::string pdb_filename;
	      in >> pdb_filename;
	      if(in.eof())
		continue;
	      this->m_file_names.push_back(pdb_filename);
	      this->m_systems.push_back(new std::vector<ESBTLMolecularSystem>());
	      if(!this->build(pdb_filename, *this->m_systems.back()))
		reading_ok = false;
	    }
	  in.close();
	}
      else
	for(unsigned i = 0; i < this->m_file_names.size(); i++)
	{
	  std::ifstream in(this->m_file_names[i].c_str());
	  this->m_systems.push_back(new std::vector<ESBTLMolecularSystem>());
	  if(!this->build(this->m_file_names[i], *this->m_systems.back()))
	    reading_ok = false;
	  in.close();
	}

      return reading_ok;
    }

    template <class ESBTLMolecularSystem, class PDBLineSelector, class PDBLineFormat>
    template <class InputIterator>
    bool
    T_PDB_file_loader<ESBTLMolecularSystem, PDBLineSelector, PDBLineFormat>::
    build(InputIterator begin, InputIterator end)
    {
      for(unsigned i = 0; i < this->m_systems.size(); i++)
	delete this->m_systems[i];
      this->m_systems.clear();
      bool reading_ok = true;

      if(this->m_file_name_list.compare("") != 0)
	{
	  std::ifstream in(this->m_file_name_list.c_str());
	  while(!in.eof() && reading_ok)
	    {
	      std::string pdb_filename;
	      in >> pdb_filename;
	      if(in.eof())
		continue;
	      this->m_file_names.push_back(pdb_filename);
	      this->m_systems.push_back(new std::vector<ESBTLMolecularSystem>());
	      if(!this->build(pdb_filename, begin, end, *this->m_systems.back()))
		reading_ok = false;
	    }
	  in.close();
	}
      else
	for(unsigned i = 0; i < this->m_file_names.size(); i++)
	{
	  std::ifstream in(this->m_file_names[i].c_str());
	  this->m_systems.push_back(new std::vector<ESBTLMolecularSystem>());
	  if(!this->build(this->m_file_names[i], begin, end, *this->m_systems.back()))
	    reading_ok = false;
	  in.close();
	}

      return reading_ok;
    }

    template <class ESBTLMolecularSystem, class PDBLineSelector, class PDBLineFormat>
    void
    T_PDB_file_loader<ESBTLMolecularSystem, PDBLineSelector, PDBLineFormat>::
    statistics(std::ostream& out, bool verbose)
    {
      out << "Number of loaded PDB files: " << this->get_number_of_data() << std::endl;
      out << "Details for each file:" << std::endl;

      for(unsigned i = 0; i < this->get_number_of_data(); i++)
	{
	  out << "-- file " << (i+1) << ":" << std::endl;
      
	  for(unsigned j = 0; j < this->get_data(i).size(); j++)
	    {
	      out << "-- -- system " << (j+1) << " (number of atoms per system):";
	      for(unsigned k = 1; k <= this->get_data(i)[j].number_of_models(); k++)
		if(this->get_data(i)[j].has_model(k))
		  out << " " << std::distance
		    (this->get_data(i)[j].get_or_create_model(k).atoms_begin(),
		     this->get_data(i)[j].get_or_create_model(k).atoms_end());
	      out << std::endl;
	    }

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
