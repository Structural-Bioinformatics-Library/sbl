#ifndef _SBL_MODELS_PDB_FILE_LOADER_HPP_
#define _SBL_MODELS_PDB_FILE_LOADER_HPP_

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
       \addPackageComponent{FileLoader,
     
       \class T_PDB_file_loader
     
       \brief Generic application allowing to load a PDB file into molecular systems.

       \details The different options are:

       \li Possibility to discard or not the hydrogen atoms (discarded by default) are discarded\, see
       \refdef{def-atomic-group-radii\, atomic group radii}.

       \li Possibility to select atoms following their occupancy
       factor. By default\, the atoms are loaded regardless their
       occupancy factor.

       \li In case of alternates\, the first occurrence is the one selected. 

       \li if several models of the structure coexist\, which one do we consider.

       \li the radii of particles (e.g: the radii of atoms\, the radius
       of the water probe\, if any) 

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

    private:

      struct Is_loaded_atom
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

      typedef ESBTL::Generic_line_selector<Is_loaded_atom>            PDB_line_selector_one_system;

      //! \name Attributes
      //! @{

    private:

      //input

      boost::program_options::options_description m_description;

      std::string                                 m_file_name;

      bool                                        m_load_water;

      bool                                        m_load_extra;

      bool                                        m_load_hydrogens;

      char                                        m_alternate_selected;

      unsigned                                    m_occupancy_mode;
  
      double                                      m_water_B_factor_limit;

      double                                      m_radius_water;

      unsigned                                    m_model_number;

      std::string                                 m_atomic_group_radii_filename;

      //output

      std::vector<ESBTLMolecularSystem>           m_systems;

      int                                         m_atm_discarded;

      int                                         m_htm_discarded;

      int                                         m_hoh_discarded;

      int                                         m_h_discarded;

      //! @}
      //! \name Constructors
      //! @{
    
    public:

      inline T_PDB_file_loader(void);

      //! @}
      //! \name Accessors
      //! @{
    
    public:

      inline const std::string& get_input_file_name(void)const;

      inline const std::vector<ESBTLMolecularSystem>& get_data(void)const;

      inline std::vector<ESBTLMolecularSystem>& get_data(void);

      inline unsigned get_model_number(void)const;

      inline bool is_loaded_water(void)const;

      inline bool is_loaded_hydrogen(void)const;

      inline double get_radius_of_water_probe(void)const;

      inline const std::string& get_atomic_group_radii_filename(void)const;

      inline const boost::program_options::options_description& get_options_description(void)const;

      inline boost::program_options::options_description& get_options_description(void);

      inline std::string get_output_prefix(void)const;

      //! @}
      //! \name Query
      //! @{
    
    public:

      inline bool is_valid_options(std::string& message)const;

      //! @}
      //! \name Methods
      //! @{
    
    public:

      //! build two ESBTL systems, the first one containing all not water atoms, the second containing all water atoms.
      inline bool build(void);

      //! build the ESBTL systems where each system is specified by labels in the range [begin, end).
      template <class InputIterator>
      inline bool build(InputIterator begin, InputIterator end);

      //! @}
      //! \name Statistics
      //! @{
    
    public:

      inline void statistics(std::ostream& out, bool verbose = true);

      //! @}

    };//end class T_PDB_file_loader

    //Implementation

    template <class ESBTLMolecularSystem, class PDBLineSelector, class PDBLineFormat>
    T_PDB_file_loader<ESBTLMolecularSystem, PDBLineSelector, PDBLineFormat>::
    T_PDB_file_loader(void)
      : m_description("PDB loader")
    {
      this->m_description.add_options()
	("filename,f",
	 boost::program_options::value<std::string>(&this->m_file_name)->default_value(""), 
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
      return this->m_file_name;
    }

    template <class ESBTLMolecularSystem, class PDBLineSelector, class PDBLineFormat>
    const std::vector<ESBTLMolecularSystem>&
    T_PDB_file_loader<ESBTLMolecularSystem, PDBLineSelector, PDBLineFormat>::
    get_data(void)const
    {
      return this->m_systems;
    }

    template <class ESBTLMolecularSystem, class PDBLineSelector, class PDBLineFormat>
    std::vector<ESBTLMolecularSystem>&
    T_PDB_file_loader<ESBTLMolecularSystem, PDBLineSelector, PDBLineFormat>::
    get_data(void)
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
    std::string
    T_PDB_file_loader<ESBTLMolecularSystem, PDBLineSelector, PDBLineFormat>::
    get_output_prefix(void)const
    {
      std::ostringstream prefix_oss;
      int i = this->m_file_name.find_last_of('/');
      if(i == std::string::npos) i = 0;
      else i+=1;
      int j = this->m_file_name.find_last_of('.');
      if(j == std::string::npos)  j = this->m_file_name.size();
      std::string sub_file_name = this->m_file_name.substr(i, j - i);
      prefix_oss << "_f_" << sub_file_name << "_";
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
    is_valid_options(std::string& message)const
    {
      std::ostringstream oss;
      oss << "Error: ";
      if(this->m_file_name.compare("") == 0)
	{
	  oss << " You have to provide a input file name.";
	  message = oss.str();
	  return false;
	}
      else
	{
	  std::ifstream in(this->m_file_name.c_str());
	  if(!in.is_open())
	    {
	      oss << "Cannot open " << this->m_file_name << " .";
	      message = oss.str();
	      return false;
	    }
	  in.close();
	}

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
    build(void)
    {
      this->m_systems.clear();
      PDB_line_selector_one_system selector(Is_loaded_atom(this->m_load_water, this->m_load_hydrogens, this->m_load_extra));
      All_atom_system_builder system_builder(this->m_systems, selector.max_nb_systems());
      ESBTL::Line_reader_with_info<PDBLineFormat, PDB_line_selector_one_system, All_atom_system_builder> reader(selector,system_builder);
      bool reading_ok;
      switch((Occ_pol)this->m_occupancy_mode)
	{
	case OP_FORBIDDEN: 
	  reading_ok = reader.template read<ESBTL::ASCII>(this->m_file_name,
							  No_occupancy_policy(),
							  this->m_alternate_selected);
	  break;
	case OP_ALL:
	  reading_ok = reader.template read<ESBTL::ASCII>(this->m_file_name,
							  Accept_all_occupancy_policy(),
							  this->m_alternate_selected);
	  break;      
	case OP_NONE:
	  reading_ok = reader.template read<ESBTL::ASCII>(this->m_file_name,
							  Accept_none_occupancy_policy(),
							  this->m_alternate_selected);
	  break;
	case OP_MAX:
	  reading_ok = reader.template read<ESBTL::ASCII>(this->m_file_name,
							  Max_occupancy_policy(),
							  this->m_alternate_selected);
	  break;
	case OP_MIN:
	  reading_ok = reader.template read<ESBTL::ASCII>(this->m_file_name,
							  Min_occupancy_policy(),
							  this->m_alternate_selected);
	  break;
	}

      this->m_atm_discarded = reader.atm_discarded;
      this->m_htm_discarded = reader.htm_discarded;
      this->m_h_discarded = reader.h_discarded;
      this->m_hoh_discarded = reader.hoh_discarded;

      return reading_ok;
    }

    template <class ESBTLMolecularSystem, class PDBLineSelector, class PDBLineFormat>
    template <class InputIterator>
    bool
    T_PDB_file_loader<ESBTLMolecularSystem, PDBLineSelector, PDBLineFormat>::
    build(InputIterator begin, InputIterator end)
    {
      if(std::distance(begin, end) == 0)
	return this->build();
      this->m_systems.clear();
      PDBLineSelector selector(begin, end, 
			       this->m_load_water, this->m_load_extra, 
			       this->m_water_B_factor_limit, this->m_load_hydrogens);
      All_atom_system_builder system_builder(this->m_systems, selector.max_nb_systems());
      ESBTL::Line_reader_with_info<PDBLineFormat,PDBLineSelector,All_atom_system_builder> reader(selector,system_builder);
      bool reading_ok;
      switch((Occ_pol)this->m_occupancy_mode)
	{
	case OP_FORBIDDEN: 
	  reading_ok = reader.template read<ESBTL::ASCII>(this->m_file_name,
							  No_occupancy_policy(),
							  this->m_alternate_selected);
	  break;
	case OP_ALL:
	  reading_ok = reader.template read<ESBTL::ASCII>(this->m_file_name,
							  Accept_all_occupancy_policy(),
							  this->m_alternate_selected);
	  break;      
	case OP_NONE:
	  reading_ok = reader.template read<ESBTL::ASCII>(this->m_file_name,
							  Accept_none_occupancy_policy(),
							  this->m_alternate_selected);
	  break;
	case OP_MAX:
	  reading_ok = reader.template read<ESBTL::ASCII>(this->m_file_name,
							  Max_occupancy_policy(),
							  this->m_alternate_selected);
	  break;
	case OP_MIN:
	  reading_ok = reader.template read<ESBTL::ASCII>(this->m_file_name,
							  Min_occupancy_policy(),
							  this->m_alternate_selected);
	  break;
	}


      this->m_atm_discarded = reader.atm_discarded;
      this->m_htm_discarded = reader.htm_discarded;
      this->m_h_discarded = reader.h_discarded;
      this->m_hoh_discarded = reader.hoh_discarded;

      return reading_ok;
    }


    template <class ESBTLMolecularSystem, class PDBLineSelector, class PDBLineFormat>
    void
    T_PDB_file_loader<ESBTLMolecularSystem, PDBLineSelector, PDBLineFormat>::
    statistics(std::ostream& out, bool verbose)
    {
      out << "Number of loaded systems: " << this->get_data().size() << std::endl;
      out << "Number of particles per system:" << std::endl;

      for(unsigned i = 0; i < this->get_data().size(); i++)
	{
	  out << "-- system " << (i+1) << ":";
	  for(unsigned j = 1; j <= this->get_data()[i].number_of_models(); j++)
	    if(this->get_data()[i].has_model(j))
	      out << " " << std::distance
		(this->get_data()[i].get_or_create_model(j).atoms_begin(),
		 this->get_data()[i].get_or_create_model(j).atoms_end());
	  out << std::endl;
	}
  
      if(verbose)
	{
	  //stats on discarded atoms / hetatoms / hydrogens
	  out << "Number of discarded atoms: " << this->m_atm_discarded << std::endl;
	  out << "Number of discarded water: " << this->m_hoh_discarded << std::endl;
	  out << "Number of discarded hydrogens: " << this->m_h_discarded << std::endl;
	  out << "Number of other discarded hetatoms: " << this->m_htm_discarded << std::endl;
	}

    }

  }//end namespace Models

}//end namespace SBL

#endif
