#ifndef _SBL_MODELS_SOLVATION_ANNOTATOR_FOR_ATOMS_HPP_
#define _SBL_MODELS_SOLVATION_ANNOTATOR_FOR_ATOMS_HPP_

/** \file Solvation_parameter_annotator_for_atoms.hpp
   \brief Model of ParticleAnnotator for attributing a solvation parameter to an atom.
   \author Simon Marillet
   \details 
   <b>Namespace</b>: None\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :  

   \li ESBTL

   \li CGAL

   \li boost/serialization
*/

#ifndef _SBL_MODULES_LOADER_BASE_HPP_
#include <SBL/Modules/Loader_base.hpp>
#endif

#ifndef _BOOST_FILESYSTEM_HPP_
#define _BOOST_FILESYSTEM_HPP_
#include <boost/filesystem.hpp>
#endif

#ifndef _STL_STRING_
#define _STL_STRING_
#include <string>
#endif

#ifndef _STL_MAP_
#define _STL_MAP_
#include <map>
#endif

#ifndef _SBL_MODELS_DEFAULT_SOLVATION_PARAMETERS_FOR_ATOMS_HPP_
#include "Default_solvation_parameters_for_atoms.hpp"
#endif

namespace SBL
{

  namespace Models
  {


    //List of classes
    struct Solvation_parameter_for_atom_setter_default;
    template<class SetSolvationParameter>
    struct T_Solvation_parameter_annotator_for_atoms;

     /**
       \addPackageComponent{ParticleAnnotator, Solvation_parameter_for_atoms_setter_default,
       Default Solvation parameter setter\, using the method set_solvation_parameter of the input particle.,
       Default Solvation parameter setter\, using the method set_solvation_parameter of the input particle.
       }
    */
    struct Solvation_parameter_for_atom_setter_default
    {
      template <class Particle>
      inline void operator()(Particle& p, const double solvation_parameter)const
      {
	p.get_annotations().solvation_parameter = solvation_parameter;
      }
    };

    /**
       \addPackageInternalComponent{ParticleAnnotator,
   
       \struct T_Solvation_parameter_annotator_for_atoms

       \brief Annotator that give a solvation parameter to an atom.
       }
    */
    template<class SetSolvationParameter = Solvation_parameter_for_atom_setter_default>
    struct T_Solvation_parameter_annotator_for_atoms : public SBL::Modules::Loader_base
    {

    public:

      typedef T_Solvation_parameter_annotator_for_atoms     Self;

      typedef SBL::Modules::Loader_base  Base;

      enum Field_type
	{
	  NO_FIELD_TYPE,

	  // Cali, Caro, Opep ... See:
	  // Models/ParticleAnnotator/include/SBL/Models/default_atom_names.txt
	  ANNOTATED_NAME_AND_SOLVATION_PARAMETER_FIELD_TYPE,

	  // C, A, N ... as given in PDB files
	  ELEMENT_AND_SOLVATION_PARAMETER_FIELD_TYPE,

	  // OD1, NZ, ... as specified in PDB files
	  ATOM_NAME_AND_SOLVATION_PARAMETER_FIELD_TYPE,

	  // ARGOD1, LYSNZ, ... concatenation of the residue and atom names
	  RESIDUE_NAME_ATOM_NAME_AND_SOLVATION_PARAMETER_FIELD_TYPE
	};

    private:

      static std::string   s_solvation_parameters_file_name;

      std::map <std::string, double> m_solvation_parameters_map;

      Field_type m_field_type;

    public:

      inline T_Solvation_parameter_annotator_for_atoms (void)
	: Base(),
	  m_field_type(NO_FIELD_TYPE)
      {
      }

      inline ~T_Solvation_parameter_annotator_for_atoms(void)
      {
      }

      inline boost::program_options::options_description add_options(void)const
      {
	boost::program_options::options_description options("Solvation parameter annotator");
	options.add_options()
	  ("solvation-parameters",boost::program_options::value<std::string>(&Self::s_solvation_parameters_file_name),
	   "Solvation parameters file name");
	return options;
      }

      inline bool set_options(boost::program_options::options_description& options)const
      {
	options.add_options()
	  ("solvation-parameters",boost::program_options::value<std::string>(&Self::s_solvation_parameters_file_name),
	   "Solvation parameters file name");
	return true;
      }

      inline bool check_options(std::string& message)const
      {
	if(Self::s_solvation_parameters_file_name.compare("") == 0)
	  return true;
	std::ifstream in(Self::s_solvation_parameters_file_name.c_str());
	if(!in.is_open())
	  {
	    message = "Error: cannot open annotated names file: " + Self::s_solvation_parameters_file_name;
	    return false;
	  }
	else
	  in.close();
	return true;
      }

      inline std::string get_output_prefix(void)const
      {
	boost::filesystem::path path(Self::s_solvation_parameters_file_name);
	std::ostringstream prefix_oss;
	prefix_oss << "_solvation_parameters_"  << path.stem().string() << "_";
	return prefix_oss.str();
      }
      
      inline bool load(bool verbose, std::ostream& out)
      {
	if(Self::s_solvation_parameters_file_name.compare("") == 0)
	  {
	    this->m_field_type = ELEMENT_AND_SOLVATION_PARAMETER_FIELD_TYPE;
	    Default_solvation_parameters_for_atoms()(this->m_solvation_parameters_map);
	    return true;	  }

	std::ifstream in(Self::s_solvation_parameters_file_name.c_str());

	std::string field;
	in >> field;
	if(field.compare("annotated_name_and_solvation_parameter") == 0)
	  this->m_field_type = ANNOTATED_NAME_AND_SOLVATION_PARAMETER_FIELD_TYPE;
	else if (field.compare("element_and_solvation_parameter") == 0)
	  this->m_field_type = ELEMENT_AND_SOLVATION_PARAMETER_FIELD_TYPE;
	else if (field.compare("atom_name_and_solvation_parameter") == 0)
	  this->m_field_type = ATOM_NAME_AND_SOLVATION_PARAMETER_FIELD_TYPE;
	else if (field.compare("residue_name_atom_name_and_solvation_parameter") == 0)
	  this->m_field_type = RESIDUE_NAME_ATOM_NAME_AND_SOLVATION_PARAMETER_FIELD_TYPE;

	else
	  assert(false);

	while(!in.eof())
	  {
	    std::string annotated_name_or_element;
	    double solvation_parameter;
	    in >> annotated_name_or_element;
	    if(in.eof())
	      continue;
	    in >> solvation_parameter;
	    this->m_solvation_parameters_map.insert(std::make_pair(annotated_name_or_element, solvation_parameter));
	  }
	in.close();
	return true;
      }

      inline std::string get_name(void)const
      { 
	return "SBL::Models::T_Solvation_parameters_annotator";
      }

       double operator[](const std::string& annotated_name_or_element)const
      {
	// unknown, return default value
	if(this->m_solvation_parameters_map.find(annotated_name_or_element) == this->m_solvation_parameters_map.end())
	  return 1;
	else
	  return this->m_solvation_parameters_map.find(annotated_name_or_element)->second;
      }

      template <class Particle>
      void operator()(Particle& p)const
      {
	switch(this->m_field_type)
	  {
	  case ANNOTATED_NAME_AND_SOLVATION_PARAMETER_FIELD_TYPE: SetSolvationParameter()(p, (*this)[p.get_annotations().name]);break;
	  case ELEMENT_AND_SOLVATION_PARAMETER_FIELD_TYPE: SetSolvationParameter()(p, (*this)[p.element()]);break;
	  case ATOM_NAME_AND_SOLVATION_PARAMETER_FIELD_TYPE: SetSolvationParameter()(p, (*this)[p.atom_name()]);break;
	  case RESIDUE_NAME_ATOM_NAME_AND_SOLVATION_PARAMETER_FIELD_TYPE: SetSolvationParameter()(p, (*this)[p.residue_name() + p.atom_name()]);break;
	  case NO_FIELD_TYPE: assert(false); break;
	  }
      }

    };
    
    template<class SetSolvationParameter>
    std::string
    T_Solvation_parameter_annotator_for_atoms<SetSolvationParameter>::s_solvation_parameters_file_name = "";
    
  }//end namespace Models

}//end namespace SBL

#endif
