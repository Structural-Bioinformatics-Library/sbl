#ifndef _SBL_MODELS_RADIUS_ANNOTATOR_FOR_ATOMS_HPP_
#define _SBL_MODELS_RADIUS_ANNOTATOR_FOR_ATOMS_HPP_

/** \file Radius_annotator_for_atoms.hpp
   \brief Model of ParticleAnnotator for attributing a radius to an atom.
   \author Tom Dreyfus
   \details 
   <b>Namespace</b>: None\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :  

   \li ESBTL

   \li CGAL

   \li boost/serialization
*/

#ifndef _BOOST_PROGRAM_OPTIONS_HPP_
#define _BOOST_PROGRAM_OPTIONS_HPP_
#include <boost/program_options.hpp>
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

//! \cond
using namespace boost::serialization;
//! \endcond

namespace SBL
{

  namespace Models
  {

    //List of classes
    template <class SetRadius, class NT>
    struct T_Radius_annotator_for_atoms;

    /**
       \addPackageInternalComponent{ParticleAnnotators,
   
       \struct Radius_annotator_for_atoms

       \brief Model of ParticleAnnotator for attributing a radius to an atom.

       \tparam SetRadius Functor taking a particle and a radius and setting the radius to the particle.

       \tparam NT Number type used for representing the radius.
       }
    */
    template <class SetRadius, class NT = double>
    struct T_Radius_annotator_for_atoms
    {

    public:

      typedef T_Radius_annotator_for_atoms<NT> Self;
      
      typedef NT                               FT;

      enum Field_type
	{
	  NO_FIELD_TYPE,
	  ANNOTATED_NAME_FIELD_TYPE
	};

    private:

      std::string               m_radii_file_name;

      std::map<std::string, FT> m_radii_map;

      Field_type                m_field_type;

    public:

      inline T_Radius_annotator_for_atoms(void)
	: m_field_type(NO_FIELD_TYPE)
      {
      }

      inline bool set_options(boost::program_options::options_description& options)
      {
	options.add_options()
	  ("aomtic-group-radii",boost::program_options::value<std::string>(&this->m_radii_file_name),"Atomic group radii file name");
	return true;
      }

      inline bool check_options(std::string& message)const
      {
	std::ifstream in(this->m_radii_file_name.c_str());
	if(!in.is_open())
	  {
	    message = "Error: cannot open atomic group radii file: " + this->m_radii_file_name;
	    return false;
	  }
	else
	  in.close();
	return true;
      }

      inline std::string get_output_prefix(void)const
      {
	boost::filesystem::path path(this->m_radii_file_name);
	std::ostringstream prefix_oss;
	prefix_oss << "_atomic_group_radii_"  << path.stem().string() << "_";
	return prefix_oss.str();
      }

      inline bool load(bool verbose, std::ostream& out)
      {
	std::ifstream in(this->m_radii_file_name.c_str());
	std::string field;
	in >> field;
	if(field.compare("annotated_name") == 0)
	  this->m_field_type = ANNOTATED_NAME_FIELD_TYPE;
	else
	  assert(false);

	while(!in.eof())
	  {
	    std::string name;
	    FT          radius;
	    in >> name;
	    if(in.eof())
	      continue;
	    in >> radius;
	    this->m_radii_map.insert(std::make_pair(name, radius));
	  }
	in.close();
	return true;
      }

      const FT& operator[](const std::string& name)const
      {
	assert(this->m_radii_map.find(name) != this->m_radii_map.end());
	return this->m_radii_map.find(name)->second;
      }

      template <class Particle>
      void operator()(Particle& p)const
      {
	switch(this->m_field_type)
	  {
	   
	  case ANNOTATED_NAME_FIELD_TYPE:  SetRadius()(p, (*this)[p.annotated_name()]); break;
	  case NO_FIELD_TYPE: assert(false); break;
	  }
      }

    };

  }//end namespace Models

}//end namespace SBL

#endif
