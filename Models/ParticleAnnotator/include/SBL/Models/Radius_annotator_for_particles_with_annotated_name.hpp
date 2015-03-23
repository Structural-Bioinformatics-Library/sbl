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
#ifndef _SBL_MODELS_RADIUS_ANNOTATOR_FOR_PARTICLES_WITH_ANNOTATED_NAME_HPP_
#define _SBL_MODELS_RADIUS_ANNOTATOR_FOR_PARTICLES_WITH_ANNOTATED_NAME_HPP_

/** \file Radius_annotator_for_particles_with_annotated_name.hpp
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

#ifndef _SBL_MODULES_LOADER_BASE_HPP_
#include <SBL/Modules/Loader_base.hpp>
#endif

#ifndef _BOOST_FILESYSTEM_HPP_
#define _BOOST_FILESYSTEM_HPP_
#include <boost/filesystem.hpp>
#endif

#ifndef _BOOST_SERIALIZATION_SERIALIZATION_HPP_
#define _BOOST_SERIALIZATION_SERIALIZATION_HPP_
#include <boost/serialization/serialization.hpp>
#endif

#ifndef _BOOST_SERIALIZATION_NVP_HPP_
#define _BOOST_SERIALIZATION_NVP_HPP_
#include <boost/serialization/nvp.hpp>
#endif

#ifndef _STL_STRING_
#define _STL_STRING_
#include <string>
#endif

#ifndef _STL_MAP_
#define _STL_MAP_
#include <map>
#endif

#ifndef _SBL_MODELS_DEFAULT_RADII_FOR_PARTICLES_WITH_ANNOTATED_NAME_HPP_
#include <SBL/Models/Default_radii_for_particles_with_annotated_name.hpp>
#endif

#ifndef _SBL_IO_VMD_DRAWER_HPP_
#include <SBL/IO/VMD_drawer.hpp>
#endif

#ifndef _SBL_IO_PYMOL_DRAWER_HPP_
#include <SBL/IO/PyMOL_drawer.hpp>
#endif

namespace SBL
{

  namespace Models
  {

    //List of classes
    template <class FT, class AnnotationsBase> struct  T_Name_and_radius_annotations;
    class Radius_annotator_for_particles_with_annotated_name_setter_default;
    template <class NT, class SetRadius>
    struct T_Radius_annotator_for_particles_with_annotated_name;

    /**
       \sbl_add_package_internal_class{ParticleAnnotator,
   
       \struct T_Name_and_radius_annotations

       \brief Base annotations for a default atom (name and radius).

       \details This way is used for the user to be able to specify
       any kind of annotaiton regardless the radius and name. These
       annotations will be always available for annotated particles
       (Default and Coarse). If no other annotation is specified\, the
       partial template specialization overide the inheritence from void.

       }
    */
    template <class FT, class AnnotationsBase>
    struct T_Name_and_radius_annotations : public AnnotationsBase
    {
      FT          radius;
      std::string name;
    };//end struct T_Name_and_radius_annotations
    template <class FT>
    struct T_Name_and_radius_annotations<FT, void>
    {
      FT          radius;
      std::string name;
    };//end struct T_Name_and_radius_annotations


    /**
       \sbl_add_package_internal_class{ParticleAnnotator, 
       \class Radius_annotator_for_particles_with_annotated_name_setter_default

       \brief Default radius setter\, using the method set_radius of the input particle.
       }
    */
    class Radius_annotator_for_particles_with_annotated_name_setter_default
    {
    public:
      template <class Particle, class FT>
      inline void operator()(Particle& p, const FT& radius)const
      {
	p.get_annotations().radius = radius;
      }
    };

    /**
       \sbl_add_package_main_class{ParticleAnnotator, Radius_annotator_for_particles_with_annotated_name,
       Model of ParticleAnnotator for attributing a radius to an atom.,

       \tparam SetRadius Functor taking a particle and a radius and setting the radius to the particle.

       \details By default, radii are provided for atoms with van der
       Walls group radii, or for pseudo-atoms representing
       readies. The following radii are provided for atoms:

       \li Cali 1.87

       \li Caro 1.76

       \li Cpep 1.76

       \li Nhbd 1.65

       \li Naro 1.65

       \li NchP 1.50

       \li Ohbd 1.4

       \li Opep 1.4

       \li OchM 1.4

       \li Owat 1.4

       \li Sh   1.85

       \li Pdna 1.9

       \li Opd  1.4

       \li Orib 1.4

       \li Unk  2.0

       and for pseudo-atoms:

       \li ALA 2.75

       \li VAL 3.25

       \li LEU 3.45

       \li ILE 3.45

       \li CYS 2.95

       \li MET 3.4 

       \li MSE 3.4  

       \li PRO 3.15

       \li PHE 3.675

       \li TYR 3.7

       \li TRP 3.85

       \li ASP 3.15

       \li ASN 3.2

       \li GLU 3.35

       \li GLN 3.35

       \li HIS 3.4

       \li SER 2.85

       \li THR 3.15

       \li ARG 3.675

       \li LYS 3.45

       \li GLY 2.5

       \tparam NT Number type used for representing the radius.

       \tparam SetRadius Functor setting the radius of an inpu particle
       }
    */
    template <class NT = double, class SetRadius = Radius_annotator_for_particles_with_annotated_name_setter_default>
    struct T_Radius_annotator_for_particles_with_annotated_name : public SBL::Modules::Loader_base
    {

    public:

      typedef T_Radius_annotator_for_particles_with_annotated_name<NT, SetRadius> Self;

      typedef SBL::Modules::Loader_base                                           Base;
      
      typedef NT                                                                  FT;

      enum Field_type
	{
	  NO_FIELD_TYPE,
	  ANNOTATED_NAME_FIELD_TYPE
	};

    private:

      static std::string        s_radii_file_name;

      //! Radius of the water probe for Solvent Accessible Models.
      static FT                 s_radius_water;

      std::map<std::string, FT> m_radii_map;

      Field_type                m_field_type;

    public:

      inline T_Radius_annotator_for_particles_with_annotated_name(void)
	: Base(),
	  m_field_type(NO_FIELD_TYPE)
      {
      }

      inline ~T_Radius_annotator_for_particles_with_annotated_name(void)
      {
      }

      inline bool set_options(boost::program_options::options_description& options)const
      {
	options.add_options()
	  ("atomic-group-radii",boost::program_options::value<std::string>(&Self::s_radii_file_name),"Atomic group radii file name")
	  ("radius-water", 
	   boost::program_options::value<double>(&Self::s_radius_water)->default_value(1.4), 
	   "Radius of the water probe for SAS model (default is 1.4).");
	return true;
      }

      inline boost::program_options::options_description add_options(void)const
      {
	boost::program_options::options_description options("Radius Annotator");
	this->set_options(options);
	return options;
      }

      inline bool check_options(std::string& message)const
      {
	if(Self::s_radii_file_name.compare("") != 0)
	  {
	    std::ifstream in(Self::s_radii_file_name.c_str());
	    if(!in.is_open())
	      {
		message = "Error: cannot open atomic group radii file: " + Self::s_radii_file_name;
		return false;
	      }
	    else
	      in.close();
	  }
	
	if(Self::s_radius_water < 0)
	  {
	    std::ostringstream oss;
	    oss << "Error: radius of the water probe should be non negative: " << Self::s_radius_water;
	    message = oss.str();
	    return false;
	  }
	return true;
      }

      inline std::string get_output_prefix(void)const
      {
	boost::filesystem::path path(Self::s_radii_file_name);
	std::ostringstream prefix_oss;
	prefix_oss << "_atomic_group_radii_"  << path.stem().string() << "_";
	return prefix_oss.str();
      }

      inline bool load(bool verbose, std::ostream& out)
      {
	if(Self::s_radii_file_name.compare("") == 0)
	  {
	    this->m_field_type = ANNOTATED_NAME_FIELD_TYPE;
	    Default_radii_for_particles_with_annotated_name()(this->m_radii_map);

	    return true;
	  }

	std::ifstream in(Self::s_radii_file_name.c_str());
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

      inline std::string get_name(void)const
      { 
	return "SBL::Models::T_Radius_annotator_for_particles_with_annotated_name";
      }

      FT operator[](const std::string& name)const
      {
	assert(this->m_radii_map.find(name) != this->m_radii_map.end());
	return Self::s_radius_water + this->m_radii_map.find(name)->second;
      }

      template <class Particle>
      void operator()(Particle& p)const
      {
	switch(this->m_field_type)
	  {
	   
	  case ANNOTATED_NAME_FIELD_TYPE:  SetRadius()(p, (*this)[p.get_annotations().name]); break;
	  case NO_FIELD_TYPE: assert(false); break;
	  }
      }

    };
    
    template <class NT, class SetRadius>
    std::string
    T_Radius_annotator_for_particles_with_annotated_name<NT, SetRadius>::s_radii_file_name = "";
    
    template <class NT, class SetRadius>
    NT
    T_Radius_annotator_for_particles_with_annotated_name<NT, SetRadius>::s_radius_water = 1.4;

  }//end namespace Models

}//end namespace SBL


namespace boost
{
  namespace serialization
  {
    template <class Archive, class FT, class AnnotationsBase>
    void serialize(Archive& ar, SBL::Models::T_Name_and_radius_annotations<FT, AnnotationsBase>& annotations, boost::serialization::version_type version)
    {
      boost::serialization::serialize(ar, boost::serialization::base_object<AnnotationsBase>(annotations), version);
      ar & boost::serialization::make_nvp("radius", annotations.radius);
      ar & boost::serialization::make_nvp("name", annotations.name);
    }
    template <class Archive, class FT>
    void serialize(Archive& ar, SBL::Models::T_Name_and_radius_annotations<FT, void>& annotations, boost::serialization::version_type version)
    {
      ar & boost::serialization::make_nvp("radius", annotations.radius);
      ar & boost::serialization::make_nvp("name", annotations.name);
    }
  }
}

#endif
