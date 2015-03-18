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
#ifndef _SBL_MODELS_DYNAMIC_ANNOTATOR_HPP_
#define _SBL_MODELS_DYNAMIC_ANNOTATOR_HPP_

/** \file Dynamic_annotator.hpp
   \brief Model of ParticleAnnotator for attributing any annotation to a particle.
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

#ifndef _STL_STRING_
#define _STL_STRING_
#include <string>
#endif

#ifndef _STL_MAP_
#define _STL_MAP_
#include <map>
#endif

namespace SBL
{

  namespace Models
  {
    //A file start always with the three following terms:
    //annotation-name key-type value-type

    //the annotation-name will be the name associated to the annotation when serializaing it

    //the key-type is a sequence of KEYWORDS allowing to know how to build the key from a particle

    //the value-type is a primitive type or a string, that is the type of the annotation

    //Then, all next lines are (key, value) type


    //List of classes
    template <class DynamicAnnotation>
    class T_Dynamic_annotator;
    class Dynamic_annotation_default;
    class Get_annotator_option_help_default;
    class Get_annotator_option_display_name_default;
    
    /**
       \sbl_add_package_internal_class{ParticleAnnotator, 

         \class Dynamic_annotation_default

	 \brief Default data structure representing an annotation in the dynamic context
       }
    */
    class Dynamic_annotation_default
    {
    public:
    };
    
    /**
       \sbl_add_package_main_class{ParticleAnnotator, T_Dynamic_annotator,
       Model of ParticleAnnotator for attributing any annotation to a particle dynamically.,

       }
    */
    template <class DynamicAnnotation = Dynamic_annotation_default>
    class T_Dynamic_annotator : public SBL::Modules::Loader_base
    {

    public:

      typedef T_Dynamic_annotator<DynamicAnnotation> Self;

      typedef SBL::Modules::Loader_base              Base;

      enum Key_element_type 
	{
	  CHAIN_TYPE      = 2,
	  RES_NAME_TYPE   = 3,
	  RES_ID_TYPE     = 5,
	  ATOM_ID_TYPE    = 7,
	  ATOM_NAME_TYPE  = 11,
	  ELEMENT_TYPE    = 13	  
	};

      typedef unsigned                               Key_type;

    private:

      static std::vector<std::string>          s_annotations_file_names;

      std::map<Key_type, DynamicAnnotation>    m_annotations_map;

    public:

      inline T_Dynamic_annotator(void)
	: Base()
      {
      }

      inline ~T_Dynamic_annotator(void)
      {
      }

      inline bool set_options(boost::program_options::options_description& options)const
      {
	options.add_options()
	  ("annotations-file", boost::program_options::value<std::vector<std::string> >(&Self::s_annotations_file_names), "Dynamic annotations file name");
	return true;
      }

      inline boost::program_options::options_description add_options(void)const
      {
	boost::program_options::options_description options("Dynamic annotations");
	this->set_options(options);
	return options;
      }

      inline bool check_options(std::string& message)const
      {
	if(Self::s_annotations_file_names.empty())
	  return true;
	
	for(unsigned i = 0; i < Self::s_annotations_file_names.size(); i++)
	  {
	    std::ifstream in(Self::s_annotations_file_names[i]);
	    if(!in.is_open())
	      {
		message = "Error: cannot open annotations file: " + Self::s_annotations_file_names[i];
		return false;
	      }
	    else
	      in.close();
	  }
	return true;
      }

      inline std::string get_output_prefix(void)const
      {
	std::ostringstream prefix_oss;
	
	for(unsigned i = 0; i < Self::s_annotations_file_names.size(); i++)
	  {
	    boost::filesystem::path path(Self::s_annotations_file_names[i]);
	    prefix_oss << "_annotations_file_"  << path.stem().string() << "_";
	  }
	return prefix_oss.str();
      }

      inline bool load(bool verbose, std::ostream& out)
      {
	for(unsigned i = 0; i < Self::s_annotations_file_names.size(); i++)
	  {
	    bool b = this->load(Self::s_annotations_file_name[i], verbose, out);
	    if(!b)
	      return false;
	  }
	return true;
      }

      inline bool load(const std::string& file_name, bool verbose, std::ostream& out)
      {
	if(file_name.compare("") == 0)
	  {
	    return true;
	  }

	std::ifstream in(file_name.c_str());

	std::string name;
	in >> name;

	std::string key_type;
	in >> key_type;
	std::list<Key_element_type> key_elements;
	this->make_key_elements(std::inserter(key_elements, key_elements.begin()));

	std::string value_type;
	in >> value_type;

	while(!in.eof())
	  {
	    std::string line;
	    std::getline(in, line);
	    if(line.find_first_of("##") == std::string::npos)
	      continue;


	    Key_type          key;
	    DynamicAnnotation annotation;
	    in >> key >> annotation;
	    this->m_annotations_map.insert(std::make_pair(key, annotation));
	  }
	in.close();
	return true;
      }

      inline std::string get_name(void)const
      { 
	return "SBL::Models::T_Dynamic_annotator";
      }

      template <class OutputIterator
      inline OutputIterator make_key_elements(std::string key_str, OutputIterator out)
      {
	std::size_t pos = key_str.find_first_of("-");
	while(pos != std::string::npos)
	  {
	    key_str.replace(pos, 1, " ");
	    pos = key_str.find_first_of("-");
	  }
	      
	std::istringstream iss(key_str);
	return std::copy(std::istream_iterator<Key_element_type>(iss), std::istream_iterator<Key_element_type>(), out);
      }

      template <class Particle>
      void operator()(Particle& p)const
      {
	KeyType key = MakeKey()(p);
	if(this->m_annotations_map.find(key) != this->m_annotations_map.end())
	  return SetAnnotation()(this->m_annotations_map.find(key)->second, p);
      }

    };//end class T_Dynamic_annotator

    template <class KeyType, class AnnotationType, class MakeKey, class SetAnnotation, class GetOptionName, class GetOptionHelp, class GetOptionDisplayName>
    std::vector<std::string> T_Dynamic_annotator<KeyType, AnnotationType, MakeKey, SetAnnotation, GetOptionName, GetOptionHelp, GetOptionDisplayName>::s_annotations_file_name = "";

  }//end namespace Models

}//end namespace SBL

#endif
