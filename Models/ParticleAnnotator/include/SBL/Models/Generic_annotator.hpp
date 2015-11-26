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
#ifndef _SBL_MODELS_GENERIC_ANNOTATOR_HPP_
#define _SBL_MODELS_GENERIC_ANNOTATOR_HPP_

/** \file Generic_annotator.hpp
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

#ifndef _SBL_IO_LOADER_BASE_HPP_
#include <SBL/IO/Loader_base.hpp>
#endif

#ifndef _BOOST_FILESYSTEM_HPP_
#define _BOOST_FILESYSTEM_HPP_
#include <boost/filesystem.hpp>
#endif

#ifndef _STL_STRING_
#define _STL_STRING_
#include <string>
#endif

#ifndef _STL_FSTREAM_
#define _STL_FSTREAM_
#include <fstream>
#endif

#ifndef _STL_IOSTREAM_
#define _STL_IOSTREAM_
#include <iostream>
#endif

#ifndef _STL_MAP_
#define _STL_MAP_
#include <map>
#endif

namespace SBL
{

  namespace Models
  {


    //List of classes
    class Get_annotator_option_name_default;
    class Get_annotator_option_help_default;
    class Get_annotator_option_display_name_default;
    class Make_no_annotation_key;
    class Get_no_annotator_option_name;
    template <class KeyType, class AnnotationType, class MakeKey, class SetAnnotation, 
	      class GetOptionName, class GetOptionHelp, class GetOptionDisplayName>
    class T_Generic_annotator;
    template <class AnnotationType, class SetAnnotation, class GetInstanceName>
    class T_Generic_annotator_without_file;
    

    /**
       \sbl_add_package_internal_class{ParticleAnnotator, 

         \class Get_annotator_option_name_default

	 \brief  Returns a string that is the default option name for generic annotators
       }
    */
    class Get_annotator_option_name_default
    {
    public:
      inline std::string operator()(void)const{return "annotations-file";}
    };
    
    /**
       \sbl_add_package_internal_class{ParticleAnnotator, 

         \class Get_annotator_option_help_default

	 \brief  Returns a string that is the default option help for generic annotators
       }
    */
    class Get_annotator_option_help_default
    {
    public:
      inline std::string operator()(void)const{return "Annotations file name";}
    };

    /**
       \sbl_add_package_internal_class{ParticleAnnotator, 

         \class Get_annotator_option_display_name_default

	 \brief  Returns a string that is the default display name of options for generic annotators
       }
    */
    class Get_annotator_option_display_name_default
    {
    public:
      inline std::string operator()(void)const{return "Annotator";}
    };

    /**
       \sbl_add_package_internal_class{ParticleAnnotator, 

         \class Make_no_annotation_key

	 \brief Returns false\, whatever is the entry
       }
    */
    class Make_no_annotation_key
    {
    public:
      template <class Particle>
      inline bool operator()(const Particle& p){return false;}
    };

    /**
       \sbl_add_package_internal_class{ParticleAnnotator, 

         \class Get_not_annotator_option_name

	 \brief  Returns empty option name
       }
    */
    class Get_no_annotator_option_name
    {
    public:
      inline std::string operator()(void)const{return "";}
    };

    /**
       \sbl_add_package_main_class{ParticleAnnotator, T_Generic_annotator,
       Model of ParticleAnnotator for attributing any annotation to a particle.,

       It loads the annotations from a file into a map: the format of
       the file should be\, at each line\, the key foloowing by the
       annotation. The key should be a loadable value that alows a
       given particle to recognize its annotation.

       \tparam KeyType Type of the key of an annotation.

       \tparam AnnotationType Type of the annotation.

       \tparam MakeKey Functor taking a particle as input and returning its key.

       \tparam SetAnnotation Functor taking a particle and its annotation as input and setting the annotation of the particle.
       }
    */
    template <class KeyType, class AnnotationType, class MakeKey, class SetAnnotation, 
	      class GetOptionName = Get_annotator_option_name_default, 
	      class GetOptionHelp = Get_annotator_option_help_default,
	      class GetOptionDisplayName = Get_annotator_option_display_name_default>
    class T_Generic_annotator : public SBL::IO::Loader_base
    {

    public:

      typedef T_Generic_annotator<KeyType, AnnotationType, MakeKey, SetAnnotation,
				  GetOptionName, GetOptionHelp, GetOptionDisplayName> Self;

      typedef SBL::IO::Loader_base                                             Base;

    private:

      static std::string                    s_annotations_file_name;

      std::map<KeyType, AnnotationType>     m_annotations_map;

      SetAnnotation                         m_set_annotation;

    public:

      inline T_Generic_annotator(void)
	: Base()
      {
	Base::set_loader_instance_name(GetOptionDisplayName()());
      }

      inline ~T_Generic_annotator(void)
      {
      }

      inline SetAnnotation& get_annotations_setter(void)
      {
	return this->m_set_annotation;
      }

      inline bool set_options(boost::program_options::options_description& options)const
      {
	if(GetOptionName()().compare("") != 0)
	  options.add_options()
	    (GetOptionName()().c_str() ,boost::program_options::value<std::string>(&Self::s_annotations_file_name), GetOptionHelp()().c_str());
	return GetOptionName()().compare("") != 0;
      }

      inline boost::program_options::options_description add_options(void)const
      {
	boost::program_options::options_description options(Base::get_loader_instance_name().c_str());
	this->set_options(options);
	return options;
      }

      inline bool check_options(std::string& message)const
      {
	if(Self::s_annotations_file_name.compare("") == 0)
	  return true;
	std::ifstream in(Self::s_annotations_file_name.c_str());
	if(!in.is_open())
	  {
	    message = "Error: cannot open annotations file: " + Self::s_annotations_file_name;
	    return false;
	  }
	else
	  in.close();
	return true;
      }

      inline std::string get_output_prefix(void)const
      {
	boost::filesystem::path path(Self::s_annotations_file_name);
	std::ostringstream prefix_oss;
	prefix_oss << "_annotations_file_"  << path.stem().string() << "_";
	return prefix_oss.str();
      }

      inline bool load(unsigned verbose, std::ostream& out)
      {
	if(Self::s_annotations_file_name.compare("") == 0)
	  {
	    return true;
	  }

	std::ifstream in(Self::s_annotations_file_name.c_str());

	while(!in.eof())
	  {
	    std::string line;
	    std::getline(in, line);
	    if(line.find_first_of("#") == std::string::npos)
	      continue;
	    KeyType        key;
	    AnnotationType annotation;
	    in >> key >> annotation;
	    this->m_annotations_map.insert(std::make_pair(key, annotation));
	  }
	in.close();
	return true;
      }

      inline Base* get_annotator(const std::string& name)
      {
	if(Base::get_loader_instance_name().compare(name) == 0)
	  return this;
	else
	  return NULL;
      }

      inline std::string get_name(void)const
      { 
	return "SBL::Models::T_Generic_annotator";
      }

      template <class Particle>
      void operator()(Particle& p)const
      {
	KeyType key = MakeKey()(p);
	if(this->m_annotations_map.find(key) != this->m_annotations_map.end())
	  this->m_set_annotation(this->m_annotations_map.find(key)->second, p);
	else
	  this->m_set_annotation(p);
	  
      }

    };//end class T_Generic_annotator

    template <class KeyType, class AnnotationType, class MakeKey, class SetAnnotation, class GetOptionName, class GetOptionHelp, class GetOptionDisplayName>
    std::string T_Generic_annotator<KeyType, AnnotationType, MakeKey, SetAnnotation, GetOptionName, GetOptionHelp, GetOptionDisplayName>::s_annotations_file_name = "";

    /**
       \sbl_add_package_main_class{ParticleAnnotator, T_Generic_annotator_without_file,
       Model of ParticleAnnotator for attributing any annotation to a particle without loading a file.,

       It loads the annotations from a C++ data structure into a map.

       \tparam AnnotationType Type of the annotation.

       \tparam SetAnnotation Functor taking a particle and its annotation as input and setting the annotation of the particle.

       \tparam GetInstanceName Functor returning the instance name of this annotator.
       }
    */
    template <class AnnotationType, class SetAnnotation, class GetInstanceName>
    class T_Generic_annotator_without_file : public SBL::IO::Loader_base
    {

    public:

      typedef T_Generic_annotator_without_file<AnnotationType, SetAnnotation, GetInstanceName> Self;

      typedef SBL::IO::Loader_base                                                        Base;

    private:

      SetAnnotation                         m_set_annotation;

    public:

      inline T_Generic_annotator_without_file(void)
	: Base()
      {
	Base::set_loader_instance_name(GetInstanceName()());
      }

      inline SetAnnotation& get_annotations_setter(void)
      {
	return this->m_set_annotation;
      }

      inline bool set_options(boost::program_options::options_description& options)const
      {
	return false;
      }

      inline boost::program_options::options_description add_options(void)const
      {
	boost::program_options::options_description options;
	return options;
      }

      inline bool check_options(std::string& message)const
      {
	return true;
      }

      inline std::string get_output_prefix(void)const
      {
	return "";
      }

      inline bool load(unsigned verbose, std::ostream& out)
      {
	return true;
      }

      inline Base* get_annotator(const std::string& name)
      {
	if(Base::get_loader_instance_name().compare(name) == 0)
	  return this;
	else
	  return NULL;
      }

      inline std::string get_name(void)const
      { 
	return "SBL::Models::T_Generic_annotator_without_file";
      }

      template <class Particle>
      void operator()(Particle& p)const
      {
	this->m_set_annotation(p);
      }
    };

  }//end namespace Models

}//end namespace SBL

#endif
