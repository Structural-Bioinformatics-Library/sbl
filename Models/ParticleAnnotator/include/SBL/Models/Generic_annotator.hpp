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


    //List of classes
    template <class KeyType, class AnnotationType, class MakeKey, class SetAnnotation>
    class T_Generic_annotator;

    /**
       \sbl_add_package_main_class{ParticleAnnotator, T_Generic_annotator,
       Model of ParticleAnnotator for attributing any annotation to a particle.,

       It loads the annotations from a file into a map: the format of
       the file should be, at each line, the key foloowing by the
       annotation. The key should be a loadable value that alows a
       given particle to recognize its annotation.

       \tparam KeyType Type of the key of an annotation.

       \tparam AnnotationType Type of the annotation.

       \tparam MakeKey Functor taking a particle as input and returning its key.

       \tparam SetAnnotation Functor taking a particle and its annotation as input and setting the annotation of the particle.
       }
    */
    template <class KeyType, class AnnotationType, class MakeKey, class SetAnnotation>
    class T_Generic_annotator : public SBL::Modules::Loader_base
    {

    public:

      typedef T_Generic_annotator<KeyType, AnnotationType, MakeKey, SetAnnotation> Self;

      typedef SBL::Modules::Loader_base                                            Base;

    private:

      static std::string                    s_annotations_file_name;

      static std::string                    s_option_name;

      static std::string                    s_option_help;

      static std::string                    s_annotator_display_name;

      std::map<KeyType, AnnotationType>     m_annotations_map;

    public:

      inline T_Name_annotator_for_pseudo_atoms(void)
	: Base()
      {
      }

      inline ~T_Name_annotator_for_pseudo_atoms(void)
      {
      }

      inline bool set_options(boost::program_options::options_description& options)const
      {
	options.add_options()
	  (Self::s_option_name.c_str() ,boost::program_options::value<std::string>(&Self::s_annotations_file_name), Self::s_option_help.c_str());
	return true;
      }

      inline boost::program_options::options_description add_options(void)const
      {
	boost::program_options::options_description options(Self::s_annotator_display_name.c_str());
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

      inline bool load(bool verbose, std::ostream& out)
      {
	if(Self::s_annotated_names_file_name.compare("") == 0)
	  {
	    return true;
	  }

	std::ifstream in(Self::s_annotations_file_name.c_str());

	while(!in.eof())
	  {
	    KeyType        key;
	    AnnotationType annotation;
	    in >> key;
	    if(in.eof())
	      continue;
	    in >> annotation;
	    this->m_annotations_map.insert(std::make_pair(key, annotation));
	  }
	in.close();
	return true;
      }

      inline std::string get_name(void)const
      { 
	return "SBL::Models::T_Generic_annotator";
      }

      template <class Particle>
      void operator()(Particle& p)const
      {
	KeyType key = MakeKey()(p);
	if(this->m_annotations_map.find(key) != this->m_annotations_map.end(key))
	  return SetAnnotation()(this->m_annotations_map.find(key)->second, p);
      }
      
      //Customization
      
    public:

      static inline void set_option_name(const std::string& option_name)
      {
	Self::s_option_name = option_name;
      }

      static inline void set_option_help(const std::string& option_help)
      {
	Self::s_option_help = option_help;
      }

      static inline void set_annotator_display_name(const std::string& annotator_display_name)
      {
	Self::s_annotator_display_name = annotator_display_name;
      }

    };//end class T_Generic_annotator

    template <class KeyType, class AnnotationType, class MakeKey, class SetAnnotation>
    std::string T_Generic_annotator<KeyType, AnnotationType, MakeKey, SetAnnotation>::s_annotation_file_name = "";

    template <class KeyType, class AnnotationType, class MakeKey, class SetAnnotation>
    std::string T_Generic_annotator<KeyType, AnnotationType, MakeKey, SetAnnotation>::s_option_name = "annotations-file";

    template <class KeyType, class AnnotationType, class MakeKey, class SetAnnotation>
    std::string T_Generic_annotator<KeyType, AnnotationType, MakeKey, SetAnnotation>::s_option_help = "Annotations file name";

    template <class KeyType, class AnnotationType, class MakeKey, class SetAnnotation>
    std::string T_Generic_annotator<KeyType, AnnotationType, MakeKey, SetAnnotation>::s_annotator_display_name = "Generic Annotator";

  }//end namespace Models

}//end namespace SBL

#endif
