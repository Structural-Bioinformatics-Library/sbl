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
#ifndef _SBL_MODELS_DYNAMIC_ANNOTATOR_FOR_ATOMS_HPP_
#define _SBL_MODELS_DYNAMIC_ANNOTATOR_FOR_ATOMS_HPP_

/** \file Dynamic_annotator_for_atoms.hpp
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

#ifndef _BOOST_SERIALIZATION_SPLIT_MEMBER_HPP_
#define _BOOST_SERIALIZATION_SPLIT_MEMBER_HPP_
#include <boost/serialization/split_member.hpp>
#endif

#ifndef _BOOST_VARIANT_HPP_
#define _BOOST_VARIANT_HPP_
#include <boost/variant.hpp>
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
    class Set_dynamic_annotation_default;
    template <class SetDynamicAnnotation>
    class T_Dynamic_annotator_for_atoms;
    
    /**
       \sbl_add_package_internal_class{ParticleAnnotator, 

         \class Set_dynamic_annotation_default

	 \brief Default data structure adding a dynamic annotation to a particle

	 \details It assumes that the container of annotations has a
       method push_back for registering the dynamic annotations.
       }
    */
    class Set_dynamic_annotation_default
    {
    public:
      
      template <class DynamicAnnotation, class Particle>
      inline void operator()(const DynamicAnnotation& annotation, Particle& p)const
      {
	p.get_annotations().push_back(annotation);
      }
    };
    
    /**
       \sbl_add_package_internal_class{ParticleAnnotator, 

       \class T_Dynamic_annotator_for_atoms

       \brief Model of ParticleAnnotator for attributing any annotation to a particle dynamically.

       }
    */
    template <class SetDynamicAnnotation = Set_dynamic_annotation_default>
    class T_Dynamic_annotator_for_atoms : public SBL::IO::Loader_base
    {

    public:

      typedef T_Dynamic_annotator_for_atoms<SetDynamicAnnotation> Self;

      typedef SBL::IO::Loader_base                                    Base;

      class Dynamic_annotation;

      //! Default class for representing dynamic annotations (it refines a base class of annotations)
      template <class AnnotationBase, class DynamicAnnotation = Dynamic_annotation>
      class T_Annotations_with_dynamic : public AnnotationBase
      {
      public:
	std::list<DynamicAnnotation> dynamic_annotations;
	void push_back(const DynamicAnnotation& annotation) {dynamic_annotations.push_back(annotation);}
	friend class access;
	template <class Archive>
	void serialize(Archive& ar, const unsigned BOOST_PFTO int version) 
	{
	  boost::serialization::serialize(ar, boost::serialization::base_object<AnnotationBase>(*this), version);
	  ar & boost::serialization::make_nvp("dynamic_annotations", dynamic_annotations);
	}
      };

      //! Default class for representing dynamic annotations (it is a base class of annotations)
      template <class DynamicAnnotation>
      class T_Annotations_with_dynamic<void, DynamicAnnotation>
      {
      public:
       	std::list<DynamicAnnotation> dynamic_annotations;
       	void push_back(const DynamicAnnotation& annotation) {dynamic_annotations.push_back(annotation);}
	friend class access;
	template <class Archive>
	void serialize(Archive& ar, const unsigned BOOST_PFTO int version) 
	{
	  ar & boost::serialization::make_nvp("dynamic_annotations", dynamic_annotations);
	}
      };

      enum Key_element_type 
	{
	  CHAIN_TYPE      = 2,
	  RES_NAME_TYPE   = 3,
	  RES_ID_TYPE     = 5,
	  ATOM_NAME_TYPE  = 7,
	  ATOM_ID_TYPE    = 11,
	  ELEMENT_TYPE    = 13	  
	};

      typedef unsigned                               Key_type;

      //! \name Attributes

    private:

      static std::vector<std::string>                        s_annotations_file_names;

      std::vector<std::map<std::string, Dynamic_annotation> > m_annotations_map;

      //from outside to inside:
      //a vector to store for each input annotations file
      //for each file, a vector for representing each wild cards expression
      //for each expression, a pair: the map from the key to its value, and the corresponding annotation
      std::vector<std::vector<std::pair<std::map<Key_element_type, std::string>, Dynamic_annotation> > > m_wild_cards_annotations_map;

      std::vector<Key_type>                                  m_key_types;

      //! \name Constructor / Destructor

    public:

      inline T_Dynamic_annotator_for_atoms(void);

      inline ~T_Dynamic_annotator_for_atoms(void);

      //! \name Requirements of Loader

    public:

      inline bool set_options(boost::program_options::options_description& options) const;

      inline boost::program_options::options_description add_options(void) override;

      inline bool check_options(std::string& message) const override;

      inline std::string get_output_prefix(void) const override;

      inline bool load(unsigned verbose, std::ostream& out) override;

      inline std::string get_name(void) const override;

    private:

      inline bool load(const std::string& file_name, unsigned verbose, std::ostream& out);

      //! \name Functor

    public:

      template <class Particle>
      inline void operator()(Particle& p)const;

      inline Base* get_annotator(const std::string& name);

      //! \name Key Managment

    private:

      template <class OutputIterator>
      inline OutputIterator find_key_elements(std::string key_type_str, OutputIterator out);

      inline bool is_containing_wild_cards(const std::string& key)const;
      
      //Save in a map the wild cards expression
      template <class InputIterator>
      inline void register_wild_cards_expression(std::string key, const Dynamic_annotation& annotation, InputIterator begin, InputIterator end);

      template <class InputIterator>
      inline std::string make_sorted_key_from_string(std::string key, InputIterator begin, InputIterator end)const;

      template <class Particle>
      inline std::string make_key_from_particle(const Particle& p, const Key_type& key_type)const;
      
      template <class Particle>
      inline std::string get_key_from_particle(const Particle& p, const Key_type& key_type)const;

    };//end class T_Dynamic_annotator_for_atoms

    //Implementation
    
    template <class SetDynamicAnnotation>
    class T_Dynamic_annotator_for_atoms<SetDynamicAnnotation>::Dynamic_annotation
    {
    public:

      typedef boost::variant<int, unsigned, char, float, double, std::string> Value_type;

    public:
      
      //! Name of the annotation.
      std::string name;

      //! Value type of the annotation.
      std::string value_type;

      //! Union structure representing the value of this annotation.
      Value_type value;

    public:

      //! Only for reading the value, assuming that the type is already known.
      friend inline std::istream& operator>>(std::istream& in, Dynamic_annotation& annotation)
      {
	assert(annotation.value_type.compare("") != 0);

	if(annotation.value_type.compare("int") == 0)
	  {
	    int value;
	    in >> value;
	    annotation.value = value;
	  }
	else if(annotation.value_type.compare("unsigned") == 0)
	  {
	    unsigned value;
	    in >> value;
	    annotation.value = value;
	  }
	else if(annotation.value_type.compare("char") == 0)
	  {
	    char value;
	    in >> value;
	    annotation.value = value;
	  }
	else if(annotation.value_type.compare("float") == 0)
	  {
	    float value;
	    in >> value;
	    annotation.value = value;
	  }
	else if(annotation.value_type.compare("double") == 0)
	  {
	    double value;
	    in >> value;
	    annotation.value = value;
	  }
	else if(annotation.value_type.compare("string") == 0)
	  {
	    std::string value;
	    in >> value;
	    annotation.value = value;
	  }
	else
	  assert(false);

	return in;
      }

      //! Only for writing the value, assuming that the type is known.
      friend inline std::ostream& operator<<(std::ostream& out, const Dynamic_annotation& annotation)
      {
	assert(annotation.value_type.compare("") != 0);

	if(annotation.value_type.compare("int") == 0)
	  out << boost::get<int>(annotation.value);
	else if(annotation.value_type.compare("unsigned") == 0)
	  out << boost::get<unsigned>(annotation.value);
	else if(annotation.value_type.compare("char") == 0)
	  out << boost::get<char>(annotation.value);
	else if(annotation.value_type.compare("float") == 0)
	  out << boost::get<float>(annotation.value);
	else if(annotation.value_type.compare("double") == 0)
	  out << boost::get<double>(annotation.value);
	else if(annotation.value_type.compare("string") == 0)
	  out << boost::get<std::string>(annotation.value);

	return out;
      }

      friend class access;

      template <class Archive>
      inline void  save(Archive& ar, const unsigned BOOST_PFTO int version)const
      {
	ar & boost::serialization::make_nvp("name", this->name);
	ar & boost::serialization::make_nvp("value_type", this->value_type);
	if(this->value_type.compare("int") == 0)
	  ar & boost::serialization::make_nvp("value", boost::get<int>(this->value));
	else if(this->value_type.compare("unsigned") == 0)
	  ar & boost::serialization::make_nvp("value", boost::get<unsigned>(this->value));
	else if(this->value_type.compare("char") == 0)
	  ar & boost::serialization::make_nvp("value", boost::get<char>(this->value));
	else if(this->value_type.compare("float") == 0)
	  ar & boost::serialization::make_nvp("value", boost::get<float>(this->value));
	else if(this->value_type.compare("double") == 0)
	  ar & boost::serialization::make_nvp("value", boost::get<double>(this->value));
	else if(this->value_type.compare("string") == 0)
	  ar & boost::serialization::make_nvp("value", boost::get<std::string>(this->value));
      }

      template <class Archive>
      inline void  load(Archive& ar, const unsigned BOOST_PFTO int version)
      {
	ar & boost::serialization::make_nvp("name", this->name);
	ar & boost::serialization::make_nvp("value_type", this->value_type);
	if(this->value_type.compare("int") == 0)
	  {
	    int value;
	    ar & boost::serialization::make_nvp("value", value);
	    this->value = value;
	  }
	else if(this->value_type.compare("unsigned") == 0)
	  {
	    unsigned value;
	    ar & boost::serialization::make_nvp("value", value);
	    this->value = value;
	  }
	else if(this->value_type.compare("char") == 0)
	  {
	    char value;
	    ar & boost::serialization::make_nvp("value", value);
	    this->value = value;
	  }
	else if(this->value_type.compare("float") == 0)
	  {
	    float value;
	    ar & boost::serialization::make_nvp("value", value);
	    this->value = value;
	  }
	else if(this->value_type.compare("double") == 0)
	  {
	    double value;
	    ar & boost::serialization::make_nvp("value", value);
	    this->value = value;
	  }
	else if(this->value_type.compare("string") == 0)
	  {
	    std::string value;
	    ar & boost::serialization::make_nvp("value", value);
	    this->value = value;
	  }
      }

      BOOST_SERIALIZATION_SPLIT_MEMBER()
    };

    template <class SetDynamicAnnotation>
    std::vector<std::string> T_Dynamic_annotator_for_atoms<SetDynamicAnnotation>::s_annotations_file_names;

    template <class SetDynamicAnnotation>
    T_Dynamic_annotator_for_atoms<SetDynamicAnnotation>::T_Dynamic_annotator_for_atoms(void)
      : Base()
    {
    }

    template <class SetDynamicAnnotation>
    T_Dynamic_annotator_for_atoms<SetDynamicAnnotation>::~T_Dynamic_annotator_for_atoms(void)
    {
    }

    template <class SetDynamicAnnotation>
    bool 
    T_Dynamic_annotator_for_atoms<SetDynamicAnnotation>::set_options(boost::program_options::options_description& options)const
    {
      options.add_options()
	("annotations-file", boost::program_options::value<std::vector<std::string> >(&Self::s_annotations_file_names), "Dynamic annotations file name");
      return true;
    }

    template <class SetDynamicAnnotation>
    boost::program_options::options_description 
    T_Dynamic_annotator_for_atoms<SetDynamicAnnotation>::add_options(void)
    {
      boost::program_options::options_description options("Dynamic annotations");
      this->set_options(options);
      return options;
    }

    template <class SetDynamicAnnotation>
    bool 
    T_Dynamic_annotator_for_atoms<SetDynamicAnnotation>::check_options(std::string& message)const
    {
      if(Self::s_annotations_file_names.empty())
	return true;
	
      for(unsigned i = 0; i < Self::s_annotations_file_names.size(); i++)
	{
	  std::ifstream in(Self::s_annotations_file_names[i].c_str());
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

    template <class SetDynamicAnnotation>
    std::string 
    T_Dynamic_annotator_for_atoms<SetDynamicAnnotation>::get_output_prefix(void)const
    {
      std::ostringstream prefix_oss;
	
      for(unsigned i = 0; i < Self::s_annotations_file_names.size(); i++)
	{
	  boost::filesystem::path path(Self::s_annotations_file_names[i]);
	  prefix_oss << "_annotations_file_"  << path.stem().string() << "_";
	}
      return prefix_oss.str();
    }

    template <class SetDynamicAnnotation>
    bool 
    T_Dynamic_annotator_for_atoms<SetDynamicAnnotation>::load(unsigned verbose, std::ostream& out)
    {
      for(unsigned i = 0; i < Self::s_annotations_file_names.size(); i++)
	{
	  bool b = this->load(Self::s_annotations_file_names[i], verbose, out);
	  if(!b)
	    return false;
	}
      return true;
    }

    template <class SetDynamicAnnotation>
    std::string T_Dynamic_annotator_for_atoms<SetDynamicAnnotation>::get_name(void)const
    { 
      return "SBL::Models::T_Dynamic_annotator_for_atoms";
    }

    template <class SetDynamicAnnotation>
    bool
    T_Dynamic_annotator_for_atoms<SetDynamicAnnotation>::load(const std::string& file_name, unsigned verbose, std::ostream& out)
    { 
      this->m_annotations_map.push_back(std::map<std::string, Dynamic_annotation>());
      this->m_wild_cards_annotations_map.push_back(std::vector<std::pair<std::map<Key_element_type, std::string>, Dynamic_annotation> >());
      
      if(file_name.compare("") == 0)
	{
	  return true;
	}

      std::ifstream in(file_name.c_str());
      unsigned nb_read_lines = 0;
      std::string value_type;
      std::string name;
      std::list<Key_element_type> key_elements;
      while(!in.eof())
	{
	  std::string line;
	  std::getline(in, line);

	  if(in.eof())
	    continue;

	  //Skip comment with double ##
	  if(line.find("#") != std::string::npos)
	    continue;

	  //If first reading line, (i) keep the name, (ii) find the
	  //components of the key, store the key as the product of the
	  //components and (iii) keep the type of annotation
	  if(nb_read_lines == 0)
	    {
	      std::istringstream iss(line);
	      iss >> name;

	      std::string key_type_str;
	      iss >> key_type_str;
	      this->find_key_elements(key_type_str, std::inserter(key_elements, key_elements.begin()));
	      Key_type key_type = 1;
	      for(typename std::list<Key_element_type>::const_iterator it = key_elements.begin(); it != key_elements.end(); it++)
		key_type *= *it;
	      this->m_key_types.push_back(key_type);

	      iss >> value_type;
	      

	    }
	  //Otherwise, parse each line for finding the couples (key, annotation), and save them
	  else
	    {
	      std::istringstream iss(line);
	      
	      std::string       key;
	      Dynamic_annotation annotation;
	      annotation.name = name;
	      annotation.value_type = value_type;
	      iss >> key >> annotation;
	      if(this->is_containing_wild_cards(key))
		this->register_wild_cards_expression(key, annotation, key_elements.begin(), key_elements.end());
	      else
		{
		  key = this->make_sorted_key_from_string(key, key_elements.begin(), key_elements.end());
		  //we assume that it is ordered (but probably, it will change)
		  this->m_annotations_map.back().insert(std::make_pair(key, annotation));
		}
	    }

	  nb_read_lines++;
	}
      in.close();
      return true;
    }
    
    template <class SetDynamicAnnotation>
    template <class Particle>
    void
    T_Dynamic_annotator_for_atoms<SetDynamicAnnotation>::operator()(Particle& p)const
    {
      for(unsigned i = 0; i < this->m_annotations_map.size(); i++)
	{
	  std::string key = this->make_key_from_particle(p, this->m_key_types[i]);
	  if(this->m_annotations_map[i].find(key) != this->m_annotations_map[i].end())
	    {
	      SetDynamicAnnotation()(this->m_annotations_map[i].find(key)->second, p);
	    }
	  else
	    {
	      bool found_matching_expression = false;
	      for(unsigned j = 0; j < this->m_wild_cards_annotations_map[i].size() && !found_matching_expression; j++)
		{
		  //for each element in the expression, check that the element value of the expression is the same as the element value of the particle.
		  bool matching_key = true;		    
		  for(typename std::map<Key_element_type, std::string>::const_iterator it = this->m_wild_cards_annotations_map[i][j].first.begin();
		      it != this->m_wild_cards_annotations_map[i][j].first.end() && matching_key; it++)
		    if((*it).second != this->get_key_from_particle(p, (*it).first))
		      matching_key = false;

		  //if all elements are found, it is a matching key
		  if(matching_key)
		    {
		      found_matching_expression = true;
		      SetDynamicAnnotation()(this->m_wild_cards_annotations_map[i][j].second, p);	      
		    }

		  //otherwise we continue.
		}
	    }
	}
    }

    template <class SetDynamicAnnotation>
    typename T_Dynamic_annotator_for_atoms<SetDynamicAnnotation>::Base*
    T_Dynamic_annotator_for_atoms<SetDynamicAnnotation>:: 
    get_annotator(const std::string& name)
    {
      return NULL;
    }

    template <class SetDynamicAnnotation>
    template <class OutputIterator>
    OutputIterator
    T_Dynamic_annotator_for_atoms<SetDynamicAnnotation>::find_key_elements(std::string key_type_str, OutputIterator out)
    {
      std::size_t pos = key_type_str.find_first_of("-");
      while(pos != std::string::npos)
	{
	  key_type_str.replace(pos, 1, " ");
	  pos = key_type_str.find_first_of("-");
	}
      
      std::istringstream iss(key_type_str);
      while(iss)
	{
	  std::string type_str;
	  iss >> type_str;
	  if(type_str.compare("") == 0)
	    continue;
	  else if(type_str.compare("CHAIN") == 0)
	    *out = CHAIN_TYPE;
	  else if(type_str.compare("RES_NAME") == 0)
	    *out = RES_NAME_TYPE;
	  else if(type_str.compare("RES_ID") == 0)
	    *out = RES_ID_TYPE;
	  else if(type_str.compare("ATOM_NAME") == 0)
	    *out = ATOM_NAME_TYPE;
	  else if(type_str.compare("ATOM_ID") == 0)
	    *out = ATOM_ID_TYPE;
	  else if(type_str.compare("ELEMENT") == 0)
	    *out = ELEMENT_TYPE;
	  else
	    assert(false);
	}

      return out;
    }

    template <class SetDynamicAnnotation>
    bool
    T_Dynamic_annotator_for_atoms<SetDynamicAnnotation>::is_containing_wild_cards(const std::string& key)const
    {
      return key.find_first_of("*") != std::string::npos;
    }


    //Save in a map the wild cards expression
    template <class SetDynamicAnnotation>
    template <class InputIterator>
    void
    T_Dynamic_annotator_for_atoms<SetDynamicAnnotation>::register_wild_cards_expression(std::string key, const Dynamic_annotation& annotation, InputIterator begin, InputIterator end)
    {
      this->m_wild_cards_annotations_map.back().push_back(std::make_pair(std::map<Key_element_type, std::string>(), annotation));

      //sort key elements with their order
      std::map<Key_element_type, unsigned> sorted_elements;
      unsigned i = 0;
      for(InputIterator it = begin; it != end; it++, i++)
	sorted_elements.insert(std::make_pair(*it, i));

      //separate the element values in the key

      std::size_t pos = key.find_first_of("-");
      while(pos != std::string::npos)
	{
	  key.replace(pos, 1, " ");
	  pos = key.find_first_of("-");
	}
      
      std::istringstream iss(key);
      std::vector<std::string> element_values;
      while(iss)
	{
	  std::string key_element_str;
	  iss >> key_element_str;
	  if(key_element_str.compare("") == 0)
	    continue;
	  element_values.push_back(key_element_str);
	}

      //for each value that is not a wild card, store it with its key value
      for(typename std::map<Key_element_type, unsigned>::const_iterator it = sorted_elements.begin(); it != sorted_elements.end(); it++)
	if(element_values[(*it).second].find_first_of("*") == std::string::npos)
	  this->m_wild_cards_annotations_map.back().back().first.insert(std::make_pair((*it).first, element_values[(*it).second]));
    }

    template <class SetDynamicAnnotation>
    template <class InputIterator>
    std::string 
    T_Dynamic_annotator_for_atoms<SetDynamicAnnotation>::make_sorted_key_from_string(std::string key, InputIterator begin, InputIterator end)const
    {
      std::map<Key_element_type, unsigned> sorted_elements;
      unsigned i = 0;
      for(InputIterator it = begin; it != end; it++, i++)
	sorted_elements.insert(std::make_pair(*it, i));

      std::size_t pos = key.find_first_of("-");
      while(pos != std::string::npos)
	{
	  key.replace(pos, 1, " ");
	  pos = key.find_first_of("-");
	}

      std::istringstream iss(key);
      std::vector<std::string> element_values;
      while(iss)
	{
	  std::string key_element_str;
	  iss >> key_element_str;
	  if(key_element_str.compare("") == 0)
	    continue;
	  element_values.push_back(key_element_str);
	}

      std::string sorted_key = "";
      for(typename std::map<Key_element_type, unsigned>::const_iterator it = sorted_elements.begin(); it != sorted_elements.end(); it++)
	{
	  if(it != sorted_elements.begin())
	    sorted_key += "-";
	  
	  sorted_key += element_values[(*it).second];
	}
      return sorted_key;
    }

    template <class SetDynamicAnnotation>
    template <class Particle>
    std::string 
    T_Dynamic_annotator_for_atoms<SetDynamicAnnotation>::get_key_from_particle(const Particle& p, const Key_type& key_type)const
    {
      std::ostringstream key;

      if(key_type % CHAIN_TYPE == 0)
	key << p.chain_identifier();
      else if(key_type % RES_NAME_TYPE == 0)
	key << p.residue_name();
      else if(key_type % RES_ID_TYPE == 0)
	key << p.residue_sequence_number();
      else if(key_type % ATOM_NAME_TYPE == 0)
	key << p.atom_name();
      else if(key_type % ATOM_ID_TYPE == 0)
	key << p.atom_serial_number();
      else if(key_type % ELEMENT_TYPE == 0)
	key << p.element();

      return key.str();
    }

    template <class SetDynamicAnnotation>
    template <class Particle>
    std::string 
    T_Dynamic_annotator_for_atoms<SetDynamicAnnotation>::make_key_from_particle(const Particle& p, const Key_type& key_type)const
    {
      std::ostringstream key;

      if(key_type % CHAIN_TYPE == 0)
	key << p.chain_identifier();

      if(key_type % RES_NAME_TYPE == 0)
	{
	  if(key.str().compare("") != 0)
	    key << "-";
	  key << p.residue_name();
	}

      if(key_type % RES_ID_TYPE == 0)
	{
	  if(key.str().compare("") != 0)
	    key << "-";
	  key << p.residue_sequence_number();
	}

      if(key_type % ATOM_NAME_TYPE == 0)
	{
	  if(key.str().compare("") != 0)
	    key << "-";
	  key << p.atom_name();
	}

      if(key_type % ATOM_ID_TYPE == 0)
	{
	  if(key.str().compare("") != 0)
	    key << "-";
	  key << p.atom_serial_number();
	}

      if(key_type % ELEMENT_TYPE == 0)
	{
	  if(key.str().compare("") != 0)
	    key << "-";
	  key << p.element();
	}

      return key.str();
    }

  }//end namespace Models

}//end namespace SBL

#endif
