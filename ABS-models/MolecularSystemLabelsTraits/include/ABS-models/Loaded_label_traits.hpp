#ifndef _ABS_MODELS_LOADED_LABEL_TRAITS_HPP_
#define _ABS_MODELS_LOADED_LABEL_TRAITS_HPP_

/** \file Loaded_label_traits.hpp
   \brief Model of MolecularSystemLabelTraits for molecular complexes defined in a file
   \author Tom Dreyfus
   \details 
   <b>Namespace</b>: None\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :  None\n
*/

#ifndef _STL_VECTOR_
#define _STL_VECTOR_
#include <vector>
#endif

#ifndef _STL_MAP_
#define _STL_MAP_
#include <map>
#endif

#ifndef _STL_STRING_
#define _STL_STRING_
#include <string>
#endif

#ifndef _STL_IOSTREAM_
#define _STL_IOSTREAM_
#include <iostream>
#endif

#ifndef _STL_FSTREAM_
#define _STL_FSTREAM_
#include <fstream>
#endif

#ifndef _STL_SSTREAM_
#define _STL_SSTREAM_
#include <sstream>
#endif

#ifndef _STL_ASSERT_H_
#define _STL_ASSERT_H_
#include <assert.h>
#endif

/**
   \addPackageComponent{MolecularSystemLabelsTraits,

   \struct T_Loaded_label_traits

   \brief Traits class defining partners' labels for binary molecular complexes A and B.
   }
*/
template <class Dummy = void>
struct T_Loaded_label_traits
{

public:

  typedef T_Loaded_label_traits<Dummy>  Self;

  typedef unsigned                      Label;

private:

  static unsigned                         s_number_of_primitive_labels;

  static std::vector<Label>               s_parents;

  static std::vector<std::string>         s_strings;

  static std::map<unsigned, Label>        s_atom_serial_number_to_label;

public:

  inline static void load_labels_from_file(const std::string& file_name)
  {
    std::map<std::string, Label> string_to_label;

    std::ifstream in(file_name.c_str());
    assert(in.is_open());
    in >> Self::s_number_of_primitive_labels;
    std::string line;
    std::getline(in, line);
    Label label = 1;
    for(; label <= Self::s_number_of_primitive_labels; label++)
      {
	std::string line;
	std::getline(in, line);
	std::istringstream iss_line(line);
	std::string label_name;
	iss_line >> label_name;
	
	Self::s_strings.push_back(label_name);
	Self::s_parents.push_back(label);
	string_to_label.insert(std::make_pair(label_name, label));

	while(iss_line)
	  {
	    std::string range;
	    iss_line >> range;
	    int pos = range.find_first_of("-");
	    if(pos == std::string::npos)
	      {
		std::istringstream iss(range);
		unsigned serial;
		iss >> serial;
		Self::s_atom_serial_number_to_label.insert(std::make_pair(serial, label));
	      }
	    else
	      {
		std::istringstream iss_1(range.substr(0, pos));
		std::istringstream iss_2(range.substr(pos+1));
		unsigned begin;
		unsigned end;
		iss_1 >> begin;
		iss_2 >> end;
		for(unsigned serial = begin; serial <= end; serial++)
		  Self::s_atom_serial_number_to_label.insert(std::make_pair(serial, label));
	      }
	  }//end line process
      }//end primitive labels

    while(!in.eof())
      {
	std::string label_name;
	std::string son_name;
	in >> label_name;
	if(in.eof())
	  continue;
	in  >> son_name;
	typename std::map<std::string, Label>::const_iterator find_label = string_to_label.find(label_name);
	typename std::map<std::string, Label>::const_iterator find_son = string_to_label.find(son_name);

	assert(find_son != string_to_label.end());
	assert(Self::s_parents[find_son->second - 1] == find_son->second);

	if(find_label == string_to_label.end())
	  {
	    Self::s_strings.push_back(label_name);
	    Self::s_parents.push_back(label);
	    string_to_label.insert(std::make_pair(label_name, label));
	    Self::s_parents[find_son->second - 1] = label;
	    label++;
	  }
	else
	  Self::s_parents[find_son->second - 1] = find_label->second;
      }
    in.close();
  }
  
public:

  inline static unsigned get_number_of_labels(void)
  {
    return Self::s_strings.size();
  }

  inline static unsigned get_number_of_primitive_labels(void)
  {
    return Self::s_number_of_primitive_labels;
  }
  
  //! \brief All labels being primitives, return the input label itself.
  inline static Label get_parent_of(Label label)
  {
    assert(0 < label && label <=  Self::get_number_of_labels());
    return Self::s_parents[label - 1];
  }

  //! \brief Return the string representation of the labels.
  static std::string to_string(Label label)
  {
    assert(0 < label && label <=  Self::get_number_of_labels());
    return Self::s_strings[label - 1];
  }

  //! \brief Functor returning a pair classifying a particle.
  //! \details The first member is a boolean checking that the input particle is a partner.
  //! The second member is the corresponding primitive label.
  struct Primitive_label_classifier
  {

  public:

    template <class Particle>
    inline std::pair<bool, Label> operator()(const Particle& p)const
    {
      typename std::map<unsigned, Label>::const_iterator 
	find = Self::s_atom_serial_number_to_label.find(p.atom_serial_number());
      if(find == Self::s_atom_serial_number_to_label.end())
	return std::make_pair(false, 0);
      else
	return std::make_pair(true, find->second);
    }
  };
  
};

template <class Dummy>
unsigned T_Loaded_label_traits<Dummy>::s_number_of_primitive_labels = 0;

template <class Dummy>
std::vector<typename T_Loaded_label_traits<Dummy>::Label> 
T_Loaded_label_traits<Dummy>::s_parents;

template <class Dummy>
std::vector<std::string> 
T_Loaded_label_traits<Dummy>::s_strings;

template <class Dummy>
std::map<unsigned, typename T_Loaded_label_traits<Dummy>::Label>
T_Loaded_label_traits<Dummy>::s_atom_serial_number_to_label;

typedef T_Loaded_label_traits<> Loaded_label_traits;

#endif
