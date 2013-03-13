#ifndef _ABS_MODELS_WATER_LABEL_TRAITS_HPP_
#define _ABS_MODELS_WATER_LABEL_TRAITS_HPP_

//! \file Water_label_traits.hpp
//!
//! \brief Model of SystemLabelTraits for the water mediator's label.
//!
//! \details Dependency level: 0

#ifndef _STL_STRING_
#define _STL_STRING_
#include <string>
#endif

#ifndef _STL_MAP_
#define _STL_MAP_
#include <map>
#endif

#ifndef _STL_ASSERT_H_
#define _STL_ASSERT_H_
#include <assert.h>
#endif

//! \ingroup system-label-traits
//! \brief Traits class defining mediators' labels for water.
template <class _Dummy = void>
struct Water_label_traits
{

  //! \brief Enumerate all the systems' labels of a kind (partners or mediators).
  enum System_label
    {
      W_TYPE = 0
    };

  //! \brief Return the number of systems' labels of a kind (partners or mediators).
  inline static unsigned get_number_of_systems_labels(void)
  {
    return 1;
  }

  //! \brief Return the parent of the input label, or the label itself if it has no parent.  
  inline static System_label get_parent_of(System_label label)
  {
    switch(label)
      {
      case W_TYPE : return W_TYPE;
      default     :assert(false);
      }
  }

  //! \brief Return a string representing the label.
  static std::string to_string(System_label label)
  {
    switch(label)
      {
      case W_TYPE : return "W";
      default     :assert(false);
      }
  }


  //! \brief Predicate checking that an atom has to be assigned to one of the primitive labels.
  struct Select_by_primitive_label
  {

  private:

    static std::map<int, System_label>    s_system_indices;

  public:

    template <class Atom>
    bool operator()(const Atom& atom)const
    {
      if(atom.first.get_element(atom.second).compare("H") == 0)
	return false;
      return atom.first.get_residue_name(atom.second).find("HOH") != std::string::npos;
    }

    static bool has_system_index(int index)
    {
      return 
	Select_by_primitive_label::s_system_indices.find(index) !=
	Select_by_primitive_label::s_system_indices.end();
    }

    static System_label get_system_label(int index)
    {
      assert(Select_by_primitive_label::has_system_index(index));
      return Select_by_primitive_label::s_system_indices.find(index)->second;
    }

    static void add_system_index(int index, System_label label)
    {
      assert(!Select_by_primitive_label::has_system_index(index));
      Select_by_primitive_label::s_system_indices.insert(std::make_pair(index, label));
    }

  };
  
};

template <class Dummy>
std::map<int, typename Water_label_traits<Dummy>::System_label>
Water_label_traits<Dummy>::Select_by_primitive_label::
s_system_indices;

#endif
