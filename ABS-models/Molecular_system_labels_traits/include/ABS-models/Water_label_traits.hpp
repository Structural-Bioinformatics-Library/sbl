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

  //! \brief Enumerate one label for the water.
  enum System_label
    {
      W_LABEL = 0
    };

  //! \brief Count the number of labels, that is always 1.
  inline static unsigned get_number_of_systems_labels(void)
  {
    return 1;
  }

  //! \brief Since there is only one label, return the label itself.  
  inline static System_label get_parent_of(System_label label)
  {
    switch(label)
      {
      case W_LABEL : return W_LABEL;
      default     :assert(false);
      }
  }

  //! \brief Return a string representing the label.
  static std::string to_string(System_label label)
  {
    switch(label)
      {
      case W_LABEL : return "W";
      default     :assert(false);
      }
  }


  //! \brief Predicate selecting input atoms if they are in the specified molecular chains.
  struct Select_by_primitive_label
  {

  private:

    //! \brief Map for indices of molecular systems to their corresponding primitive labels.
    static std::map<int, System_label>    s_system_indices;

  public:

    //! \brief The predicate itself: note that it uses the residue name of the atom for checking if it is water (hydrogens are discarded). 
    template <class Atom>
    bool operator()(const Atom& atom)const
    {
      if(atom.first.get_element(atom.second).compare("H") == 0)
	return false;
      return atom.first.get_residue_name(atom.second).find("HOH") != std::string::npos;
    }

    //! \brief Check that a given system index is associated to a primitive label.
    static bool has_system_index(int index)
    {
      return 
	Select_by_primitive_label::s_system_indices.find(index) !=
	Select_by_primitive_label::s_system_indices.end();
    }

    //! \brief Access to the primitive label associated to a system index.
    //! \pre The system index is associated to a primitive label.
    static System_label get_system_label(int index)
    {
      assert(Select_by_primitive_label::has_system_index(index));
      return Select_by_primitive_label::s_system_indices.find(index)->second;
    }

    //! \brief Associate a system index to a primitive label.
    //! \pre The system index is not yet associated to a primitive label.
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
