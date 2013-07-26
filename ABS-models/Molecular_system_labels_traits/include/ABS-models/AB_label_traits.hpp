#ifndef _ABS_MODELS_AB_LABEL_TRAITS_HPP_
#define _ABS_MODELS_AB_LABEL_TRAITS_HPP_

//! \file AB_label_traits.hpp
//!
//! \brief Model of SystemLabelTraits for binary molecular complexes A and B.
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

#ifndef _ESBTL_ATOM_SELECTORS_H_
#define _ESBTL_ATOM_SELECTORS_H_
#include <ESBTL/atom_selectors.h>
#endif

//! \ingroup system-label-traits
//! \brief Traits class defining partners' labels for binary molecular complexes A and B.
template <class _Dummy = void>
struct AB_label_traits
{

  //! \brief Enumerate the two possible labels A and B.
  enum System_label
    {
      A_LABEL = 0,
      B_LABEL
    };

  //! \brief Count the number of labels, that is always 2.
  inline static unsigned get_number_of_systems_labels(void)
  {
    return 2;
  }
  
  //! \brief All labels being primitives, return the input label itself.
  inline static System_label get_parent_of(System_label label)
  {
    switch(label)
      {
      case A_LABEL : return A_LABEL;
      case B_LABEL : return B_LABEL;
      default     :assert(false);
      }
  }

  //! \brief Return the string representation of the labels.
  static std::string to_string(System_label label)
  {
    switch(label)
      {
      case A_LABEL : return "A";
      case B_LABEL : return "B";
      default     :assert(false);
      }
  }

  //! \brief Predicate selecting input atoms if they are in the specified molecular chains.
  struct Select_by_primitive_label
  {

  private:

    //! \brief ESBTL predicate selecting input atoms if they are in the specified molecular chains.
    ESBTL::Select_by_chainids  m_selector;

    //! \brief Map for indices of molecular systems to their corresponding primitive labels.
    static std::map<int, System_label>    s_system_indices;

  public:

    //! \brief The predicate is initialized with a set of molecular chains represented by their name in the string partners.
    Select_by_primitive_label(const std::string& partners)
      :  m_selector(partners)
    {
    }

  public:

    //! \brief The predicate itself: note that hetero-atoms and hydrogen are automatically discarded.
    template <class Atom>
    bool operator()(const Atom& atom)const
    {
      if(atom.first.is_hetatm()) 
	return false;
      if(atom.first.get_element(atom.second).compare("H") == 0)
	return false;
      return this->m_selector(atom);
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
std::map<int, typename AB_label_traits<Dummy>::System_label>
AB_label_traits<Dummy>::Select_by_primitive_label::
s_system_indices;

#endif
