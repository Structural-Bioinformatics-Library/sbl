#ifndef _ABS_MODELS_IGAg_LABEL_TRAITS_HPP_
#define _ABS_MODELS_IGAg_LABEL_TRAITS_HPP_

//! \file IGAg_label_traits.hpp
//!
//! \brief Model of SystemLabelTraits for immunoglobulin (IG) hierarchical partners' labels with its antigen (Ag).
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
//! \brief Traits class defining  hierarchical partners' labels for immunoglobulin (IG) with an antigen (Ag).
template <class _Dummy = void>
struct IGAg_label_traits
{

  //! \brief Enumerate the hierarchical labels in a IG-Ag complex.
  enum System_label
    {
      IG_LABEL = 0,
      AG_LABEL,
      C1_LABEL,
      C2_LABEL,
      H1_LABEL,
      L1_LABEL,
      H2_LABEL,
      L2_LABEL
    };

  //! \brief Count the number of labels, that is always 8.
  inline static unsigned get_number_of_systems_labels(void)
  {
    return 8;
  }

  //! \brief IG and Ag are the roots of the hierarchy, and H1, L1, H2, L2 and Ag are the leaves of the hierarchy. 
  inline static System_label get_parent_of(System_label label)
  {
    switch(label)
      {
      case IG_LABEL : return IG_LABEL;
      case AG_LABEL : return AG_LABEL;
      case C1_LABEL : return IG_LABEL;
      case C2_LABEL : return IG_LABEL;
      case H1_LABEL : return C1_LABEL;
      case L1_LABEL : return C1_LABEL;
      case H2_LABEL : return C2_LABEL;
      case L2_LABEL : return C2_LABEL;
      default     :assert(false);
      }
  }

  //! \brief Return a string representing the label.
  static std::string to_string(System_label label)
  {
    switch(label)
      {
      case IG_LABEL : return "IG";
      case AG_LABEL : return "Ag";
      case C1_LABEL : return "C1";
      case C2_LABEL : return "C2";
      case H1_LABEL : return "H1";
      case L1_LABEL : return "L1";
      case H2_LABEL : return "H2";
      case L2_LABEL : return "L2";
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
      : m_selector(partners)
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
std::map<int, typename IGAg_label_traits<Dummy>::System_label>
IGAg_label_traits<Dummy>::Select_by_primitive_label::
s_system_indices;

#endif
