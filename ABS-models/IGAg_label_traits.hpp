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

  //! \brief Enumerate all the systems' labels of a kind (partners or mediators).
  enum System_label
    {
      IG_TYPE = 0,
      AG_TYPE,
      C1_TYPE,
      C2_TYPE,
      H1_TYPE,
      L1_TYPE,
      H2_TYPE,
      L2_TYPE
    };

  //! \brief Return the number of systems' labels of a kind (partners or mediators).
  inline static unsigned get_number_of_systems_labels(void)
  {
    return 8;
  }

  //! \brief Return the parent of the input label, or the label itself if it has no parent.  
  inline static System_label get_parent_of(System_label label)
  {
    switch(label)
      {
      case IG_TYPE : return IG_TYPE;
      case AG_TYPE : return AG_TYPE;
      case C1_TYPE : return IG_TYPE;
      case C2_TYPE : return IG_TYPE;
      case H1_TYPE : return C1_TYPE;
      case L1_TYPE : return C1_TYPE;
      case H2_TYPE : return C2_TYPE;
      case L2_TYPE : return C2_TYPE;
      default     :assert(false);
      }
  }

  //! \brief Return a string representing the label.
  static std::string to_string(System_label label)
  {
    switch(label)
      {
      case IG_TYPE : return "IG";
      case AG_TYPE : return "Ag";
      case C1_TYPE : return "C1";
      case C2_TYPE : return "C2";
      case H1_TYPE : return "H1";
      case L1_TYPE : return "L1";
      case H2_TYPE : return "H2";
      case L2_TYPE : return "L2";
      default     :assert(false);
      }
  }

  struct Select_by_primitive_label
  {

  private:

    ESBTL::Select_by_chainids  m_selector;

    static std::map<int, System_label>    s_system_indices;

  public:

    Select_by_primitive_label(const std::string& partners)
      : m_selector(partners)
    {
    }

  public:

    template <class Atom>
    bool operator()(const Atom& atom)const
    {
      if(atom.first.is_hetatm()) 
	return false;
      if(atom.first.get_element(atom.second).compare("H") == 0)
	return false;
      return this->m_selector(atom);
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
std::map<int, typename IGAg_label_traits<Dummy>::System_label>
IGAg_label_traits<Dummy>::Select_by_primitive_label::
s_system_indices;

#endif
