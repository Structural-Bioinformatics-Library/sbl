#ifndef _ABS_MODELS_NO_LABEL_TRAITS_HPP_
#define _ABS_MODELS_NO_LABEL_TRAITS_HPP_

//! \file No_label_traits.hpp
//!
//! \brief Model of SystemLabelTraits for no label.
//!
//! \details Dependency level: 0

#ifndef _STL_STRING_
#define _STL_STRING_
#include <string>
#endif

#ifndef _STL_ASSERT_H_
#define _STL_ASSERT_H_
#include <assert.h>
#endif

//! \ingroup system-label-traits
//! \brief Traits class defining no system's label.
template <class _Dummy = void>
struct No_label_traits
{

  //! \brief Enumerate all the systems' labels of a kind (partners or mediators).
  enum System_label
    {
    };

  //! \brief Return the number of systems' labels of a kind (partners or mediators).
  inline static unsigned get_number_of_systems_labels(void)
  {
    return 0;
  }

  //! \brief Return the parent of the input label, or the label itself if it has no parent.  
  inline static System_label get_parent_of(System_label label)
  {
    switch(label)
      {
      default     :assert(false);
      }
  }

  //! \brief Return a string representing the label.
  static std::string to_string(System_label label)
  {
    switch(label)
      {
      default     :assert(false);
      }
  }

  //! \brief Predicate checking that an atom has to be assigned to one of the primitive labels.
  template <System_label PRIMITIVE_LABEL>
  struct Select_by_primitive_label
  {

  public:

    template <class Atom>
    bool operator()(const Atom& atom)const
    {
      return false;
    }

    static System_label get_system_label(int index)
    {
      return (System_label)0;
    }

    static int get_system_index(System_label label)
    {
      return -1;
    }

    static void set_system_index(System_label label, int index)
    {
    }

  };
  
};

template <class Dummy>
std::map<int, typename No_label_traits<Dummy>::System_label>
No_label_traits<Dummy>::Select_by_primitive_label::
s_system_indices;

#endif
