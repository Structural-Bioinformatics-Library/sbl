#ifndef _ABS_MODELS_AB_LABEL_TRAITS_HPP_
#define _ABS_MODELS_AB_LABEL_TRAITS_HPP_

//! \file AB_label_traits.hpp
//!
//! \brief Model of SystemLabelTraits for binary partners' labels A and B.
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
//! \brief Traits class defining partners' labels for binary molecular complexes A and B.
struct AB_label_traits
{

  //! \brief Enumerate all the systems' labels of a kind (partners or mediators).
  enum System_label
    {
      A_TYPE = 0,
      B_TYPE
    };

  //! \brief Return the number of systems' labels of a kind (partners or mediators).
  inline static unsigned get_number_of_systems_labels(void)
  {
    return 2;
  }

  //! \brief Return the parent of the input label, or the label itself if it has no parent.  
  inline static System_label get_parent_of(System_label label)
  {
    switch(label)
      {
      case A_TYPE : return A_TYPE;
      case B_TYPE : return B_TYPE;
      default     :assert(false);
      }
  }

  //! \brief Return a string representing the label.
  static std::string to_string(System_label label)
  {
    switch(label)
      {
      case A_TYPE : return "A";
      case B_TYPE : return "B";
      default     :assert(false);
      }
  }
  
};

#endif
