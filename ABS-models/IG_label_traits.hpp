#ifndef _ABS_MODELS_IG_LABEL_TRAITS_HPP_
#define _ABS_MODELS_IG_LABEL_TRAITS_HPP_

//! \file IG_label_traits.hpp
//!
//! \brief Model of SystemLabelTraits for immunoglobulin (IG) hierarchical partners' labels.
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
//! \brief Traits class defining  hierarchical partners' labels for immunoglobulin (IG).
struct IG_label_traits
{

  //! \brief Enumerate all the systems' labels of a kind (partners or mediators).
  enum System_label
    {
      IG_TYPE = 0,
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
    return 7;
  }

  //! \brief Return the parent of the input label, or the label itself if it has no parent.  
  inline static System_label get_parent_of(System_label label)
  {
    switch(label)
      {
      case IG_TYPE : return IG_TYPE;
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
      case C1_TYPE : return "C1";
      case C2_TYPE : return "C2";
      case H1_TYPE : return "H1";
      case L1_TYPE : return "L1";
      case H2_TYPE : return "H2";
      case L2_TYPE : return "L2";
      default     :assert(false);
      }
  }
  
};

#endif
