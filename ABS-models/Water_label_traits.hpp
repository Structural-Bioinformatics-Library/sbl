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

#ifndef _STL_ASSERT_H_
#define _STL_ASSERT_H_
#include <assert.h>
#endif

//! \ingroup system-label-traits
//! \brief Traits class defining mediators' labels for water.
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
  
};

#endif
