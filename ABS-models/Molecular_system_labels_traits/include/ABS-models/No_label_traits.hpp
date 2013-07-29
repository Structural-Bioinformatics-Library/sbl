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
struct No_label_traits
{

  //! \brief Enumerate no label.
  enum System_label
    {
    };

  //! \brief Count the number of labels, that is always 0. 
  inline static unsigned get_number_of_systems_labels(void)
  {
    return 0;
  }

  //! \brief Count the number of primitive labels, that is always 0. 
  inline static unsigned get_number_of_primitive_systems_labels(void)
  {
    return 0;
  }

  //! \brief There is no parent since there is no label. 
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

};

#endif
