#ifndef _ABS_MODELS_NO_MEDIATOR_TRAITS_HPP_
#define _ABS_MODELS_NO_MEDIATOR_TRAITS_HPP_

//! \file No_mediator_traits.hpp
//!
//! \brief Model of MediatorTraits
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

//List of classes
struct No_mediator_traits;

//! \brief Traits class defining Partner_types for no mediator.
struct No_mediator_traits
{

  //! \name Public Types
  //! @{

public:

  //! \brief The class itself.
  typedef No_mediator_traits Self;

  //! \brief Enum representing the different partners. It has to start at 0.
  enum Partner_type
    {
      X_TYPE = 0
    };

  //! @}
  //! \name Static Accessors
  //! @{

public:

  //! \brief Return the number of main partners.
  inline static unsigned get_number_of_partner_types(void)
  {
    return 1;
  }

  //! \brief Return the direct parent of the type, or the type itself if it has no parent.
  inline static Partner_type get_parent_of(Partner_type type)
  {
    switch(type)
      {
      case X_TYPE : return X_TYPE;
      default     :assert(false);
      }
  }

  //! \brief Return a string corresponding to the type.
  inline static std::string to_string(Partner_type type)
  {
    switch(type)
      {
      case X_TYPE : return "X";
      default     :assert(false);
      }
  }

  //! @}

};//end struct No_mediator_traits

#endif
