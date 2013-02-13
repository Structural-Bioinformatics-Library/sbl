#ifndef _ABS_MODELS_WATER_MEDIATOR_TRAITS_HPP_
#define _ABS_MODELS_WATER_MEDIATOR_TRAITS_HPP_

//! \file Water_mediator_traits.hpp
//!
//! \brief Model of PartnerTraits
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
struct Water_mediator_traits;

//! \brief Traits class defining Partner_types for no mediator.
struct Water_mediator_traits
{

  //! \name Public Types
  //! @{

public:

  //! \brief The class itself.
  typedef Water_mediator_traits Self;

  //! \brief Enum representing the different partners. It has to start at 0.
  enum Partner_type
    {
      W_TYPE = 0,
      X_TYPE
    };

  //! @}
  //! \name Static Accessors
  //! @{

public:

  //! \brief Return the number of main partners.
  inline static unsigned get_number_of_partner_types(void)
  {
    return 2;
  }

  //! \brief Return the direct parent of the type, or the type itself if it has no parent.
  inline static Partner_type get_parent_of(Partner_type type)
  {
    switch(type)
      {
      case X_TYPE : return X_TYPE;
      case W_TYPE : return W_TYPE;
      default     :assert(false);
      }
  }

  //! \brief Return a string corresponding to the type.
  inline static std::string to_string(Partner_type type)
  {
    switch(type)
      {
      case X_TYPE : return "X";
      case W_TYPE : return "W";
      default     :assert(false);
      }
  }

  //! @}

};//end struct Water_mediator_traits

#endif
