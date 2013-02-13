#ifndef _ABS_MODELS_AB_PARTNER_TRAITS_HPP_
#define _ABS_MODELS_AB_PARTNER_TRAITS_HPP_

//! \file AB_partner_traits.hpp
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
struct AB_partner_traits;

//! \brief Traits class defining Partner_types for immuno-globulins.
struct AB_partner_traits
{

  //! \name Public Types
  //! @{

public:

  //! \brief The class itself.
  typedef AB_partner_traits          Self;

  //! \brief Enum representing the different partners. It has to start at 0.
  enum Partner_type
    {
      A_TYPE = 0,
      B_TYPE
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
      case A_TYPE : return A_TYPE;
      case B_TYPE : return B_TYPE;
      default     :assert(false);
      }
  }

  //! \brief Return a string corresponding to the type
  static std::string to_string(Partner_type type)
  {
    switch(type)
      {
      case A_TYPE : return "A";
      case B_TYPE : return "B";
      default     :assert(false);
      }
  }

  //! @}

};//end struct T_AB_partner_traits

#endif
