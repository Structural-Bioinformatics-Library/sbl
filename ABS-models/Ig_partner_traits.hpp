#ifndef _ABS_MODELS_IG_PARTNER_TRAITS_HPP_
#define _ABS_MODELS_IG_PARTNER_TRAITS_HPP_

//! \file IG_partner_traits.hpp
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
struct Ig_partner_traits;

//! \brief Traits class defining Partner_types for immuno-globulins.
struct Ig_partner_traits
{

  //! \name Public Types
  //! @{

public:

  //! \brief The class itself.
  typedef Ig_partner_traits          Self;

  //! \brief Enum representing the different partners. It has to start at 0.
  enum Partner_type
    {
      A_TYPE = 0,
      B_TYPE,
      H_TYPE,
      L_TYPE,
      H1_TYPE,
      H2_TYPE,
      L1_TYPE,
      L2_TYPE
    };

  //! @}
  //! \name Static Accessors
  //! @{

public:

  //! \brief Return the number of main partners.
  inline static unsigned get_number_of_partner_types(void)
  {
    return 8;
  }

  //! \brief Return the direct parent of the type, or the type itself if it has no parent.
  inline static Partner_type get_parent_of(Partner_type type)
  {
    switch(type)
      {
      case A_TYPE : return A_TYPE;
      case B_TYPE : return B_TYPE;
      case H_TYPE : return A_TYPE;
      case L_TYPE : return A_TYPE;
      case H1_TYPE: return H_TYPE;
      case H2_TYPE: return H_TYPE;
      case L1_TYPE: return L_TYPE;
      case L2_TYPE: return L_TYPE;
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
      case H_TYPE : return "H";
      case L_TYPE : return "L";
      case H1_TYPE: return "H1";
      case H2_TYPE: return "H2";
      case L1_TYPE: return "L1";
      case L2_TYPE: return "L2";
      default     :assert(false);
      }
  }

  //! @}

};//end struct T_Ig_partner_traits

#endif
