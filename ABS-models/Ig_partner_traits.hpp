#ifndef _ABS_MODELS_IG_PARTNER_TRAITS_HPP_
#define _ABS_MODELS_IG_PARTNER_TRAITS_HPP_

#ifndef _STL_STRING_
#define _STL_STRING_
#include <string>
#endif

#ifndef _STL_ASSERT_H_
#define _STL_ASSERT_H_
#include <assert.h>
#endif

//! \page partner-traits
//! \struct Ig_partner_traits
//! \brief Traits class defining Partner_types for immuno-globulins.
//! \details Traits class defining Partner_types for immuno-globulins.
struct Ig_partner_traits
{

public:

  typedef Ig_partner_traits          Self;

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

public:

  inline static unsigned get_number_of_partner_types(void)
  {
    return 8;
  }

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

};//end struct Ig_partner_traits

#endif
