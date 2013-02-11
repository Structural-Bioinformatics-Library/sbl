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

//! \brief Traits class defining Partner_type and Interface_edge_type.
struct AB_partner_traits
{

  //! \name Public Types
  //! @{

public:

  //! \brief The class itself.
  typedef AB_partner_traits Self;

  //! \brief Enum representing the different partners. It has to start at 0.
  enum Partner_type
    {
      A_TYPE = 0,
      B_TYPE = 1,
      X_TYPE
    };

  //! \brief Representation of the type of an interface edge.
  typedef std::pair<Partner_type, Partner_type> Interface_edge_type;

  //! @}
  //! \name Static Accessors
  //! @{

public:

  //! \brief Check that the traits class authorize water molecules (always false).
  inline static bool is_with_water(void)
  {
    return false;
  }

  //! \brief Return the X_TYPE.
  inline static Partner_type get_water_type(void)
  {
    return X_TYPE;
  }

  //! \brief Return the X_TYPE.
  inline static Partner_type get_water_interface_type(void)
  {
    return X_TYPE;
  }

  //! \brief Return the X_TYPE.
  inline static Partner_type get_water_bulk_type(void)
  {
    return X_TYPE;
  }

  //! \brief Return the number of Partner_type (always 3).
  inline static unsigned get_number_of_types(void)
  {
    return X_TYPE + 1;
  }
  
  //! \brief Return the number of Interface_edge_type (always 1).
  inline static unsigned get_number_of_interface_edge_types(void)
  {
    return 1;
  }

  //! \brief Return the number of main partners (always 2).
  inline static unsigned get_number_of_partners(void)
  {
    return X_TYPE;
  }

  //! \brief Return the Partner_type as a string.
  inline static std::string get_partner_type_as_string(Partner_type p_type)
  {
    switch(p_type)
      {
      case A_TYPE : return "A";
      case B_TYPE : return "B";
      case X_TYPE : return "X";
      default     : assert(false);
      }
  }
  
  //! \brief Return the ith Interface_edge_type.
  inline static Interface_edge_type get_interface_edge_type(unsigned i)
  {
    switch(i)
      {
      case 0 : return Interface_edge_type(AB_partner_traits::A_TYPE, 
					  AB_partner_traits::B_TYPE);
      default: assert(false);
      }
  }

  //! \brief Return the Interface_edge_type as a string.
  inline static std::string get_interface_edge_type_as_string(const Interface_edge_type& ie_type)
  {
    return 
      Self::get_partner_type_as_string(ie_type.first) + 
      Self::get_partner_type_as_string(ie_type.second);
  }

  //! @}

};//end struct AB_partner_traits

#endif
