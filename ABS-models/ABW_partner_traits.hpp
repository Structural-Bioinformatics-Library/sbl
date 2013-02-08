#ifndef _ABS_MODELS_ABW_PARTNER_TRAITS_HPP_
#define _ABS_MODELS_ABW_PARTNER_TRAITS_HPP_

//! \file ABW_partner_traits.hpp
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
struct ABW_partner_traits;

//! \brief Traits class defining Partner_type and Interface_edge_type, taking account of water.
struct ABW_partner_traits
{

  //! \name Public Types
  //! @{

public:

  //! \brief The class itself.
  typedef ABW_partner_traits Self;

  //! \brief Enum representing the different partners. It has to start at 0.
  enum Partner_type
    {
      A_TYPE = 0,
      B_TYPE,
      W_TYPE,
      Wi_TYPE,
      Wb_TYPE,
      X_TYPE
    };

  //! \brief Representation of the type of an interface edge.
  typedef std::pair<Partner_type, Partner_type> Interface_edge_type;

  //! @}
  //! \name Static Accessors
  //! @{

public:

  //! \brief Check that the traits class authorize water molecules (always true).
  inline static bool is_with_water(void)
  {
    return true;
  }

  //! \brief Return the water type.
  inline static Partner_type get_water_type(void)
  {
    return Self::W_TYPE;
  }

  //! \brief Return the water interface type.
  inline static Partner_type get_water_interface_type(void)
  {
    return Self::Wi_TYPE;
  }

  //! \brief Return the water bulk type.
  inline static Partner_type get_water_bulk_type(void)
  {
    return Self::Wb_TYPE;
  }

  //! \brief Return the number of Partner_type (always 6).
  inline static unsigned get_number_of_types(void)
  {
    return Self::X_TYPE + 1;
  }
  
  //! \brief Return the number of Interface_edge_type (always 2).
  inline static unsigned get_number_of_interface_edge_types(void)
  {
    return 2;
  }

  //! \brief Return the number of main partners (always 3).
  inline static unsigned get_number_of_partners(void)
  {
    return Self::W_TYPE;
  }

  //! \brief Return the Partner_type as a string.
  inline static std::string get_partner_type_as_string(Partner_type p_type)
  {
    switch(p_type)
      {
      case Self::A_TYPE  : return "A";
      case Self::B_TYPE  : return "B";
      case Self::W_TYPE  : return "W";
      case Self::Wi_TYPE : return "Wi";
      case Self::Wb_TYPE : return "Wb";
      case Self::X_TYPE  : return "X";
      default      : assert(false);
      }
  }
  
  //! \brief Return the ith Interface_edge_type.
  inline static Interface_edge_type get_interface_edge_type(unsigned i)
  {
    switch(i)
      {
      case  0: return Interface_edge_type(ABW_partner_traits::A_TYPE, 
					  ABW_partner_traits::B_TYPE);
      case  1: return Interface_edge_type(ABW_partner_traits::A_TYPE, 
					  ABW_partner_traits::Wi_TYPE);
      case  2: return Interface_edge_type(ABW_partner_traits::B_TYPE, 
					  ABW_partner_traits::Wi_TYPE);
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

};//end struct ABW_partner_traits

#endif
