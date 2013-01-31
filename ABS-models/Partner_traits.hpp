#ifndef _ABS_MODELS_PARTNER_TRAITS_HPP_
#define _ABS_MODELS_PARTNER_TRAITS_HPP_

//! \file Partner_traits.hpp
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
struct Partner_traits;
struct Partner_with_water_traits;

//! \brief Traits class defining Partner_type and Interface_edge_type.
struct Partner_traits
{

  //! \name Public Types
  //! @{

public:

  //! \brief The class itself.
  typedef Partner_traits Self;

  //! \brief Enum representing the different partners. It has to start at 0.
  enum Partner_type
    {
      A_TYPE = 0,
      B_TYPE,
      X_TYPE
    };

  //! \brief Representation of the type of an interface edge.
  typedef std::pair<Partner_type, Partner_type> Interface_edge_type;

  //! @}
  //! \name Private Static Attributes
  //! @{

private:

  //! \brief The set of authorized interface edge types.
  static const Interface_edge_type              INTERFACE_EDGE_TYPES[];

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
    return Self::INTERFACE_EDGE_TYPES[i];
  }

  //! @}

};//end struct Partner_traits


//! \brief Traits class defining Partner_type and Interface_edge_type, taking account of water.
struct Partner_with_water_traits
{

  //! \name Public Types
  //! @{

public:

  //! \brief The class itself.
  typedef Partner_with_water_traits Self;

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
  //! \name Private Static Attributes
  //! @{

private:

  //! \brief The set of authorized interface edge types.
  static const Interface_edge_type              INTERFACE_EDGE_TYPES[];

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
    return Self::INTERFACE_EDGE_TYPES[i];
  }

  //! @}

};//end struct Partner_with_water_traits

const Partner_traits::Interface_edge_type
Partner_traits::INTERFACE_EDGE_TYPES[1] =
  {
    Partner_traits::Interface_edge_type(Partner_traits::A_TYPE, Partner_traits::B_TYPE)
  };

const Partner_with_water_traits::Interface_edge_type
Partner_with_water_traits::INTERFACE_EDGE_TYPES[2] =
  {
    Partner_with_water_traits::Interface_edge_type(Partner_with_water_traits::A_TYPE, 
						   Partner_with_water_traits::B_TYPE),
    Partner_with_water_traits::Interface_edge_type(Partner_with_water_traits::A_TYPE, 
						   Partner_with_water_traits::Wi_TYPE)
  };

#endif
