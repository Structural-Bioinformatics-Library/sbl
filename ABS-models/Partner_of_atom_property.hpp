#ifndef _ABS_MODELS_PARTNER_OF_ATOM_PROPERTY_HPP_
#define _ABS_MODELS_PARTNER_OF_ATOM_PROPERTY_HPP_

//! \file Partner_of_atom_property.hpp
//!
//! \brief Model of PartnerTraits
//!
//! \details Dependency level: 0

#ifndef _STL_STRING_
#define _STL_STRING_
#include <string>
#endif

#ifndef _STL_SSTREAM_
#define _STL_SSTREAM_
#include <sstream>
#endif

//List of classes
template <class SystemTraits, class Atom> struct T_Partner_of_atom_property;

template <class _SystemTraits, class _Atom>
struct T_Partner_of_atom_property
{

  //! \name Public Types
  //! @{

public:

  typedef _SystemTraits                           SystemTraits;

  typedef _Atom                                   Atom;

  typedef T_Partner_of_atom_property
  <SystemTraits, Atom>                            Self;

  typedef typename SystemTraits::
  Partner_traits                                  Partner_traits;

  typedef typename SystemTraits::
  Mediator_traits                                 Mediator_traits;

  typedef typename Partner_traits::
  Partner_type                                    Partner_type;

  typedef typename Mediator_traits::
  Partner_type                                    Mediator_type;

  union System_type
  {
    Partner_type  partner;
    Mediator_type mediator;
  };

  //! @}
  //! \name Concept Types
  //! @{

public:

  //The object type to which properties are associated
  typedef Atom                                     Query_type; 

  //Tthe hash key type, that is the system index
  typedef int                                      Key_type;   

  //! @}
  //! \name Attributes
  //! @{

private:

  bool            m_is_partner;

  System_type     m_type;

  unsigned        m_index;

  //! @}
  //! \name Concept Constructors
  //! @{

public:

  //Constructor using a string stream (from file for example)
  //Defines a new property from a string. index indicates its
  //position in the property vector.
  inline T_Partner_of_atom_property(std::stringstream& ss, unsigned index);

  inline T_Partner_of_atom_property(bool is_partner, System_type type, unsigned index);

  //! @}
  //! \name Accessors
  //! @{

public:

  inline bool is_partner(void)const;

  inline unsigned get_type(void)const;

  //! @}
  //! \name Concept Methods
  //! @{

public:

  //Create a key from a Query_type object
  static inline Key_type make_key(const Query_type& query);

  //Static methods indicating what are the default properties
  //associated 
  //-Dictionary an associative container, mapping a Query_type to
  //            the index of a property.  
  //-Vector_properties is a vector containing all the properties.
  //-The integer returned is the size of the property vector.
  template <class Dictionary, class Vector_properties>
  static inline unsigned default_loader(Dictionary& dict, Vector_properties& vect);

  //Static methods indicating how to add to read a classification
  //  from a string stream (from a file for example) Dictionary is
  //  a container associating an Key_type object to an unsigned
  //  integer (index of the property).  The unsigned integer
  //  return is the index of the property the object is associated
  //  to.
  template <class Dictionary>
  static inline unsigned add_classification(std::stringstream& ss, Dictionary& dict);

  //Static methods to handle extra information read from a string
  //stream (from a file for example).
  static inline void handle_extra(std::stringstream& ss);

  //This function returns the index returned by default when no
  //entry is found in the dictionary.  If the integer returned is
  //-1, then this indicates that no default properties are
  //expected to be provided and will result in an error message.
  static inline int& index_of_default(void);

  //! @}

};//end struct T_Partner_of_atom_property

//Implementation

template <class SystemTraits, class Atom> 
T_Partner_of_atom_property<SystemTraits, Atom>::
T_Partner_of_atom_property(std::stringstream& ss, unsigned index)
  : m_index(index)	
{
  ss >> this->m_is_partner >> this->m_type;
}

template <class SystemTraits, class Atom> 
T_Partner_of_atom_property<SystemTraits, Atom>::
T_Partner_of_atom_property(bool is_partner, System_type type, unsigned index)
  : m_is_partner(is_partner), 
    m_index(index),
    m_type(type)
{
}

template <class SystemTraits, class Atom> 
bool
T_Partner_of_atom_property<SystemTraits, Atom>::
is_partner(void)const
{
  return this->m_is_partner;
}

template <class SystemTraits, class Atom> 
unsigned
T_Partner_of_atom_property<SystemTraits, Atom>::
get_type(void)const
{
  if(this->is_partner())
    return this->m_type.partner;
  else
    return this->m_type.mediator;
}

template <class SystemTraits, class Atom> 
typename T_Partner_of_atom_property<SystemTraits, Atom>::Key_type
T_Partner_of_atom_property<SystemTraits, Atom>::
make_key(const Query_type& query)
{
  return query.system_index();
}

template <class SystemTraits, class Atom> 
template <class Dictionary, class Vector_properties>
unsigned
T_Partner_of_atom_property<SystemTraits, Atom>::
default_loader(Dictionary& dict, Vector_properties& vect)
{
  int system_index = 0;
  for(unsigned i = 0; i < Partner_traits::get_number_of_partner_types(); i++)
    {
      bool is_leaf = true;
      for(unsigned j = 0; j < Partner_traits::get_number_of_partner_types(); j++)
	if(i != j && (Partner_type)i == Partner_traits::get_parent_of((Partner_type)j))
	  is_leaf = false;

      if(is_leaf)
	{
	  dict[system_index] = system_index;
	  System_type type; type.partner = (Partner_type)i;
	  vect.push_back(Self(true, type, system_index));
	  system_index++;
	}
    }

  for(unsigned i = 0; i < Mediator_traits::get_number_of_partner_types(); i++)
    {
      bool is_leaf = true;
      for(unsigned j = 0; j < Mediator_traits::get_number_of_partner_types(); j++)
	if(i != j && (Mediator_type)i == Mediator_traits::get_parent_of((Mediator_type)j))
	  is_leaf = false;

      if(is_leaf)
	{
	  dict[system_index] = system_index;
	  System_type type; type.mediator = (Mediator_type)i;
	  vect.push_back(Self(false, type, system_index));
	  system_index++;
	}
    }

  index_of_default() = system_index - 1;

  return system_index;
}


template <class SystemTraits, class Atom> 
template <class Dictionary>
unsigned
T_Partner_of_atom_property<SystemTraits, Atom>::
add_classification(std::stringstream& ss, Dictionary& dict)
{
  int system_index;
  ss >> system_index;
  unsigned prop;
  ss >> prop;
  dict[system_index]=prop;
  return prop;
}

template <class SystemTraits, class Atom> 
void
T_Partner_of_atom_property<SystemTraits, Atom>::
handle_extra(std::stringstream& ss)
{
}

template <class SystemTraits, class Atom> 
int&
T_Partner_of_atom_property<SystemTraits, Atom>::
index_of_default(void)
{
  static int index_of_default=-1;
  return index_of_default;
}

#endif
