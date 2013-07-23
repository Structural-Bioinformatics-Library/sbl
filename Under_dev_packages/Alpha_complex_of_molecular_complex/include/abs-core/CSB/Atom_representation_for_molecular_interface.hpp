#ifndef _CSB_ATOM_REPRESENTATION_FOR_MOLECULAR_INTERFACE_HPP_
#define _CSB_ATOM_REPRESENTATION_FOR_MOLECULAR_INTERFACE_HPP_

//! \file Atom_representation_for_molecular_interface.hpp
//!
//! \brief Wrapper for representing an atom of a molecular interface in the \f$\alpha\f$-complex.
//!
//!
//! \details Dependency level: 1

#ifndef _CSB_ATOM_REPRESENTATION_FOR_MOLECULAR_SYSTEM_HPP_
#include "CSB/Atom_representation_for_molecular_system.hpp"
#endif

namespace CSB{

  //List of classes
  template <class Atom, class PartnerLabelTraits, class MediatorLabelTraits, class AtomRepBase>  
  struct T_Atom_representation_for_molecular_interface;

  //! \brief Wrapper for representing an atom of a molecular interface in the \f$\alpha\f$-complex.
  //! \tparam _Atom Representation of an atom from the ESBTL library.
  //! \tparam _PartnerLabelTraits Model of \ref system-label-traits for partners' labels.
  //! \tparam _MediatorLabelTraits Model of \ref system-label-traits for mediators' labels.
  //! \tparam _AtomRepBase Base wrapper for the atom, that is by default the structure CSB::T_Atom_representation_for_molecular_system.
  template <class _Atom, class _PartnerLabelTraits, class _MediatorLabelTraits, class _AtomRepBase = T_Atom_representation_for_molecular_system<_Atom> >  
  struct T_Atom_representation_for_molecular_interface
    : public _AtomRepBase
  {

    //! \name Public Types
    //! @{

  public:

    //! \brief Representation of an atom from the ESBTL library.
    typedef  _Atom                                           Atom;

    //! \brief Model of \ref system-label-traits for partners' labels.
    typedef  _PartnerLabelTraits                             PartnerLabelTraits;

    //! \brief Model of \ref system-label-traits for mediators' labels.
    typedef  _MediatorLabelTraits                            MediatorLabelTraits;

    //! \brief Base wrapper for the atom, that is by default the structure CSB::T_Atom_representation_for_molecular_system.
    typedef  _AtomRepBase                                    AtomRepBase;

    //! \brief The class itself.
    typedef T_Atom_representation_for_molecular_interface
    <Atom, PartnerLabelTraits, MediatorLabelTraits, AtomRepBase>Self;
      
    //! \brief Synonym of AtomRepBase for inheritance. 
    typedef AtomRepBase                                      Base;
      
    //! \brief Representation of a partner's label.
    typedef typename PartnerLabelTraits::System_label        Partner_label;

    //! \brief Representation of a mediator's label.
    typedef typename MediatorLabelTraits::System_label       Mediator_label;

    //! \brief Representation of a system's label, that can be either a partner or a mediator.
    union System_label
    {
      Partner_label  partner;
      Mediator_label mediator;
    };

    //! @}
    //! \name Attributes
    //! @{

  private:
      
    //! \brief The label attached to the atom.
    System_label    m_label;
      
    //! \brief Check that the atom is in a partner.
    bool            m_is_partner;
            
    //! \brief Check that the atom is in a mediator.
    bool            m_is_mediator;

    //! @}
    //! \name Accessors
    //! @{

  public:

      
    //! \brief Check that the atom is in a partner.
    bool is_partner(void)const;

    //! \brief Check that the atom is in a mediator.
    bool is_mediator(void)const;

    //! \brief Get the partner's label of the atom.
    //! \pre The atom is in a partner.
    Partner_label get_partner_label(void)const;

    //! \brief Get the mediator's label of the atom.
    //! \pre The atom is in a mediator.
    Mediator_label get_mediator_label(void)const;

    //! @}
    //! \name Modifiers
    //! @{

  public:

    //! \brief Set the ESBTL atom and deduces if it is in a partner or a mediator.

    //! \details It iterates over all the partners' and mediators'
    //! primitive labels and find the one that is associated to the
    //! same molecular system index than this atom. See the
    //! structure Select_by_primitive_label of \ref
    //! system-label-traits for more details.
    void set_atom(const Atom& atom);

    //! @}
    //! \name Serialization
    //! @{
	
  public:
            
    friend class boost::serialization::access;
      
    //! \brief Serialize the class into the archive ar, feeding ar with the basics features provided by \ref CSB::T_Atom_representation_for_molecular_interface::Base "Base", and the system's name containing the atom.
    template<class Archive> void save(Archive& ar, const unsigned version)const;
      
    //! \brief There is no posible load, this function being provided only for compatibility.
    template<class Archive> void load(Archive& ar, const unsigned version);
            
    BOOST_SERIALIZATION_SPLIT_MEMBER();
      
    //! @}

  };//end struct T_Atom_representation_for_molecular_interface

    //Implementation

  template <class Atom, class PartnerLabelTraits, class MediatorLabelTraits, class AtomRepBase>  
  bool
  T_Atom_representation_for_molecular_interface<Atom, PartnerLabelTraits, MediatorLabelTraits, AtomRepBase>::
  is_partner(void)const
  {
    return this->m_is_partner;
  }

  template <class Atom, class PartnerLabelTraits, class MediatorLabelTraits, class AtomRepBase>  
  bool
  T_Atom_representation_for_molecular_interface<Atom, PartnerLabelTraits, MediatorLabelTraits, AtomRepBase>::
  is_mediator(void)const
  {
    return this->m_is_mediator;
  }

  template <class Atom, class PartnerLabelTraits, class MediatorLabelTraits, class AtomRepBase>  
  typename PartnerLabelTraits::System_label
  T_Atom_representation_for_molecular_interface<Atom, PartnerLabelTraits, MediatorLabelTraits, AtomRepBase>::
  get_partner_label(void)const
  {
    assert(this->is_partner());
    return this->m_label.partner;
  }

  template <class Atom, class PartnerLabelTraits, class MediatorLabelTraits, class AtomRepBase>  
  typename MediatorLabelTraits::System_label
  T_Atom_representation_for_molecular_interface<Atom, PartnerLabelTraits, MediatorLabelTraits, AtomRepBase>::
  get_mediator_label(void)const
  {
    assert(this->is_mediator());
    return this->m_label.mediator;
  }

  template <class Atom, class PartnerLabelTraits, class MediatorLabelTraits, class AtomRepBase>  
  void
  T_Atom_representation_for_molecular_interface<Atom, PartnerLabelTraits, MediatorLabelTraits, AtomRepBase>::
  set_atom(const Atom& atom)
  {
    Base::set_atom(atom);
    if(PartnerLabelTraits::Select_by_primitive_label::has_system_index(atom.system_index()))
      {
	this->m_is_partner = true;
	this->m_is_mediator = false;
	this->m_label.partner = PartnerLabelTraits::Select_by_primitive_label::
	  get_system_label(atom.system_index());
      }
    else if(MediatorLabelTraits::Select_by_primitive_label::has_system_index(atom.system_index()))
      {
	this->m_is_mediator = true;
	this->m_is_partner = false;
	this->m_label.mediator = MediatorLabelTraits::Select_by_primitive_label::
	  get_system_label(atom.system_index());
      }
    else
      {
	this->m_is_mediator = false;
	this->m_is_partner = false;
      }
  }
    
  template <class Atom, class PartnerLabelTraits, class MediatorLabelTraits, class AtomRepBase> 
  template<class Archive>
  void
  T_Atom_representation_for_molecular_interface<Atom, PartnerLabelTraits, MediatorLabelTraits, AtomRepBase>::
  save(Archive& ar, const unsigned version)const
  {
    Base::save(ar, version);
    if(this->is_partner())
      {
	std::string str = PartnerLabelTraits::to_string(this->get_partner_label());
	ar & boost::serialization::make_nvp("Partner_label", str);
      }
    else if(this->is_mediator())
      {
	std::string str = MediatorLabelTraits::to_string(this->get_mediator_label());
	ar & boost::serialization::make_nvp("Mediator_label", str);	
      }
    else
      {
	std::string str = "no_label";
	ar & boost::serialization::make_nvp("Extra_label", str);	
      }
  }
    
  template <class Atom, class PartnerLabelTraits, class MediatorLabelTraits, class AtomRepBase> 
  template<class Archive>
  void
  T_Atom_representation_for_molecular_interface<Atom, PartnerLabelTraits, MediatorLabelTraits, AtomRepBase>::
  load(Archive& ar, const unsigned version)
  {
    assert(false);
  }

};//end namespace CSB

#endif
