#ifndef _CSB_ATOM_REPRESENTATION_FOR_MOLECULAR_SYSTEM_HPP_
#define _CSB_ATOM_REPRESENTATION_FOR_MOLECULAR_SYSTEM_HPP_

//! \file Atom_representation_for_molecular_system.hpp
//!
//! \brief Wrapper for representing an atom of a molecular system in the \f$\alpha\f$-complex.
//!
//! \details Dependency level: 0

#ifndef _ESBTL_ATOM_CLASSIFIER_H_
#define _ESBTL_ATOM_CLASSIFIER_H_
#include <ESBTL/atom_classifier.h>
#endif

#ifndef _BOOST_SERIALIZATION_NVP_HPP_
#define _BOOST_SERIALIZATION_NVP_HPP_
#include <boost/serialization/nvp.hpp>
#endif

#ifndef _BOOST_SERIALIZATION_NVP_HPP_
#define _BOOST_SERIALIZATION_SPLIT_MEMBER_HPP_
#include <boost/serialization/split_member.hpp>
#endif

namespace CSB{

  //List of classes
  template <class Atom>  
  struct T_Atom_representation_for_molecular_system;

  //! \brief Wrapper for representing an atom of a molecular system in the \f$\alpha\f$-complex.
  //! \tparam _Atom Representation of an atom from the ESBTL library.
  template < class _Atom>  
  struct T_Atom_representation_for_molecular_system
  {

    //! \name Public Types
    //! @{

  public:

    //! \brief  Representation of an atom from the ESBTL library.
    typedef  _Atom                                           Atom;

    //! \brief The class itself.
    typedef T_Atom_representation_for_molecular_system<Atom> Self;
      
  private:
      
    //! \brief Number type used for coordinates of the atom.
    typedef typename Atom::Point_3::R::Kernel::FT            FT;
      
    //! \brief Classifier for retrieving the name and the radius of an atom.
    typedef ESBTL::Generic_classifier
    <ESBTL::Name_and_radius_of_atom< FT, Atom > >            Atom_classifier;

    //! @}
    //! \name Attributes
    //! @{

  private:

    Atom            m_atom;
      
    Atom_classifier m_classifier;

    //! @}
    //! \name Accessors
    //! @{

  public:

    //! \brief Access to the ESBTL atom.
    const Atom& get_atom(void)const;

    //! @}
    //! \name Modifiers
    //! @{

  public:

    //! \brief Set the ESBTL atom.
    void set_atom(const Atom& atom);

    //! @}
    //! \name Serialization
    //! @{
	
  public:
            
    friend class boost::serialization::access;
      
    //! \brief Serialize the class into the archive ar, feeding ar with the atom name, the chain identifier, the residue sequence number and the residue name.
    template<class Archive> void save(Archive& ar, const unsigned version)const;
      
    //! \brief There is no posible load, this function being provided only for compatibility.
    template<class Archive> void load(Archive& ar, const unsigned version);
            
    BOOST_SERIALIZATION_SPLIT_MEMBER();

    //! @}

  };//end struct T_Atom_representation_for_molecular_system

    //Implementation

  template <class Atom>  
  const Atom&
  T_Atom_representation_for_molecular_system<Atom>::
  get_atom(void)const
  {
    return this->m_atom;
  }

  template <class Atom>  
  void
  T_Atom_representation_for_molecular_system<Atom>::
  set_atom(const Atom& atom)
  {
    this->m_atom = atom;
  }
    
  template <class Atom> 
  template<class Archive>
  void
  T_Atom_representation_for_molecular_system<Atom>::
  save(Archive& ar, const unsigned version)const
  {
    std::string name = this->m_classifier.get_properties(this->m_atom).name;
    ar & boost::serialization::make_nvp("Atom_name", name);
    name = this->m_atom.chain_identifier();
    ar & boost::serialization::make_nvp("Chain_identifier", name);
    name = this->m_atom.residue_name();
    ar & boost::serialization::make_nvp("Residue_name", name);
    unsigned i = this->m_atom.residue_sequence_number();
    ar & boost::serialization::make_nvp("Residue_sequence_number", i);
  }
    
  template <class Atom> 
  template<class Archive>
  void
  T_Atom_representation_for_molecular_system<Atom>::
  load(Archive& ar, const unsigned version)
  {
    assert(false);
  }

};//end namespace CSB

#endif
