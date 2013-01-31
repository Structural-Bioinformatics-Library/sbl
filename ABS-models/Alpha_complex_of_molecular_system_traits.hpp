#ifndef _ABS_MODELS_ALPHA_COMPLEX_OF_MOLECULAR_SYSTEM_TRAITS_HPP_
#define _ABS_MODELS_ALPHA_COMPLEX_OF_MOLECULAR_SYSTEM_TRAITS_HPP_

//! \file Alpha_complex_of_molecular_system_traits.hpp
//!
//! \brief Define Model of AlphaComplexOfMolecularSystemTraits and AlphaComplexOfMolecularInterfaceTraits
//!
//! \details Dependency level: 0

#ifndef _CGAL_REGULAR_TRIANGULATION_EUCLIDEAN_TRAITS_3_H_
#define _CGAL_REGULAR_TRIANGULATION_EUCLIDEAN_TRAITS_3_H_
#include <CGAL/Regular_triangulation_euclidean_traits_3.h>
#endif

#ifndef _CGAL_TRIANGULATION_VERTEX_BASE_WITH_INFO_3_H_
#define _CGAL_TRIANGULATION_VERTEX_BASE_WITH_INFO_3_H_
#include <CGAL/Triangulation_vertex_base_with_info_3.h>
#endif

#ifndef _CGAL_REGULAR_TRIANGULATION_3_H_
#define _CGAL_REGULAR_TRIANGULATION_3_H_
#include <CGAL/Regular_triangulation_3.h>
#endif

#ifndef _CGAL_FIXED_ALPHA_SHAPE_VERTEX_BASE_3_H_
#define _CGAL_FIXED_ALPHA_SHAPE_VERTEX_BASE_3_H_
#include <CGAL/Fixed_alpha_shape_vertex_base_3.h>
#endif

#ifndef _CGAL_FIXED_ALPHA_SHAPE_CELL_BASE_3_H_
#define _CGAL_FIXED_ALPHA_SHAPE_CELL_BASE_3_H_
#include <CGAL/Fixed_alpha_shape_cell_base_3.h>
#endif

#ifndef _CGAL_FIXED_ALPHA_SHAPE_3_H_
#define _CGAL_FIXED_ALPHA_SHAPE_3_H_
#include <CGAL/Fixed_alpha_shape_3.h>
#endif

//List of classes
template <typename ESBTLTraits>
struct T_Atom_representation_in_triangulation;
template <typename ESBTLTraits, typename PartnerTraits>
struct T_Atom_representation_in_triangulation_with_partners;
template <typename AtomRep>
struct T_Alpha_complex_of_molecular_system_traits;
template <typename ESBTLTraits, typename PartnerTraits>
struct T_Alpha_complex_of_molecular_interface_traits;

//! \brief Representation of an atom in a triangulation
//! \details Aims to be the Info attached to a vertex.
//! \tparam _ESBTLTraits Traits class defining structures used in ESBTL.
template <typename _ESBTLTraits>
struct T_Atom_representation_in_triangulation
{

  //! \name Public Types
  //! @{

public:

  //! \brief Traits class defining structures used in ESBTL.
  typedef _ESBTLTraits                           ESBTLTraits;
  
  //! \brief The class itself.
  typedef T_Atom_representation_in_triangulation
  <ESBTLTraits>                                  Self;

  //! \brief The Representation of an atom in ESBTL.
  typedef typename ESBTLTraits::Atom             Atom;

  //! @}
  //! \name Attributes
  //! @{

private:
  
  //! \brief The ESBTL atom
  Atom  m_atom;

  //! \brief index allowing to find the biochemical properties of this atom
  int   m_biochemical_type;

  //! @}
  //! \name Accessors
  //! @{

public:

  inline const Atom& get_atom(void)const
  {
    return this->m_atom;
  }

  inline int get_biochemical_type(void)const
  {
    return this->m_biochemical_type;
  }

  //! @}
  //! \name Modifiers
  //! @{

public:

  inline void set_atom(const Atom& atom)
  {
    this->m_atom = atom;
  }

  inline void set_biochemical_type(int biochemical_type)
  {
    this->m_biochemical_type = biochemical_type;
  }

  //! @}

};//end struct T_Atom_representation_in_triangulation

//! \brief Representation of an atom in a triangulation with attached information about its partner type.
//! \details Aims to be the Info attached to a vertex.
//! \tparam _ESBTLTraits Traits class defining structures used in ESBTL.
//! \tparam _PartnerTraits Traits class defining the partner types in an interface.
template <typename _ESBTLTraits, typename _PartnerTraits>
struct T_Atom_representation_in_triangulation_with_partners :
  public T_Atom_representation_in_triangulation<_ESBTLTraits>
{

  //! \name Public Types
  //! @{

public:
  
  //! \brief Traits class defining structures used in ESBTL.
  typedef _ESBTLTraits                                         ESBTLTraits;
  
  //! \brief Traits class defining the partner types in an interface.
  typedef _PartnerTraits                                       PartnerTraits;
  
  //! \brief The class itself.
  typedef T_Atom_representation_in_triangulation_with_partners
  <ESBTLTraits, PartnerTraits>                                 Self;

  //! \brief Base class, that the base representation of an atom in a triangulation.
  typedef T_Atom_representation_in_triangulation<ESBTLTraits>  Base;

  //! \brief Representation of the type of a partner.
  typedef typename PartnerTraits::Partner_type                 Partner_type; 

  //! @}
  //! \name Attributes
  //! @{

private:
  
  //! \brief Partner_type attached to this atom.
  Partner_type m_p_type;

  //! @}
  //! \name Accessors
  //! @{

public:

  inline Partner_type get_partner_type(void)const
  {
    return this->m_p_type;
  }

  //! @}
  //! \name Modifiers
  //! @{

public:

  inline void set_partner_type(Partner_type p_type)
  {
    this->m_p_type = p_type;
  }

  //! @}

};//end struct T_Atom_representation_in_triangulation_with_partners

//! \brief Default traits class for an alpha-complex of molecular system.
//! \tparam _AtomRep Representation of an atom in a triangulation.
template <typename _AtomRep>
struct T_Alpha_complex_of_molecular_system_traits
{

  //! \name Public Types
  //! @{

public:

  //! \brief Representation of an atom in a triangulation.
  typedef _AtomRep                                             AtomRep;
  
  //! \brief The class itself.
  typedef T_Alpha_complex_of_molecular_system_traits
  <AtomRep>                                                    Self;

  //! \brief Traits class defining structures used in ESBTL
  typedef typename AtomRep::ESBTLTraits                        ESBTL_traits;

  //! \brief Geoemtric Kernel from CGAL library used for atom representation.
  typedef typename ESBTL_traits::Geometric_kernel              Geometric_kernel;

  //! \brief Traits class for the regular triangulation in 3D.
  typedef CGAL::Regular_triangulation_euclidean_traits_3
  <Geometric_kernel>                                           Triangulation_traits;

  //! \brief Base class for the representation of a vertex in the alpha-complex.
  typedef CGAL::Fixed_alpha_shape_vertex_base_3
  <Triangulation_traits>                                       Vertex_base;

  //! \brief Base class for the representation of a vertex with an attached atom.
  typedef CGAL::Triangulation_vertex_base_with_info_3
  <AtomRep, Triangulation_traits, Vertex_base>                 Vertex_base_with_info;

  //! \brief Base class for the representation of a cell in the alpha-complex.
  typedef CGAL::Fixed_alpha_shape_cell_base_3
  <Triangulation_traits>                                        Cell_base;

  //! \brief Data Structure for the triangulation of the alpha-complex.
  typedef CGAL::Triangulation_data_structure_3
  <Vertex_base_with_info, Cell_base>                            Triangulation_DS;

  //! \brief Base regular triangulation of the alpha-complex.
  typedef CGAL::Regular_triangulation_3
  <Triangulation_traits, Triangulation_DS>                      Regular_triangulation;

  //! \brief Definition of the alpha-complex.
  typedef CGAL::Fixed_alpha_shape_3<Regular_triangulation>      Alpha_complex;

  //! @}

};//end struct T_Alpha_complex_of_molecular_system_traits

template <typename _ESBTLTraits, typename _PartnerTraits>
struct T_Alpha_complex_of_molecular_interface_traits :
  public T_Alpha_complex_of_molecular_system_traits
<T_Atom_representation_in_triangulation_with_partners<_ESBTLTraits, _PartnerTraits> >
{

  //! \name Public Types
  //! @{

public:

  //! \brief Traits class defining structures used in ESBTL.
  typedef _ESBTLTraits                                  ESBTLTraits;

  //! \brief Traits class defining the partner types in an interface.
  typedef _PartnerTraits                                PartnerTraits;

  //! \brief The class itself.
  typedef T_Alpha_complex_of_molecular_interface_traits
  <ESBTLTraits, PartnerTraits>                          Self;

  //! \brief Base traits class, that defines the alpha-complex of a molecular system.
  typedef T_Alpha_complex_of_molecular_system_traits
  <T_Atom_representation_in_triangulation_with_partners
  <ESBTLTraits, PartnerTraits> >                        Base;

  //! \brief Synonym of PartnerTraits.
  typedef PartnerTraits                                 Partner_traits;

  //! @}

};//end struct T_Alpha_complex_of_molecular_interface_traits

#endif
