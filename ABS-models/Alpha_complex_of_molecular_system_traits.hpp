#ifndef _ABS_MODELS_ALPHA_COMPLEX_OF_MOLECULAR_SYSTEM_TRAITS_HPP_
#define _ABS_MODELS_ALPHA_COMPLEX_OF_MOLECULAR_SYSTEM_TRAITS_HPP_

//! \file Alpha_complex_of_molecular_system_traits.hpp
//!
//! \brief Define Model of AlphaComplexOfMolecularSystemTraits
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
template <typename AtomRep>
struct T_Alpha_complex_of_molecular_system_traits;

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

  //! @}
  //! \name Accessors
  //! @{

public:

  inline const Atom& get_atom(void)const
  {
    return this->m_atom;
  }

  //! @}
  //! \name Modifiers
  //! @{

public:

  inline void set_atom(const Atom& atom)
  {
    this->m_atom = atom;
  }

  //! @}

};//end struct T_Atom_representation_in_triangulation

//! \ingroup alpha-complex-traits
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

#endif
