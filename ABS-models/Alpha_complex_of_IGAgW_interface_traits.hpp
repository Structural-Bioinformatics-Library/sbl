#ifndef _ABS_MODELS_ALPHA_COMPLEX_OF_IGAGW_INTERFACE_TRAITS_HPP_
#define _ABS_MODELS_ALPHA_COMPLEX_OF_IGAGW_INTERFACE_TRAITS_HPP_

//! \file Alpha_complex_of_IGAgW_interface_traits.hpp
//!
//! \brief Define Model of AlphaComplexOfMolecularInterfaceTraits for a hierarchical interface betwen an immunoglobulin (IG) and an antigen (Ag) mediated by water molecules.
//!
//! \details Dependency level: 1

#ifndef _ESBTL_MOLECULAR_SYSTEM_H_
#define _ESBTL_MOLECULAR_SYSTEM_H_
#include <ESBTL/molecular_system.h>
#endif

#ifndef _CGAL_EXACT_PREDICATES_INEXACT_CONSTRUCTIONS_KERNEL_H_
#define _CGAL_EXACT_PREDICATES_INEXACT_CONSTRUCTIONS_KERNEL_H_
#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#endif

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

#ifndef _ABS_MODELS_IGAG_LABEL_TRAITS_HPP_
#include "IGAg_label_traits.hpp"
#endif

#ifndef _ABS_MODELS_WATER_LABEL_TRAITS_HPP_
#include "Water_label_traits.hpp"
#endif

//! \ingroup alpha-complex-of-molecular-complex-traits
//! \ingroup alpha-complex-of-molecular-interface-traits
//! \brief Model of a traits class defining the alpha-complex and labels for a hierarchical interface betwen an immunoglobulin (IG) and an antigen (Ag) mediated by water molecules.
struct Alpha_complex_of_IGAgW_interface_traits
{

   //! \brief Traits class defining the labels for the partners.
  typedef IGAg_label_traits                                   Partner_label_traits;

   //! \brief Traits class defining the labels for the mediators.
  typedef Water_label_traits                                  Mediator_label_traits;
 
  //! \brief Geometric Kernel with inexact constructions used for defining an atom and the alpha-complex.
  typedef CGAL::Exact_predicates_inexact_constructions_kernel Geometric_kernel;

  //! \brief Representation of 3D point.
  typedef Geometric_kernel::Point_3                           Point_3;

   //! \brief Data structure for a system (from the ESBTL library).
  typedef ESBTL::Molecular_system
  <ESBTL::Default_system_items, Point_3>                      Molecular_system;

  //! \brief Representation of an atom in the molecular system.
  typedef Molecular_system::Molecular_atom                    Molecular_atom;

  union System_label
  {
    Partner_label_traits::System_label partner;
    Mediator_label_traits::System_label mediator;
  };

  struct Atom_representation
  {
    Molecular_atom atom;

    System_label   label;

    bool           is_partner;

    bool           is_mediator;
  };

  //! \brief Traits class for the regular triangulation in 3D.
  typedef CGAL::Regular_triangulation_euclidean_traits_3
  <Geometric_kernel>                                          Triangulation_traits;

  //! \brief Base class for the representation of a vertex in the alpha-complex.
  typedef CGAL::Fixed_alpha_shape_vertex_base_3
  <Triangulation_traits>                                      Vertex_base;

  //! \brief Base class for the representation of a vertex with an attached atom.
  typedef CGAL::Triangulation_vertex_base_with_info_3
  <Atom_representation, Triangulation_traits, Vertex_base>    Vertex_base_with_atom;

  //! \brief Base class for the representation of a cell in the alpha-complex.
  typedef CGAL::Fixed_alpha_shape_cell_base_3
  <Triangulation_traits>                                      Cell_base;

  //! \brief Data Structure for the triangulation of the alpha-complex.
  typedef CGAL::Triangulation_data_structure_3
  <Vertex_base_with_info, Cell_base>                          Triangulation_DS;

  //! \brief Base regular triangulation of the alpha-complex.
  typedef CGAL::Regular_triangulation_3
  <Triangulation_traits, Triangulation_DS>                    Regular_triangulation;

   //! \brief Data structure for an alpha-complex (from the CGAL library).
  typedef CGAL::Fixed_alpha_shape_3<Regular_triangulation>    Alpha_complex;

};

#endif
