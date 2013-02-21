#ifndef _ABS_MODELS_ESBTL_DEFAULT_TRAITS_HPP_
#define _ABS_MODELS_ESBTL_DEFAULT_TRAITS_HPP_

//Je veux forcer la correspondance entre systemes et types

//SystemTraits va definir les bases pour  Select_by_primitive_type

//En fait c'est l'ordre dans le Generic_line_selector qui va etre
//determinant... Pour eviter la redondance, on fait un
//Select_by_primitive_type<System_type> qui templetera le
//Generic_line_selector

//Interface_classifier supposera que l'ordre des
//Select_by_primitive_type est le meme que celui definit dans
//system_traits, d'abord pour les partners, ensuite pour les mediators

//! \file ESBTL_default_traits.hpp
//!
//! \brief Model of ESBTLTraits
//!
//! \details Dependency level: 0

#ifndef _ESBTL_DEFAULT_H_
#define _ESBTL_DEFAULT_H_
#include <ESBTL/default.h>
#endif

#ifndef _CGAL_EXACT_PREDICATES_INEXACT_CONSTRUCTIONS_KERNEL_H_
#define _CGAL_EXACT_PREDICATES_INEXACT_CONSTRUCTIONS_KERNEL_H_
#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#endif

#ifndef _ESBTL_ATOM_CLASSIFIER_H_
#define _ESBTL_ATOM_CLASSIFIER_H_
#include <ESBTL/atom_classifier.h>
#endif

//List of classes
template <class GeometricKernel> struct T_ESBTL_default_traits;

//! \ingroup esbtl-traits
//! \brief Traits class defining the default types related to the ESBTL library.
template <class _GeometricKernel = CGAL::Exact_predicates_inexact_constructions_kernel>
struct T_ESBTL_default_traits
{
  
  //! \name Public Types
  //! @{

public:

  typedef _GeometricKernel                                            GeometricKernel;

  //! \brief The class it self.
  typedef T_ESBTL_default_traits<GeometricKernel>                     Self;

  //! \brief Geoemtric Kernel from CGAL library used for atom representation.
  typedef GeometricKernel                                             Geometric_kernel;

  typedef typename Geometric_kernel::Point_3                          Point_3;

  //! \brief Molecular system by default.
  typedef ESBTL::Molecular_system<ESBTL::Default_system_items,
				  Point_3>                            Molecular_system;

  //! \brief Model by default of a molecular system.
  typedef typename Molecular_system::Model                            Model;

  //! \brief Representation of an atom in a default molecular system.
  typedef typename Molecular_system::Atom                             Atom;
  
  //! \brief Functor building molecular systems from an input file.
  typedef ESBTL::All_atom_system_builder
  <Molecular_system>                                                  All_atom_system_builder;

  //! \brief Selector by default of a line when reading a PDB file.
  typedef ESBTL::PDB_line_selector                                    PDB_line_selector;

  //! \brief Selector by default of a line when reading a PDB file.
  typedef ESBTL::PDB_line_selector_chain                              PDB_line_selector_chain;

  //! \brief Format by default of a line when reading a PDB file.
  typedef ESBTL::PDB::Line_format<>                                   PDB_line_format;

  //! \brief Format by default of a line when reading a PDB file.
  typedef ESBTL::Line_reader<PDB_line_format, 
			     PDB_line_selector,
			     All_atom_system_builder>                 PDB_line_reader;

  //! \brief Format by default of a line when reading a PDB file.
  typedef ESBTL::Line_reader<PDB_line_format, 
			     PDB_line_selector_chain,
			     All_atom_system_builder>                 PDB_line_reader_chain;

  //! \brief Default occupancy policy of atoms when reading a PDB file.
  typedef ESBTL::No_occupancy_policy
  <PDB_line_format>                                                   No_occupancy_policy;

  //! \brief Default occupancy policy of atoms when reading a PDB file.
  typedef ESBTL::Accept_all_occupancy_policy
  <PDB_line_format>                                                   Accept_all_occupancy_policy;

  //! \brief Default occupancy policy of atoms when reading a PDB file.
  typedef ESBTL::Accept_none_occupancy_policy
  <PDB_line_format>                                                   Accept_none_occupancy_policy;

  //! \brief Default occupancy policy of atoms when reading a PDB file.
  typedef ESBTL::Min_occupancy_policy
  <PDB_line_format>                                                   Min_occupancy_policy;

  //! \brief Default occupancy policy of atoms when reading a PDB file.
  typedef ESBTL::Max_occupancy_policy
  <PDB_line_format>                                                   Max_occupancy_policy;

  //! \brief Default occupancy policy of atoms when reading a PDB file.
  typedef ESBTL::Atom_list_occupancy_policy
  <PDB_line_format>                                                   Atom_list_occupancy_policy;

  //! \brief Default accessor to properties associated to an atom (here, its name and its radius).
  typedef ESBTL::Generic_classifier
  <ESBTL::Name_and_radius_of_atom<double, Atom> >                     Atom_classifier;

  //! @}

};//end struct ESBTL_default_traits

#endif
