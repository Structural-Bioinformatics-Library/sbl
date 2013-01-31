#ifndef _ABS_MODELS_ESBTL_DEFAULT_TRAITS_HPP_
#define _ABS_MODELS_ESBTL_DEFAULT_TRAITS_HPP_

//! \file ESBTL_default_traits.hpp
//!
//! \brief Model of ESBTLTraits
//!
//! \details Dependency level: 0

#ifndef _ESBTL_DEFAULT_H_
#define _ESBTL_DEFAULT_H_
#include <ESBTL/default.h>
#endif

#ifndef _ESBTL_CGAL_EPIC_KERNEL_WITH_ATOM_H_
#define _ESBTL_CGAL_EPIC_KERNEL_WITH_ATOM_H_
#include <ESBTL/CGAL/EPIC_kernel_with_atom.h>
#endif

#ifndef _ESBTL_ATOM_CLASSIFIER_H_
#define _ESBTL_ATOM_CLASSIFIER_H_
#include <ESBTL/atom_classifier.h>
#endif

//List of classes
struct ESBTL_default_traits;

//! \brief Traits class defining the default types related to the ESBTL library.
struct ESBTL_default_traits
{
  
  //! \name Public Types
  //! @{

public:

  //! \brief The class it self.
  typedef ESBTL_default_traits                                        Self;

  //! \brief Geoemtric Kernel from CGAL library used for atom representation.
  typedef ESBTL::CGAL::EPIC_kernel_with_atom                          Geometric_kernel;

  //! \brief Selector by default of a line when reading a PDB file.
  typedef ESBTL::PDB_line_selector                                    PDB_line_selector;

  //! \brief Format by default of a line when reading a PDB file.
  typedef ESBTL::PDB::Line_format<>                                   PDB_line_format;

  //! \brief Molecular system by default.
  typedef ESBTL::Default_system                                       Molecular_system;

  //! \brief Model by default of a molecular system.
  typedef Molecular_system::Model                                     Model;

  //! \brief Representation of an atom in a default molecular system.
  typedef Molecular_system::Atom                                      Atom;
  
  //! \brief Functor building molecular systems from an input file.
  typedef ESBTL::All_atom_system_builder
  <Molecular_system>                                                  All_atom_system_builder;

  //! \brief Default occupancy policy of atoms when reading a PDB file.
  typedef ESBTL::Accept_none_occupancy_policy
  <PDB_line_format>                                                   Accept_none_occupancy_policy;

  //! \brief Default accessor to properties associated to an atom (here, its name and its radius).
  typedef ESBTL::Generic_classifier
  <ESBTL::Name_and_radius_of_atom<double, Atom> >                     Atom_classifier;

  //! @}

};//end struct ESBTL_default_traits

#endif
