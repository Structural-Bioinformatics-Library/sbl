#ifndef _ESBTL_WITH_CGAL_TRAITS_HPP_
#define _ESBTL_WITH_CGAL_TRAITS_HPP_

//! \file ESBTL_with_CGAL_traits.hpp
//! \brief Component of dependency level 0 defining the types for using ESBTL with a CGAL geometric kernel.
//!
//! \author Frederic Cazals
//! \desc
//!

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

#ifndef _ESBTL_CONSTANTS_H_
#define _ESBTL_CONSTANTS_H_
#include <ESBTL/constants.h>
#endif

#ifndef _ESBTL_MOLECULAR_SYSTEM_H_
#define _ESBTL_MOLECULAR_SYSTEM_H_
#include <ESBTL/molecular_system.h>
#endif

#ifndef _ESBTL_PDB_H_
#define _ESBTL_PDB_H_
#include <ESBTL/PDB.h>
#endif

#ifndef _ESBTL_LINE_SELCTORS_H_
#define _ESBTL_LINE_SELCTORS_H_
#include <ESBTL/line_selectors.h>
#endif

#ifndef _ESBTL_BUILDER_H_
#define _ESBTL_BUILDER_H_
#include <ESBTL/builder.h>
#endif

#ifndef _ESBTL_LINE_READER_H_
#define _ESBTL_LINE_READER_H_
#include <ESBTL/line_reader.h>
#endif

#ifndef _ESBTL_ATOM_CLASSIFIER_H_
#define _ESBTL_ATOM_CLASSIFIER_H_
#include <ESBTL/atom_classifier.h>
#endif

#ifndef _ESBTL_OCCUPANCY_HANDLERS_H_
#define _ESBTL_OCCUPANCY_HANDLERS_H_
#include <ESBTL/occupancy_handlers.h>
#endif

namespace LABS{

  template<class GeometricKernel> class T_ESBTL_with_CGAL_traits;
  template<class GeometricKernel, 
	   class VertexInfo>      class T_Alpha_shape_3_for_ESBTL_traits;

  template<class _GeometricKernel = CGAL::Exact_predicates_inexact_constructions_kernel> 
  class T_ESBTL_with_CGAL_traits{
  
    //! \name Public Types

  public:

    typedef _GeometricKernel                                            GeometricKernel;

    typedef T_ESBTL_with_CGAL_traits<GeometricKernel>                   Self;

    typedef typename GeometricKernel::Point_3                           Point_3;

    typedef ESBTL::Molecular_system<ESBTL::Default_system_items,
				    Point_3>                            Molecular_system;

    typedef typename Molecular_system::Atom                             Atom;

    typedef ESBTL::Line_reader<ESBTL::PDB::Line_format<>,
			       ESBTL::PDB_line_selector_chain,
			       ESBTL::All_atom_system_builder
			       <ESBTL_system> >                         Line_reader;

    typedef ESBTL::Generic_classifier<ESBTL::Name_and_radius_of_atom
				      <float, Atom> >                   Atom_classifier;

    typedef ESBTL::Generic_classifier<ESBTL::Name_of_pair>              Edge_classifier;

    typedef ESBTL::No_occupancy_policy<ESBTL::PDB::Line_format<> >      No_occupancy_policy;

    typedef ESBTL::Accept_all_occupancy_policy<ESBTL::PDB::Line_format
					       <> >                     Accept_all_occupancy_policy;

    typedef ESBTL::Accept_none_occupancy_policy<ESBTL::PDB::Line_format
						<> >                    Accept_none_occupancy_policy;

    typedef ESBTL::Max_occupancy_policy<ESBTL::PDB::Line_format<> >     Max_occupancy_policy;

    typedef ESBTL::Min_occupancy_policy<ESBTL::PDB::Line_format<> >     Min_occupancy_policy;

    typedef ESBTL::Atom_list_occupancy_policy<ESBTL::PDB::Line_format
					      <> >                      Atom_list_occupancy_policy;

    typedef unsigned                                                    Atom_biochemical_type;

    typedef unsigned                                                    Edge_biochemical_type;

  };// end class T_ESBTL_with_CGAL_traits


  template<class _GeometricKernel = CGAL::Exact_predicates_inexact_constructions_kernel,
	   class _VertexInfo = typename T_ESBTL_with_CGAL_traits<_GeometricKernel>::Atom > 
  class T_Alpha_shape_3_for_ESBTL_traits{
  
    //! \name Public Types

  public:

    typedef _GeometricKernel                                    GeometricKernel;

    typedef _VertexInfo                                         VertexInfo;

    typedef T_Alpha_shape_3_for_ESBTL_traits<GeometricKernel, 
					     VertexInfo>        Self;

    typedef CGAL::Regular_triangulation_euclidean_traits_3
    <GeometricKernel>                                          Regular_triangulation_euclidean_traits_3;


    typedef CGAL::Fixed_alpha_shape_vertex_base_3
    <Regular_triangulation_euclidean_traits_3>                 Fixed_alpha_shape_vertex_base_3;

    typedef CGAL::Triangulation_vertex_base_with_info_3
    <VertexInfo, Regular_triangulation_euclidean_traits_3, 
     Fixed_alpha_shape_vertex_base_3>                          Fixed_alpha_shape_vertex_base_with_info_3;

    typedef CGAL::Fixed_alpha_shape_cell_base_3
    <Regular_triangulation_euclidean_traits_3>                 Fixed_alpha_shape_cell_base_3;

    typedef CGAL::Triangulation_data_structure_3
    <Fixed_alpha_shape_vertex_base_with_info_3,
     Fixed_alpha_shape_cell_base_3>                            Triangulation_data_structure_3;

    typedef CGAL::Regular_triangulation_3
    <Regular_triangulation_euclidean_traits_3,
     Triangulation_data_structure_3>                           Regular_triangulation_3;

    typedef CGAL::Fixed_alpha_shape_3<Regular_triangulation_3> Fixed_alpha_shape_3;

  }; //end class T_Alpha_shape_3_for_ESBTL_traits

};//end namespace LABS

#endif
