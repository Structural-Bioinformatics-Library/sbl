#ifndef _INTERVOR_INSTANTIATIONS_HPP_
#define _INTERVOR_INSTANTIATIONS_HPP_

//Geometry
#ifndef _CGAL_EXACT_PREDICATES_INEXACT_CONSTRUCTIONS_KERNEL_H_
#define _CGAL_EXACT_PREDICATES_INEXACT_CONSTRUCTIONS_KERNEL_H_
#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#endif

typedef CGAL::Exact_predicates_inexact_constructions_kernel    K;

//Biological models

#ifndef _ESBTL_MOLECULAR_SYSTEM_H_
#define _ESBTL_MOLECULAR_SYSTEM_H_
#include <ESBTL/molecular_system.h>
#endif

#ifndef _ESBTL_DEFAULT_H_
#define _ESBTL_DEFAULT_H_
#include <ESBTL/default.h>
#endif

typedef ESBTL::Molecular_system<ESBTL::Default_system_items, 
				K::Point_3>                  Molecular_system;
typedef Molecular_system::Atom                               Atom;

//parsing a PDB file
typedef std::vector<Molecular_system>                        Molecular_system_vector;
typedef ESBTL::All_atom_system_builder<Molecular_system>     All_atom_system_builder;
typedef ESBTL::PDB::Line_format<>                            PDB_line_format;
typedef ESBTL::No_occupancy_policy< PDB_line_format >         No_occupancy_policy;
typedef ESBTL::Accept_all_occupancy_policy< PDB_line_format > Accept_all_occupancy_policy;
typedef ESBTL::Accept_none_occupancy_policy< PDB_line_format >Accept_none_occupancy_policy;
typedef ESBTL::Max_occupancy_policy< PDB_line_format >        Max_occupancy_policy;
typedef ESBTL::Min_occupancy_policy< PDB_line_format >        Min_occupancy_policy;
typedef ESBTL::Atom_list_occupancy_policy< PDB_line_format >  Atom_list_occupancy_policy;

//Manager Options
enum Occ_pol 
  {
    OP_FORBIDDEN,
    OP_ALL,
    OP_NONE,
    OP_MAX,
    OP_MIN,
    OP_LIST
  }; //enum to select the occupancy policy
typedef std::vector<unsigned>                                 Occ_selection_vector;

#ifndef _ABS_MODELS_AB_LABEL_TRAITS_HPP_
#include "AB_label_traits.hpp"
#endif

#ifndef _ABS_MODELS_WATER_LABEL_TRAITS_HPP_
#include "Water_label_traits.hpp"
#endif
//one predicate per primitive type
typedef ESBTL::Generic_line_selector
<AB_label_traits<>::Select_by_primitive_label,
 AB_label_traits<>::Select_by_primitive_label,
 Water_label_traits<>::Select_by_primitive_label>              ABW_line_selector;
 
typedef ESBTL::Line_reader<PDB_line_format, 
			   ABW_line_selector, 
			   All_atom_system_builder>          ABW_line_reader;


//Interface Exploration
#ifndef _CSB_ATOM_REPRESENTATION_FOR_MOLECULAR_INTERFACE_HPP_
#include "CSB/Atom_representation_for_molecular_interface.hpp"
#endif
 
#ifndef _CSB_ALPGA_COMPLEX_OF_MOLECULAR_SySTEM_TRAITS_HPP_
#include "CSB/Alpha_complex_of_molecular_system_traits.hpp"
#endif
 
#ifndef _CSB_MOLECULAR_INTERFACE_EXPLORER_HPP_
#include "CSB/Molecular_interface_explorer.hpp"
#endif
 
using namespace CSB;
typedef T_Atom_representation_for_molecular_interface
<Atom, AB_label_traits<>, Water_label_traits<> >                   Atom_rep;
typedef T_Alpha_complex_of_molecular_system_traits<Atom_rep>  AKMIT;

typedef AKMIT::Construct_alpha_complex_of_molecular_system    Construct_alpha_complex_of_molecular_system;

typedef T_Molecular_interface_explorer<AKMIT>                 Molecular_interface_explorer;
typedef Molecular_interface_explorer::Bicolor_interface       Bicolor_interface;
typedef Molecular_interface_explorer::Mediated_interface      Mediated_interface;
typedef Molecular_interface_explorer::Tricolor_interface      Tricolor_interface;

//Output
#ifndef _BOOST_ARCHIVE_XML_OARCHIVE_HPP_
#define _BOOST_ARCHIVE_XML_OARCHIVE_HPP_
#include <boost/archive/xml_oarchive.hpp>
#endif

#ifndef _STL_IOSTREAM_
#define _STL_IOSTREAM_
#include <iostream>
#endif

#ifndef _STL_FSTREAM_
#define _STL_FSTREAM_
#include <fstream>
#endif

#endif
