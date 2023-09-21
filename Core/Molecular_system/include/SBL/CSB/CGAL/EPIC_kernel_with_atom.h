#pragma once

#include "../Molecular_system.h"
#include "../Default_system_items.hpp"

#include <CGAL/Cartesian.h>
#include <CGAL/Filtered_kernel.h>

namespace SBL{
  namespace CSB{

//~ template <class K>
//~ class Construct_atom_3 : public CGAL::CartesianKernelFunctors::Construct_point_3<K>{
//~ public:
    //~ #ifndef CGAL_CFG_MATCHING_BUG_6
    //~ using CGAL::CartesianKernelFunctors::Construct_point_3<K>::operator();
    //~ #else

    //~ #endif

    //~ template <class Items,class Point_base_3>
    //~ typename
    //~ K::Point_3 operator()(const Molecular_system<Items, Point_base_3>& atom) const {
    //~ return typename K::Point_3(0,0,0);
    //~ }

//~ };


//Kernel for atoms
// K_ is the new kernel, and K_Base is the old kernel
    template < typename K_, typename K_Base >
    class Cartesian_kernel_base
      : public K_Base::template Base<K_>::Type
    {
    public:
      typedef K_                                    Kernel;
      typedef typename Molecular_system<Default_system_items,typename K_Base::Point_3 >::Atom  Point_3;

      //~ typedef Construct_atom_3<K_>                          Construct_point_3;
      //~ Construct_point_3 construct_point_3_object() const {return Construct_point_3();}

      template < typename Kernel2 >
      struct Base { typedef Cartesian_kernel_base<Kernel2, K_Base>  Type; };
    };


    template < typename FT_ >
    struct Kernel_with_atom
      : public CGAL::Type_equality_wrapper<
        Cartesian_kernel_base<Kernel_with_atom<FT_>, CGAL::Simple_cartesian<FT_> >,
        Kernel_with_atom<FT_> >
    {};



//Kernel for coarse grain
// K_ is the new kernel, and K_Base is the old kernel
    template < typename K_, typename K_Base >
    class Cartesian_kernel_base_cg
      : public K_Base::template Base<K_>::Type
    {
      typedef typename Molecular_system<System_items_with_coarse_grain,typename K_Base::Point_3 >::Atom Atom;
    public:
      typedef K_                                          Kernel;
      typedef Coarse_atom<Atom,typename K_Base::Point_3>  Point_3;

      template < typename Kernel2 >
      struct Base { typedef Cartesian_kernel_base_cg<Kernel2, K_Base>  Type; };
    };


    template < typename FT_ >
    struct Kernel_with_coarse_atom
      : public CGAL::Type_equality_wrapper<
        Cartesian_kernel_base_cg<Kernel_with_coarse_atom<FT_>, CGAL::Simple_cartesian<FT_> >,
        Kernel_with_coarse_atom<FT_> >
    {};

/** Short cut type to define an all atom system with atom type being a point of CGAL kernel EPIC_kernel_with_atom*/
    typedef Molecular_system<Default_system_items, CGAL::Simple_cartesian<double>::Point_3 >             Default_system;
/** Short cut type to defined an exact predicates inexact constructions CGAL kernel with an atom as point type.
 *
 *See http://www.cgal.org/Manual/3.5/doc_html/cgal_manual/Kernel_23_ref/Class_Exact_predicates_inexact_constructions_kernel.html*/
    typedef CGAL::Filtered_kernel< Kernel_with_atom<double> >                                            EPIC_kernel_with_atom;

/** Short cut type to define an coarse grain system with coarse grain atom type being a point of CGAL kernel EPIC_kernel_with_atom*/
    typedef Molecular_system<System_items_with_coarse_grain, CGAL::Simple_cartesian<double>::Point_3 >   System_with_coarse_grain;
    /** Short cut type to defined an exact predicates inexact constructions CGAL kernel with an atom as point type.
     *
     *See http://www.cgal.org/Manual/3.5/doc_html/cgal_manual/Kernel_23_ref/Class_Exact_predicates_inexact_constructions_kernel.html*/
    typedef CGAL::Filtered_kernel< Kernel_with_coarse_atom<double> >                                     EPIC_kernel_with_coarse_atom;
  } //namespace CSB
} //namespace SBL
