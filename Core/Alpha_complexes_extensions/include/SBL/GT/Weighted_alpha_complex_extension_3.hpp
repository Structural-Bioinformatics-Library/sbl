#ifndef _SBL_GT_WEIGHTED_ALPHA_COMPLEX_EXTENSION_3_HPP_
#define _SBL_GT_WEIGHTED_ALPHA_COMPLEX_EXTENSION_3_HPP_

/** \file Weighted_alpha_complex_extension_3.hpp
   \brief Simple predicates and constructions for the CGAL 3D Weighted alpha-complex.
   \author Tom Dreyfus
   \details 
   <b>Namespace</b>: GT\n

   <b>Dependency level</b>: 2\n
 
   <b>Dependency list</b> :

   \li SBL/GT/Delaunay_triangulation_extension_3.hpp

   \li SBL/GT/Spherical_kernel_extension_3.hpp

   \li SBL/CADS/Union_find.hpp
 
   <b>External Dependency list</b> :

   \li CGAL

*/

#ifndef _STL_ASSERT_H_
#define _STL_ASSERT_H_
#include <assert.h>
#endif

#ifndef _STL_UTILITY_
#define _STL_UTILITY_
#include <utility>
#endif

#ifndef _BOOST_TUPLE_TUPLE_HPP_
#define _BOOST_TUPLE_TUPLE_HPP_
#include <boost/tuple/tuple.hpp>
#endif

#ifndef _SBL_GT_DELAUNAY_TRIANGULATION_EXTENSION_3_HPP_
#include <SBL/GT/Delaunay_triangulation_extension_3.hpp>
#endif

#ifndef _SBL_GT_SPHERICAL_KERNEL_EXTENSION_3_HPP_
#include <SBL/GT/Spherical_kernel_extension_3.hpp>
#endif

#ifndef _SBL_CADS_UNION_FIND_HPP_
#include <SBL/CADS/Union_find.hpp>
#endif

namespace SBL
{
  
  namespace GT
  {

    //List of classes
    template <class WeightedAlphaComplex3>  class T_Weighted_alpha_complex_extension_3;
    
    /**
       \addPackageComponent{Alpha_complexes_extensions,
     
       \class T_Weighted_alpha_complex_extension_3
     
       \brief Defines simple predicates and constructions structure over a 3D weighted \f$\alpha\f$-complex.

       \tparam WeightedAlphaComplex3 A Model of the 3D Weighted \f$\alpha\f$-complex of the CGAL Library.
       }
     
    */
    template<class WeightedAlphaComplex3>
    class T_Weighted_alpha_complex_extension_3
      : public T_Delaunay_triangulation_extension_3<WeightedAlphaComplex3>
    {
      
    public:

      typedef T_Weighted_alpha_complex_extension_3
      <WeightedAlphaComplex3>                               Self;

      typedef T_Delaunay_triangulation_extension_3
      <WeightedAlphaComplex3>                               Base;

      //! \internal
      //! \name Public Types
      //! @{
      
    public:

      //! \internal
      //! \brief Geometric Traits class associated to the 3D Weighted \f$\alpha\f$-complex.
      typedef typename WeightedAlphaComplex3::Geom_traits   Geom_traits;

      //! \internal
      //! \brief Geometric Kernel of the 3D Weighted \f$\alpha\f$-complex
      typedef typename Geom_traits::Kernel                   Kernel;

      //! \internal
      //! \brief Representation of a 3D point.
      typedef typename Kernel::Point_3                       Point_3;

      //! @}
      //! \name Public Types
      //! @{
      
    public:

      //! \copydoc T_Delaunay_triangulation_extension_3::FT
      typedef typename Kernel::FT                            FT;

      //! \copydoc T_Delaunay_triangulation_extension_3::Segment_3
      typedef typename Kernel::Segment_3                     Segment_3;

      //! \copydoc T_Triangulation_extension_3_base::Vertex_handle
      typedef typename WeightedAlphaComplex3::Vertex_handle Vertex_handle;

      //! \copydoc T_Triangulation_extension_3_base::Cell_handle
      typedef typename WeightedAlphaComplex3::
      Cell_handle                                             Cell_handle;

      //! \copydoc T_Triangulation_extension_3_base::Edge
      typedef typename WeightedAlphaComplex3::Edge           Edge;

      //! \copydoc T_Triangulation_extension_3_base::Facet
      typedef typename WeightedAlphaComplex3::Facet          Facet;

      //! @}
      //! \name Circular Arc Orientation
      //! @{

    public:

      struct Is_counter_clockwise_oriented;

      //! @}
      //! \name Inheritence
      //! @{

    public:

      //! \copydoc T_Triangulation_extension_3_base::Canonical_edge
      typedef typename Base::Canonical_edge                      Canonical_edge;

      //! \copydoc T_Triangulation_extension_3_base::Canonical_facet
      typedef typename Base::Canonical_facet                     Canonical_facet;

      //! \copydoc T_Triangulation_extension_3_base::Get_other_two_edges
      typedef typename Base::Get_other_two_edges                 Get_other_two_edges;

      //! \copydoc T_Triangulation_extension_3_base::Get_common_facet 
      typedef typename Base::Get_common_facet                    Get_common_facet;

      //! \copydoc T_Triangulation_extension_3_base::Is_coface
      typedef typename Base::Is_coface                           Is_coface;

      //! \copydoc T_Delaunay_triangulation_extension_3::Get_dual_of_edge
      typedef typename Base::Get_dual_of_edge                    Get_dual_of_edge;

      //! \copydoc T_Delaunay_triangulation_extension_3::Get_area_of_dual_of_edge
      typedef typename Base::Get_area_of_dual_of_edge            Get_area_of_dual_of_edge;

      //! \copydoc T_Delaunay_triangulation_extension_3::Get_dual_of_facet
      typedef typename Base::Get_dual_of_facet                   Get_dual_of_facet;

      //! \copydoc T_Delaunay_triangulation_extension_3::Get_squared_length_of_dual_of_facet
      typedef typename Base::Get_squared_length_of_dual_of_facet Get_squared_length_of_dual_of_facet;

      //! @}

    };//end class T_Weighted_alpha_complex_extension_3

    //Implementation

    //! \brief Predicate checking that a facet of the 3D Weighted \f$\alpha\f$-complex is counter-clockwise oriented.

    //! \details It uses the predicate from the input 3D Spherical
    //! kernel and applies it to the ordered vertices of the input
    //! facet.
    //! \tparam SphericalKernel3 Traits class defining constructions and predicates related to 3D Spheres.
    template<class WeightedAlphaComplex3>
    struct 
    T_Weighted_alpha_complex_extension_3<WeightedAlphaComplex3>::
    Is_counter_clockwise_oriented
    {

      //! \name Functors
      //! @{

    public:

      //! \brief Checks that a facet of the 3D Weighted \f$\alpha\f$-complex is counter-clockwise oriented.
      //! \details Note that the vertices of a cell of the 3D Weighted
      //! \f$\alpha\f$-complex are sorted such that all the cells have
      //! the same orientation: checking the order of vertices is
      //! sufficient for checking the orientation of a facet.
      //! \pre the cell (v_1, v_2, v_3, v_4) exists and is not in the alpha-complex.
      //! \pre the facet (v_1, v_2, v_3) is in the alpha-complex and not interior.
      inline bool operator()(Vertex_handle v_1, 
			     Vertex_handle v_2,
			     Vertex_handle v_3,
			     Vertex_handle v_4,
			     const WeightedAlphaComplex3& A)const
      {
	Cell_handle c;
	int i, j, k, l;
	bool is_cell = A.is_cell(v_1, v_2, v_3, v_4, c, i, j, k, l);
	assert(is_cell);
	assert(A.classify(c) == WeightedAlphaComplex3::EXTERIOR);
	assert(A.classify(Facet(c, l)) == WeightedAlphaComplex3::SINGULAR||
	       A.classify(Facet(c, l)) == WeightedAlphaComplex3::REGULAR);

	if(i < j && j < k)
	  return true;
	if(j < k && k < i)
	  return true;
	if(k < i && i < j)
	  return true;

	return false;
      }


      //! @}

    };//end struct T_Is_counter_clockwise_oriented

  }//end namespace GT

}//end namespace SBL

#endif
