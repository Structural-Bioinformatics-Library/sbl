#ifndef _SBL_GT_WEIGHTED_ALPHA_COMPLEX_EXTENSION_3_HPP_
#define _SBL_GT_WEIGHTED_ALPHA_COMPLEX_EXTENSION_3_HPP_

/** \file Weighted_alpha_complex_extension_3.hpp
   \brief Simple predicates and constructions for the CGAL 3D Weighted alpha-complex.
   \author Tom Dreyfus
   \details 
   <b>Namespace</b>: GT\n

   <b>Dependency level</b>: 2\n
 
   <b>Dependency list</b> :

   \li ABS-core/GT/Delaunay_triangulation_extension_3.hpp

   \li ABS-core/GT/Spherical_kernel_extension_3.hpp

   \li ABS-core/CADS/Union_find.hpp
 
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

      //! \copydoc T_Triangulation_extension_3::Vertex_handle
      typedef typename WeightedAlphaComplex3::Vertex_handle Vertex_handle;

      //! \copydoc T_Triangulation_extension_3::Cell_handle
      typedef typename WeightedAlphaComplex3::
      Cell_handle                                             Cell_handle;

      //! \copydoc T_Triangulation_extension_3::Edge
      typedef typename WeightedAlphaComplex3::Edge           Edge;

      //! \copydoc T_Triangulation_extension_3::Facet
      typedef typename WeightedAlphaComplex3::Facet          Facet;

      //! @}
      //! \name Circular Arc Orientation
      //! @{

    public:

      struct Is_counter_clockwise_oriented;

      //! @}
      //! \name Betti numbers
      //! @{

    public:

    
      template< template <class T>
		class UnionFind =SBL::CADS::T_Union_find_contains_with_map>
      struct T_Get_Betti_numbers;

      //! @}
      //! \name Inheritence
      //! @{

    public:

      //! \copydoc T_Triangulation_extension_3::Canonical_edge
      typedef typename Base::Canonical_edge                      Canonical_edge;

      //! \copydoc T_Triangulation_extension_3::Canonical_facet
      typedef typename Base::Canonical_facet                     Canonical_facet;

      //! \copydoc T_Triangulation_extension_3::Get_other_two_edges
      typedef typename Base::Get_other_two_edges                 Get_other_two_edges;

      //! \copydoc T_Triangulation_extension_3::Get_common_facet 
      typedef typename Base::Get_common_facet                    Get_common_facet;

      //! \copydoc T_Triangulation_extension_3::Is_coface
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


    //! \brief Return the Betti number of dimension k of an input alpha-complex.
    //! \details It is templated by a Union-Find algorithm allowing to
    //! use different representation of the data in the Union-Find data
    //! structure. The two models are
    //! SBL::CADS::T_Union_find_contains_with_map and
    //! SBL::CADS::T_Union_find_specializes, the second one allowing a faster
    //! computation. However, vertices and cells of the alpha-complex
    //! should be specialized onto Union-Find vertices in order to use
    //! the second model of Union-Find.
    template<class WeightedAlphaComplex3>
    template< template <class T> class UnionFind>
    struct 
    T_Weighted_alpha_complex_extension_3<WeightedAlphaComplex3>::
    T_Get_Betti_numbers
    {

    private:

      typedef UnionFind<typename WeightedAlphaComplex3::Vertex_handle> Union_find_for_vertices;

      typedef UnionFind<typename WeightedAlphaComplex3::Cell_handle>   Union_find_for_cells;

      //! \name Functors
      //! @{

    public:

      //! \brief Return the Euler characteristic of A.
      inline boost::tuple<unsigned, unsigned, unsigned> operator()(const WeightedAlphaComplex3& A)const
      {
	assert(A.dimension() == 3);
	std::pair<unsigned, unsigned> betti_numbers = this->get_Betti_numbers_of_1_skeleton(A);
	return 
	  boost::make_tuple(betti_numbers.first,
			    this->get_number_of_tunnels(A, betti_numbers.second),
			    this->get_number_of_voids(A));
      }

      //! @}
      //! \name Methods
      //! @{

    private:

      //Compute the number of c.c. of vertices and number of 1-cycles in
      //the 1-skeleton of the alpha-complex.
      inline std::pair<unsigned, unsigned>
      get_Betti_numbers_of_1_skeleton(const WeightedAlphaComplex3& A)const
      {
	unsigned n = 0;
	Union_find_for_vertices uf;
	for(typename WeightedAlphaComplex3::Finite_vertices_iterator 
	      it = A.finite_vertices_begin(); it != A.finite_vertices_end() ; it++)
	  if(A.classify(it) != WeightedAlphaComplex3::EXTERIOR)
	    uf.make_set(it);

	for(typename WeightedAlphaComplex3::Finite_edges_iterator 
	      it = A.finite_edges_begin(); it != A.finite_edges_end() ; it++)
	  if(A.classify(*it) != WeightedAlphaComplex3::EXTERIOR)
	    if(uf.find_set((*it).first->vertex((*it).second)) == 
	       uf.find_set((*it).first->vertex((*it).third)))
	      n++;
	    else
	      uf.union_sets((*it).first->vertex((*it).second),
			    (*it).first->vertex((*it).third));
	  
	return std::make_pair(uf.get_number_of_independent_sets(), n);
      }

      //It is the number of 1-cycles in the 1-skeleton minus the number
      //of facets killing the 1-cycles in the alpha-complex.
      inline unsigned get_number_of_tunnels(const WeightedAlphaComplex3& A,
					    unsigned number_of_1_cycles_in_1_skeleton)const
      {
	unsigned n = 0;

	Union_find_for_cells uf;
	for(typename WeightedAlphaComplex3::All_cells_iterator 
	      it = A.all_cells_begin(); it != A.all_cells_end() ; it++)
	  uf.make_set(it);

	//first link all exterior cells
	for(typename WeightedAlphaComplex3::All_facets_iterator 
	      it = A.all_facets_begin(); it != A.all_facets_end() ; it++)
	  if(A.classify(*it) == WeightedAlphaComplex3::EXTERIOR)
	    uf.union_sets((*it).first, (*it).first->neighbor((*it).second));

	//second count the number of killers of 1-cycle
	for(typename WeightedAlphaComplex3::Finite_facets_iterator 
	      it = A.finite_facets_begin(); it != A.finite_facets_end() ; it++)
	  if(A.classify(*it) != WeightedAlphaComplex3::EXTERIOR)
	    if(uf.find_set((*it).first) != uf.find_set((*it).first->neighbor((*it).second)))
	      uf.union_sets((*it).first, (*it).first->neighbor((*it).second));
	    else
	      n++;

	assert(number_of_1_cycles_in_1_skeleton >= n);
	return number_of_1_cycles_in_1_skeleton - n;
      }

      //It is sufficient to compute the number of c.c. of exterior cells
      //in the alpha-complex.
      inline unsigned get_number_of_voids(const WeightedAlphaComplex3& A)const
      {
	Union_find_for_cells uf;
	for(typename WeightedAlphaComplex3::All_cells_iterator 
	      it = A.all_cells_begin(); it != A.all_cells_end() ; it++)
	  if(A.classify(it) == WeightedAlphaComplex3::EXTERIOR)
	    uf.make_set(it);

	for(typename WeightedAlphaComplex3::All_facets_iterator 
	      it = A.all_facets_begin(); it != A.all_facets_end() ; it++)
	  if(A.classify(*it) == WeightedAlphaComplex3::EXTERIOR)
	    uf.union_sets((*it).first, (*it).first->neighbor((*it).second));
	  
	return uf.is_empty() ? 0 : uf.get_number_of_independent_sets() - 1; 
      }

      //! @}
    
    };//end struct T_Get_Betti_numbers

  }//end namespace GT

}//end namespace SBL

#endif
