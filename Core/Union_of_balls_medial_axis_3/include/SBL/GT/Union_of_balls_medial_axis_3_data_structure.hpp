// Copyright (c) 2008-2014 Inria Sophia Antipolis - Méditerranée (France).
// All rights reserved.
//
// This file is part of the STRUCTURAL BIOINFORMATICS LIBRARY (SBL, see http://sbl.inria.fr).
// Inria freely grants, for the duration of the copyright, the worldwide non-exclusive right
// to use this file for non-commercial research purposes only.
// This file remains at your institution and is not published, distributed, 
// or otherwise transferred or made available to other than institution employees
// and students involved in research under your supervision.
//
// NO COMMERCIAL USE, EXPLOITATION NOR DISTRIBUTION IS AUTHORIZED BY THIS LICENSE. 
// PLEASE CONTACT Inria IF SUCH USE IS DESIRED (sbl-contact@inria.fr).
//
// This file is provided "as is" and user undertakes to use the file on its own and entire liability. 
// Any express or implied warranties, including, but not limited to, the implied warranties of merchantability 
// and fitness for a particular purpose are disclaimed.
//
// You should have received a copy of the license along with SBL (see LICENSE.txt). 
// If not, see <http://sbl.inria.fr/license>
//
// Author(s)     : Frédéric Cazals
//                 Tom Dreyfus
// Contact       : sbl-contact@inria.fr
//                
#ifndef _SBL_GT_UNION_OF_BALLS_MEDIAL_AXIS_3_DATA_STRUCTURE_HPP_
#define _SBL_GT_UNION_OF_BALLS_MEDIAL_AXIS_3_DATA_STRUCTURE_HPP_

/** \file  Union_of_balls_medial_axis_3_data_structure.hpp
   \brief Representation of the medial axis of the union of 3D balls with a half-edge data structure from CGAL.
   \author Tom Dreyfus
   \details 
   <b>Namespace</b>: GT\n

   <b>Dependency level</b>: 3\n
 
   <b>Dependency list</b> :
 
   <b>External Dependency list</b> :

   \li CGAL

   \li boost/iterator
*/

#ifndef _STL_ASSERT_H_
#define _STL_ASSERT_H_
#include <assert.h>
#endif

#ifndef _BOOST_ITERATOR_TRANSFORM_ITERATOR_HPP_
#define _BOOST_ITERATOR_TRANSFORM_ITERATOR_HPP_
#include <boost/iterator/transform_iterator.hpp>
#endif

#ifndef _CGAL_ENUM_H_
#define _CGAL_ENUM_H_
#include <CGAL/enum.h>
#endif

#ifndef _CGAL_HALFEDGEDS_VERTEX_BASE_H_
#define _CGAL_HALFEDGEDS_VERTEX_BASE_H_
#include <CGAL/HalfedgeDS_vertex_base.h>
#endif

#ifndef _CGAL_HALFEDGEDS_HALFEDGE_BASE_H_
#define _CGAL_HALFEDGEDS_HALFEDGE_BASE_H_
#include <CGAL/HalfedgeDS_halfedge_base.h>
#endif

#ifndef _CGAL_HALFEDGEDS_FACE_BASE_H_
#define _CGAL_HALFEDGEDS_FACE_BASE_H_
#include <CGAL/HalfedgeDS_face_base.h>
#endif

#ifndef _CGAL_HALFEDGEDS_DEFAULT_H_
#define _CGAL_HALFEDGEDS_DEFAULT_H_
#include <CGAL/HalfedgeDS_default.h>
#endif

#ifndef _CGAL_HALFEDGEDS_VECTOR_H_
#define _CGAL_HALFEDGEDS_VECTOR_H_
#include <CGAL/HalfedgeDS_vector.h>
#endif


#ifndef _SBL_GT_DELAUNAY_TRIANGULATION_SPHERICAL_TRAITS_3_HPP_
#include <SBL/GT/Delaunay_triangulation_spherical_traits_3.hpp>
#endif

#ifndef _CGAL_DELAUNAY_TRIANGULATION_3_H_
#define _CGAL_DELAUNAY_TRIANGULATION_3_H_
#include <CGAL/Delaunay_triangulation_3.h>
#endif

#ifndef _CGAL_EXACT_PREDICATES_EXACT_CONSTRUCTIONS_KERNEL_WITH_SQRT_H_
#define _CGAL_EXACT_PREDICATES_EXACT_CONSTRUCTIONS_KERNEL_WITH_SQRT_H_
#include <CGAL/Exact_predicates_exact_constructions_kernel_with_sqrt.h>
#endif

#ifndef _CGAL_ALGEBRAIC_KERNEL_FOR_SPHERES_2_3_H_
#define _CGAL_ALGEBRAIC_KERNEL_FOR_SPHERES_2_3_H_
#include <CGAL/Algebraic_kernel_for_spheres_2_3.h>
#endif

#ifndef _CGAL_SPHERICAL_KERNEL_3_H_
#define _CGAL_SPHERICAL_KERNEL_3_H_
#include <CGAL/Spherical_kernel_3.h>
#endif

namespace SBL
{

  namespace GT
  {
    //List of classes
    template <class Refs, class WeightedAlphaComplex3, 
	      class DelaunayTriangulation3> class T_Union_of_balls_3_meidal_axis_vertex;
    template <class Refs, class WeightedAlphaComplex3, 
	      class DelaunayTriangulation3> class T_Union_of_balls_3_meidal_axis_halfedge;
    template <class Refs, class WeightedAlphaComplex3, 
	      class DelaunayTriangulation3> class T_Union_of_balls_medial_axis_3_face;
    template <class WeightedAlphaComplex3, 
	      class DelaunayTriangulation3> class T_Union_of_balls_medial_axis_3_items;
    template <class WeightedAlphaComplex3, 
	      class NTBoundary,
	      class HalfedgeDSBase>       class T_Union_of_balls_medial_axis_3_data_structure;    
    

    /**
       \sbl_add_package_internal_class{Union_of_balls_medial_axis_3,
     
       \class T_Union_of_balls_medial_axis_3_vertex
     
       \brief Representation of a vertex in the half-edge data structure.

       \tparam Ref Internal class.

       \tparam WeightedAlphaComplex3 A Model of the 3D Weighted \f$\alpha\f$-complex of the CGAL Library.
       }
     
    */
    template<class Refs, class WeightedAlphaComplex3, class DelaunayTriangulation3>
    class T_Union_of_balls_medial_axis_3_vertex
      : public CGAL::HalfedgeDS_vertex_base<Refs>
    {
      
    public:

      typedef T_Union_of_balls_medial_axis_3_vertex
      <Refs, WeightedAlphaComplex3, DelaunayTriangulation3>                 Self;

      typedef CGAL::HalfedgeDS_vertex_base<Refs>                            Base;   

      typedef typename DelaunayTriangulation3::Geom_traits::Point_3         Point_3;

      typedef typename DelaunayTriangulation3::Geom_traits::Sphere_3        Sphere_3;

      //! \name Attributes
      //! @{

    private:

      bool                                           m_is_Voronoi_center;

      bool                                           m_is_singular;

      const WeightedAlphaComplex3*                   m_alpha_complex;

      const DelaunayTriangulation3*                  m_Delaunay;

      typename WeightedAlphaComplex3::Vertex_handle  m_v;

      typename DelaunayTriangulation3::Cell_handle   m_c;

      //! @}
      //! \name Constructors
      //! @{

    public:

      inline T_Union_of_balls_medial_axis_3_vertex(void);

      inline T_Union_of_balls_medial_axis_3_vertex(typename WeightedAlphaComplex3::Vertex_handle v,
						   bool is_singular,
						   const WeightedAlphaComplex3& alpha_complex);

      inline T_Union_of_balls_medial_axis_3_vertex(typename DelaunayTriangulation3::Cell_handle c,
						   const DelaunayTriangulation3& Delaunay);

      //! @}
      //! \name Queries
      //! @{

    public:

      inline bool is_assigned(void)const;

      inline bool is_Voronoi_center(void)const;
      
      inline bool is_singular(void)const;

      inline Sphere_3 get_maximal_sphere(void)const;

      //! @}

    };//end class T_Union_of_balls_medial_axis_3_vertex
    
    /**
       \sbl_add_package_internal_class{Union_of_balls_medial_axis_3,
     
       \class T_Union_of_balls_medial_axis_3_halfedge
     
       \brief Representation of a half-edge in the half-edge data structure.

       \tparam Ref Internal class.

       \tparam WeightedAlphaComplex3 A Model of the 3D Weighted \f$\alpha\f$-complex of the CGAL Library.
       }
     
    */
    template<class Refs, class WeightedAlphaComplex3, class DelaunayTriangulation3>
    class T_Union_of_balls_medial_axis_3_halfedge
      : public CGAL::HalfedgeDS_halfedge_base<Refs>
    {
      
    public:

      typedef T_Union_of_balls_medial_axis_3_halfedge
      <Refs, WeightedAlphaComplex3, DelaunayTriangulation3>                 Self;

      typedef CGAL::HalfedgeDS_halfedge_base<Refs>                          Base;

      //! \name Attributes
      //! @{

    private:

      bool  m_is_singular;

      //! @}
      //! \name Constructors
      //! @{

    public:

      inline T_Union_of_balls_medial_axis_3_halfedge(void);

      inline T_Union_of_balls_medial_axis_3_halfedge(bool is_singular);

      //! @}
      //! \name Queries
      //! @{

    public:
      
      inline bool is_alpha_complex_edge(void)const;
      
      inline bool is_crossing_edge(void)const;
      
      inline bool is_singular(void)const;

      //! @}

    };//end class T_Union_of_balls_medial_axis_3_halfedge

    /**
       \sbl_add_package_internal_class{Union_of_balls_medial_axis_3,
     
       \class T_Union_of_balls_medial_axis_3_face
     
       \brief Representation of a face in the half-edge data structure.

       \tparam Ref Internal class.

       \tparam WeightedAlphaComplex3 A Model of the 3D Weighted \f$\alpha\f$-complex of the CGAL Library.
       }
     
    */
    template<class Refs, class WeightedAlphaComplex3, class DelaunayTriangulation3>
    class T_Union_of_balls_medial_axis_3_face
      : public CGAL::HalfedgeDS_face_base<Refs>
    {
      
    public:

      //! \brief The class itself.
      typedef T_Union_of_balls_medial_axis_3_vertex
      <Refs, WeightedAlphaComplex3, DelaunayTriangulation3>                 Self;

      typedef CGAL::HalfedgeDS_face_base<Refs>                              Base;

      typedef typename Base::Vertex_handle                                  Vertex_handle;

      typedef typename std::vector<Vertex_handle>                           Vertices_container;

      typedef typename Vertices_container::const_iterator                   Vertices_iterator;

      //! \name Attributes
      //! @{

    private:

      typename WeightedAlphaComplex3::Facet m_facet;

      typename DelaunayTriangulation3::Edge m_edge;

      bool m_is_singular;

      bool m_is_full;

      std::vector<Vertex_handle>            m_vertices;

      //! @}
      //! \name Constructors
      //! @{

    public:

      inline T_Union_of_balls_medial_axis_3_face(void);

      inline T_Union_of_balls_medial_axis_3_face(const typename WeightedAlphaComplex3::Facet& facet);

      inline T_Union_of_balls_medial_axis_3_face(const typename DelaunayTriangulation3::Edge& edge);

      //! @}
      //! \name Modifiers
      //! @{

    public:

      inline const typename WeightedAlphaComplex3::Facet&
      get_alpha_complex_facet(void)const;
      
      inline void set_full_Voronoi_facet(void);
      
      inline void set_clipped_Voronoi_facet(void);

      inline void add_vertex(Vertex_handle v);

      //! @}
      //! \name Queries
      //! @{

    public:
      
      inline bool is_full_Voronoi_facet(void)const;
      
      inline bool is_clipped_Voronoi_facet(void)const;
      
      inline bool is_singular(void)const;

      inline Vertices_iterator vertices_begin(void)const;

      inline Vertices_iterator vertices_end(void)const;

      //! @}

    };//end class T_Union_of_balls_medial_axis_3_face

    /**
       \sbl_add_package_internal_class{Union_of_balls_medial_axis_3,
     
       \class T_Union_of_balls_medial_axis_3_items
     
       \brief Instantiation of face\, half-edge and vertex tpes of the half-edge data structure.

       \tparam WeightedAlphaComplex3 A Model of the 3D Weighted \f$\alpha\f$-complex of the CGAL Library.
       }
     
    */
    template<class WeightedAlphaComplex3, class DelaunayTriangulation3>
    class T_Union_of_balls_medial_axis_3_items
    {

      //! \name Public Types
      //! @{

    public:

      typedef T_Union_of_balls_medial_axis_3_items
      <WeightedAlphaComplex3, DelaunayTriangulation3>                            Self;

      template <class Refs, class Traits>
      class Vertex_wrapper
      {

      public:
	
	typedef T_Union_of_balls_medial_axis_3_vertex<Refs, WeightedAlphaComplex3,
						      DelaunayTriangulation3>    Vertex;
      };

      template <class Refs, class Traits>
      class Halfedge_wrapper
      {

      public:
	
	typedef T_Union_of_balls_medial_axis_3_halfedge<Refs, WeightedAlphaComplex3,
							DelaunayTriangulation3> Halfedge;
      };

      template <class Refs, class Traits>
      class Face_wrapper
      {

      public:

	typedef T_Union_of_balls_medial_axis_3_face<Refs, WeightedAlphaComplex3,
						    DelaunayTriangulation3>      Face;
      };
      
      //! @}

    };//end class T_Union_of_balls_medial_axis_3_items


    /**
       \sbl_add_package_main_class{Union_of_balls_medial_axis_3, T_Union_of_balls_medial_axis_3_data_structure,
       Representation of the medial-axis of the union of balls.,

       \details For the moment\, I just link the halfedges to the
       bounding vertices. In the future\, it may be important to set the
       bounding faces\, the next and prev of a halfedge\, etc...

       \tparam WeightedAlphaComplex3 A Model of the 3D Weighted \f$\alpha\f$-complex of the CGAL Library.


       \tparam HalfedgeDSBase Base data structure for the boundary of union of balls.
       }
     
    */
    template<class WeightedAlphaComplex3,
#ifndef NDEBUG
	     class NTBoundary = typename CGAL::Exact_predicates_exact_constructions_kernel_with_sqrt::FT,
#else
	     class NTBoundary = CGAL::Interval_nt<false>,
#endif
	     class HalfedgeDSBase = 
	     CGAL::HalfedgeDS_default<T_Delaunay_triangulation_spherical_traits_3
				      <NTBoundary, typename WeightedAlphaComplex3::Vertex_handle>,
				      T_Union_of_balls_medial_axis_3_items
				      <WeightedAlphaComplex3,
				       CGAL::Delaunay_triangulation_3
				       <T_Delaunay_triangulation_spherical_traits_3
					<NTBoundary, typename WeightedAlphaComplex3::Vertex_handle> 
					>
				       >
				      >
	     >
    class T_Union_of_balls_medial_axis_3_data_structure
      : public HalfedgeDSBase
    {

      //Public types

    public:

      typedef WeightedAlphaComplex3                                   Weighted_alpha_complex_3;

      typedef HalfedgeDSBase                                          Base;

      typedef T_Union_of_balls_medial_axis_3_data_structure
      <WeightedAlphaComplex3, NTBoundary, Base>                       Self;

      typedef T_Delaunay_triangulation_spherical_traits_3
      <NTBoundary, typename WeightedAlphaComplex3::Vertex_handle>     Delaunay_triangulation_spherical_traits_3;

      typedef CGAL::Delaunay_triangulation_3
      <Delaunay_triangulation_spherical_traits_3>                     Delaunay_triangulation_3;

      typedef typename Delaunay_triangulation_spherical_traits_3::
      Sphere_3                                                        Sphere_3;

    private:

      typedef CGAL::Exact_predicates_exact_constructions_kernel_with_sqrt Exact_kernel;

      typedef CGAL::Algebraic_kernel_for_spheres_2_3
      <typename Exact_kernel::FT>                                      Algebraic_kernel;

      typedef CGAL::Spherical_kernel_3
      <Exact_kernel, Algebraic_kernel>                                 Spherical_kernel;

      //Attributes

    private:

      const WeightedAlphaComplex3*   m_alpha_complex;

      Delaunay_triangulation_3       m_Delaunay;

      //Constructors

    public:

      template <class UnionOfBallsBoundary3>
      inline T_Union_of_balls_medial_axis_3_data_structure(UnionOfBallsBoundary3& boundary);

      //Accessors

    public:

      inline const WeightedAlphaComplex3& get_alpha_complex(void)const;

      inline const Delaunay_triangulation_3& get_Delaunay_triangulation(void)const;

      //Modifiers

    public:

      //add a vertex corresponding to an alpha-complex vertex
      inline typename Base::Vertex_handle vertices_push_back
      (typename WeightedAlphaComplex3::Vertex_handle v, bool is_singular);

      //add a vertex corresponding to a Voronoi center
      inline typename Base::Vertex_handle vertices_push_back
      (typename Delaunay_triangulation_3::Cell_handle c);
    
      //add half-edges in between u and v. If u and v are alpha-complex
      //vertices, is_singular determine if the corresponding edge is
      //singular or regular.
      inline typename Base::Halfedge_handle edges_push_back(bool is_singular);
    
      //add a singular alpha-complex face
      inline typename Base::Face_handle faces_push_back
      (const typename WeightedAlphaComplex3::Facet& facet);
    
      //add a full or clipped Voronoi face
      inline typename Base::Face_handle faces_push_back
      (const typename Delaunay_triangulation_3::Edge& edge);
    

    };//end class T_Union_of_balls_medial_axis_3_data_structure

    //Implementation

    template<class Refs, class WeightedAlphaComplex3, class DelaunayTriangulation3>
    T_Union_of_balls_medial_axis_3_vertex<Refs, WeightedAlphaComplex3, DelaunayTriangulation3>::
    T_Union_of_balls_medial_axis_3_vertex(void)
      : m_is_Voronoi_center(true),
	m_is_singular(true),
	m_alpha_complex(NULL),
	m_Delaunay(NULL),
	m_v(),
	m_c()
    {
    }

    template<class Refs, class WeightedAlphaComplex3, class DelaunayTriangulation3>
    T_Union_of_balls_medial_axis_3_vertex<Refs, WeightedAlphaComplex3, DelaunayTriangulation3>::
    T_Union_of_balls_medial_axis_3_vertex(typename WeightedAlphaComplex3::Vertex_handle v,
					  bool is_singular,
					  const WeightedAlphaComplex3& alpha_complex)
      : m_is_Voronoi_center(false),
	m_is_singular(is_singular),
	m_alpha_complex(&alpha_complex),
	m_Delaunay(NULL),
	m_v(v),
	m_c()
    {
    }

    template<class Refs, class WeightedAlphaComplex3, class DelaunayTriangulation3>
    T_Union_of_balls_medial_axis_3_vertex<Refs, WeightedAlphaComplex3, DelaunayTriangulation3>::
    T_Union_of_balls_medial_axis_3_vertex(typename DelaunayTriangulation3::Cell_handle c,
					  const DelaunayTriangulation3& Delaunay)
      : m_is_Voronoi_center(true),
	m_is_singular(false),
	m_alpha_complex(NULL),
	m_Delaunay(&Delaunay),
	m_v(),
	m_c(c)
    {
    }

    template<class Refs, class WeightedAlphaComplex3, class DelaunayTriangulation3>
    bool
    T_Union_of_balls_medial_axis_3_vertex<Refs, WeightedAlphaComplex3, DelaunayTriangulation3>::
    is_assigned(void)const
    {
      return !(this->m_is_Voronoi_center && this->m_is_singular);
    }

    template<class Refs, class WeightedAlphaComplex3, class DelaunayTriangulation3>
    bool
    T_Union_of_balls_medial_axis_3_vertex<Refs, WeightedAlphaComplex3, DelaunayTriangulation3>::
    is_Voronoi_center(void)const
    {
      return this->m_is_Voronoi_center;
    }

    template<class Refs, class WeightedAlphaComplex3, class DelaunayTriangulation3>
    bool
    T_Union_of_balls_medial_axis_3_vertex<Refs, WeightedAlphaComplex3, DelaunayTriangulation3>::
    is_singular(void)const
    {
      return this->m_is_singular;
    }

    template<class Refs, class WeightedAlphaComplex3, class DelaunayTriangulation3>
    typename
    T_Union_of_balls_medial_axis_3_vertex<Refs, WeightedAlphaComplex3, DelaunayTriangulation3>::Sphere_3
    T_Union_of_balls_medial_axis_3_vertex<Refs, WeightedAlphaComplex3, DelaunayTriangulation3>::
    get_maximal_sphere(void)const
    {
      assert(this->is_assigned());
      if(this->is_Voronoi_center())
	{
	  assert(this->m_Delaunay != NULL);
	  Point_3 p = this->m_Delaunay->dual(this->m_c);
	  Point_3 q = this->m_c->vertex(0)->point();
	  return Sphere_3(p, CGAL::squared_distance(p, q));
	}
      else
	{
	  assert(this->m_alpha_complex != NULL);
	  return Sphere_3(Point_3(this->m_v->point().point().x(),
				  this->m_v->point().point().y(),
				  this->m_v->point().point().z()),
			  this->m_v->point().weight() + this->m_alpha_complex->get_alpha());
	}
    }


    template<class Refs, class WeightedAlphaComplex3, class DelaunayTriangulation3>
    T_Union_of_balls_medial_axis_3_halfedge<Refs, WeightedAlphaComplex3, DelaunayTriangulation3>::
    T_Union_of_balls_medial_axis_3_halfedge(void)
      : m_is_singular(false)
    {
    }

    template<class Refs, class WeightedAlphaComplex3, class DelaunayTriangulation3>
    T_Union_of_balls_medial_axis_3_halfedge<Refs, WeightedAlphaComplex3, DelaunayTriangulation3>::
    T_Union_of_balls_medial_axis_3_halfedge(bool is_singular)
      : m_is_singular(is_singular)
    {
    }

    template<class Refs, class WeightedAlphaComplex3, class DelaunayTriangulation3>
    bool
    T_Union_of_balls_medial_axis_3_halfedge<Refs, WeightedAlphaComplex3, DelaunayTriangulation3>::
    is_alpha_complex_edge(void)const
    {
      return
	!this->vertex()->is_Voronoi_center() && 
	!this->opposite()->vertex()->is_Voronoi_center();
    }

    template<class Refs, class WeightedAlphaComplex3, class DelaunayTriangulation3>
    bool
    T_Union_of_balls_medial_axis_3_halfedge<Refs, WeightedAlphaComplex3, DelaunayTriangulation3>::
    is_crossing_edge(void)const
    {
      return
	(this->vertex()->is_Voronoi_center() && 
	 !this->opposite()->vertex()->is_Voronoi_center()) ||
	(this->opposite()->vertex()->is_Voronoi_center() && 
	 !this->vertex()->is_Voronoi_center());
    }

    template<class Refs, class WeightedAlphaComplex3, class DelaunayTriangulation3>
    bool
    T_Union_of_balls_medial_axis_3_halfedge<Refs, WeightedAlphaComplex3, DelaunayTriangulation3>::
    is_singular(void)const
    {
      return this->m_is_singular;
    }

    template<class Refs, class WeightedAlphaComplex3, class DelaunayTriangulation3>
    T_Union_of_balls_medial_axis_3_face<Refs, WeightedAlphaComplex3, DelaunayTriangulation3>::
    T_Union_of_balls_medial_axis_3_face(void)
      : m_facet(),
	m_edge(),
	m_is_singular(false),
	m_is_full(true)
    {
    }

    template<class Refs, class WeightedAlphaComplex3, class DelaunayTriangulation3>
    T_Union_of_balls_medial_axis_3_face<Refs, WeightedAlphaComplex3, DelaunayTriangulation3>::
    T_Union_of_balls_medial_axis_3_face(const typename WeightedAlphaComplex3::Facet& facet)
      : m_facet(facet),
	m_edge(),
	m_is_singular(true),
	m_is_full(true)
    {
    }

    template<class Refs, class WeightedAlphaComplex3, class DelaunayTriangulation3>
    T_Union_of_balls_medial_axis_3_face<Refs, WeightedAlphaComplex3, DelaunayTriangulation3>::
    T_Union_of_balls_medial_axis_3_face(const typename DelaunayTriangulation3::Edge& edge)
      : m_facet(),
	m_edge(edge),
	m_is_singular(false),
	m_is_full(true)
    {
    }

    template<class Refs, class WeightedAlphaComplex3, class DelaunayTriangulation3>
    const typename WeightedAlphaComplex3::Facet&
    T_Union_of_balls_medial_axis_3_face<Refs, WeightedAlphaComplex3, DelaunayTriangulation3>::
    get_alpha_complex_facet(void)const
    {
      assert(this->is_singular());
      return this->m_facet;
    }

    template<class Refs, class WeightedAlphaComplex3, class DelaunayTriangulation3>
    void
    T_Union_of_balls_medial_axis_3_face<Refs, WeightedAlphaComplex3, DelaunayTriangulation3>::
    set_full_Voronoi_facet(void)
    {
      this->m_is_full = true;
    }

    template<class Refs, class WeightedAlphaComplex3, class DelaunayTriangulation3>
    void
    T_Union_of_balls_medial_axis_3_face<Refs, WeightedAlphaComplex3, DelaunayTriangulation3>::
    set_clipped_Voronoi_facet(void)
    {
      this->m_is_full = false;
    }

    template<class Refs, class WeightedAlphaComplex3, class DelaunayTriangulation3>
    void
    T_Union_of_balls_medial_axis_3_face<Refs, WeightedAlphaComplex3, DelaunayTriangulation3>::
    add_vertex(Vertex_handle v)
    {
      this->m_vertices.push_back(v);
    }

    template<class Refs, class WeightedAlphaComplex3, class DelaunayTriangulation3>
    bool
    T_Union_of_balls_medial_axis_3_face<Refs, WeightedAlphaComplex3, DelaunayTriangulation3>::
    is_clipped_Voronoi_facet(void)const
    {
      return !this->m_is_full;
    }

    template<class Refs, class WeightedAlphaComplex3, class DelaunayTriangulation3>
    bool
    T_Union_of_balls_medial_axis_3_face<Refs, WeightedAlphaComplex3, DelaunayTriangulation3>::
    is_full_Voronoi_facet(void)const
    {
      return this->m_is_full;
    }

    template<class Refs, class WeightedAlphaComplex3, class DelaunayTriangulation3>
    bool
    T_Union_of_balls_medial_axis_3_face<Refs, WeightedAlphaComplex3, DelaunayTriangulation3>::
    is_singular(void)const
    {
      return this->m_is_singular;
    }

    template<class Refs, class WeightedAlphaComplex3, class DelaunayTriangulation3>
    typename T_Union_of_balls_medial_axis_3_face<Refs, WeightedAlphaComplex3, DelaunayTriangulation3>::Vertices_iterator
    T_Union_of_balls_medial_axis_3_face<Refs, WeightedAlphaComplex3, DelaunayTriangulation3>::
    vertices_begin(void)const
    {
      return this->m_vertices.begin();
    }

    template<class Refs, class WeightedAlphaComplex3, class DelaunayTriangulation3>
    typename T_Union_of_balls_medial_axis_3_face<Refs, WeightedAlphaComplex3, DelaunayTriangulation3>::Vertices_iterator
    T_Union_of_balls_medial_axis_3_face<Refs, WeightedAlphaComplex3, DelaunayTriangulation3>::
    vertices_end(void)const
    {
      return this->m_vertices.end();
    }

    template<class WeightedAlphaComplex3, class NTBoundary, class HalfedgeDSBase>
    template <class UnionOfBallsBoundary3>
    T_Union_of_balls_medial_axis_3_data_structure<WeightedAlphaComplex3, NTBoundary, HalfedgeDSBase>::
    T_Union_of_balls_medial_axis_3_data_structure(UnionOfBallsBoundary3& boundary)
      : Base(),
	m_alpha_complex(&boundary.get_alpha_complex())
    {
      CGAL::Protect_FPU_rounding<true> protector(CGAL_FE_TONEAREST);
      for(typename UnionOfBallsBoundary3::Vertex_iterator
	    it = boundary.vertices_begin(); it != boundary.vertices_end(); it++)
	{
	  try
	    {
	      //There are two possibilities: regular or singular. But
	      //singular faces contribute only to singular faces of
	      //the medial-axis, and does not change the combinatorial
	      //aspect of the Delaunay whose dual is a part of the
	      //medial-axis: we skip them.
	      if(this->m_alpha_complex->classify(it->get_dual_simplex()) != WeightedAlphaComplex3::REGULAR)
		continue;
	      typename Delaunay_triangulation_spherical_traits_3::Point_3
		p(boundary.template get_point<Spherical_kernel>(it));
	      p.add_sphere(it->get_dual_simplex().first->
			   vertex((it->get_dual_simplex().second + 1) % 4));
	      p.add_sphere(it->get_dual_simplex().first->
			   vertex((it->get_dual_simplex().second + 2) % 4));
	      p.add_sphere(it->get_dual_simplex().first->
			   vertex((it->get_dual_simplex().second + 3) % 4));
	      unsigned n = this->m_Delaunay.number_of_vertices();
	      typename Delaunay_triangulation_3::Vertex_handle v;
	      try
		{
		  v = this->m_Delaunay.insert(p);
		}
	      catch(CGAL::Uncertain_conversion_exception e)
		{
		  //if the point already exists in the Delaunay and cannot be inserted, find the vertex
		  v = this->m_Delaunay.nearest_vertex(p);
		}

	      //if the point already exists in the Delaunay, add the spheres to the existing vertex.
	      if(n == this->m_Delaunay.number_of_vertices())
		{
		  v->point().add_sphere(it->get_dual_simplex().first->vertex((it->get_dual_simplex().second + 1) % 4));
		  v->point().add_sphere(it->get_dual_simplex().first->vertex((it->get_dual_simplex().second + 2) % 4));
		  v->point().add_sphere(it->get_dual_simplex().first->vertex((it->get_dual_simplex().second + 3) % 4));
		}
	    }
	  catch(CGAL::Uncertain_conversion_exception e)
	    {
	      assert(false);
	    }
	}
    }

    template<class WeightedAlphaComplex3, class NTBoundary, class HalfedgeDSBase>
    const WeightedAlphaComplex3&
    T_Union_of_balls_medial_axis_3_data_structure<WeightedAlphaComplex3, NTBoundary, HalfedgeDSBase>::
    get_alpha_complex(void)const
    {
      assert(this->m_alpha_complex != NULL);
      return *this->m_alpha_complex;
    }

    template<class WeightedAlphaComplex3, class NTBoundary, class HalfedgeDSBase>
    const typename
    T_Union_of_balls_medial_axis_3_data_structure<WeightedAlphaComplex3, NTBoundary, HalfedgeDSBase>::
    Delaunay_triangulation_3&
    T_Union_of_balls_medial_axis_3_data_structure<WeightedAlphaComplex3, NTBoundary, HalfedgeDSBase>::
    get_Delaunay_triangulation(void)const
    {
      return this->m_Delaunay;
    }
  
    template<class WeightedAlphaComplex3, class NTBoundary, class HalfedgeDSBase>
    typename 
    T_Union_of_balls_medial_axis_3_data_structure<WeightedAlphaComplex3, NTBoundary, HalfedgeDSBase>::
    Base::Vertex_handle
    T_Union_of_balls_medial_axis_3_data_structure<WeightedAlphaComplex3, NTBoundary, HalfedgeDSBase>::
    vertices_push_back(typename WeightedAlphaComplex3::Vertex_handle v, bool is_singular)
    {
      return Base::vertices_push_back(typename Base::Vertex_base(v, is_singular, 
								 this->get_alpha_complex()));
    }
  
    template<class WeightedAlphaComplex3, class NTBoundary, class HalfedgeDSBase>
    typename
    T_Union_of_balls_medial_axis_3_data_structure<WeightedAlphaComplex3, NTBoundary, HalfedgeDSBase>::
    Base::Vertex_handle
    T_Union_of_balls_medial_axis_3_data_structure<WeightedAlphaComplex3, NTBoundary, HalfedgeDSBase>::
    vertices_push_back(typename Delaunay_triangulation_3::Cell_handle c)
    {
      return Base::vertices_push_back(typename Base::Vertex_base(c, this->m_Delaunay));
    }

    template<class WeightedAlphaComplex3, class NTBoundary, class HalfedgeDSBase>
    typename 
    T_Union_of_balls_medial_axis_3_data_structure<WeightedAlphaComplex3, NTBoundary, HalfedgeDSBase>::
    Base::Halfedge_handle
    T_Union_of_balls_medial_axis_3_data_structure<WeightedAlphaComplex3, NTBoundary, HalfedgeDSBase>::
    edges_push_back(bool is_singular)
    {
      return Base::edges_push_back(typename Base::Halfedge_base(is_singular),
				   typename Base::Halfedge_base(is_singular));
    }

    template<class WeightedAlphaComplex3, class NTBoundary, class HalfedgeDSBase>
    typename 
    T_Union_of_balls_medial_axis_3_data_structure<WeightedAlphaComplex3, NTBoundary, HalfedgeDSBase>::
    Base::Face_handle
    T_Union_of_balls_medial_axis_3_data_structure<WeightedAlphaComplex3, NTBoundary, HalfedgeDSBase>::
    faces_push_back(const typename WeightedAlphaComplex3::Facet& face)
    {
      return Base::faces_push_back(typename Base::Face_base(face));
    }

    template<class WeightedAlphaComplex3, class NTBoundary, 
	     class HalfedgeDSBase>
    typename
    T_Union_of_balls_medial_axis_3_data_structure<WeightedAlphaComplex3, NTBoundary, HalfedgeDSBase>::
    Base::Face_handle
    T_Union_of_balls_medial_axis_3_data_structure<WeightedAlphaComplex3, NTBoundary, HalfedgeDSBase>::
    faces_push_back(const typename Delaunay_triangulation_3::Edge& edge)
    {
      return Base::faces_push_back(typename Base::Face_base(edge));
    }

  }//end namespace GT

}//end namespace SBL

#endif
