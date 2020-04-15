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
//                 Sébastien Loriot
// Contact       : sbl-contact@inria.fr
//                
//                
#ifndef _SBL_GT_ALPHA_COMPLEX_3_EDGE_DUAL_RESTRICTION_HPP_
#define _SBL_GT_ALPHA_COMPLEX_3_EDGE_DUAL_RESTRICTION_HPP_

/** \file Alpha_complex_3_edge_dual_restriction.hpp
    \brief Pyramid base area for computation of the volume of the boundary of the union of 3D balls with a half-edge data structure for CGAL.
    \author Tom Dreyfus
    \details 
    <b>Namespace</b>: GT\n

    <b>Dependency level</b>: 1\n
 
    <b>Dependency list</b> :
 
    <b>External Dependency list</b> : None\n
*/

//todo : rename to Union_of_balls_3_Voronoi_restriction_face_area
//todo : merge into volume computation component

#ifndef _STL_ASSERT_H_
#define _STL_ASSERT_H_
#include <assert.h>
#endif

#ifndef _CGAL_EXACT_SPHERICAL_KERNEL_3_H_
#include <CGAL/Exact_spherical_kernel_3.h>
#endif

#ifndef _CGAL_SIMPLE_CARTESIAN_H_
#include <CGAL/Simple_cartesian.h>
#endif

#ifndef _SBL_GT_TRIGONOMETRIC_INTERVAL_KERNEL_HPP_
#include <SBL/GT/Trigonometric_interval_kernel.hpp>
#endif

#ifndef _SBL_GT_CONVERTER_GEOMETRIC_OBJECTS_3_TO_INTERVAL_HPP_
#include <SBL/GT/Converter_geometric_objects_3_to_interval.hpp>
#endif

#ifndef _SBL_GT_SPHERICAL_KERNEL_EXTENSION_3_HPP_
#include <SBL/GT/Spherical_kernel_extension_3.hpp>
#endif

#ifndef CGAL_VERSION_GEQ_4_10
#ifndef _CGAL_REGULAR_TRIANGULATION_EUCLIDEAN_TRAITS_3_H_
#define _CGAL_REGULAR_TRIANGULATION_EUCLIDEAN_TRAITS_3_H_
#include <CGAL/Regular_triangulation_euclidean_traits_3.h>
#endif
#endif

namespace SBL
{

  namespace GT
  {
    
    //List of classes
    template <class AlphaComplex3, class SphericalKernel3, class LinearIntervalKernel3> 
    class T_Alpha_complex_3_edge_dual_restriction;


    template <class AlphaComplex3, class SphericalKernel3, class LinearIntervalKernel3>
    class T_Alpha_complex_3_edge_dual_restriction
    {

      //Public Types

    public:

      typedef T_Alpha_complex_3_edge_dual_restriction
      <AlphaComplex3, SphericalKernel3, LinearIntervalKernel3> Self;

      typedef SBL::GT::T_Spherical_kernel_extension_3
      <SphericalKernel3>                                       Extension;

      typedef typename Extension::Orientation_with_roots_3     Orientation_with_roots_3;

      typedef typename SphericalKernel3::Circular_arc_point_3  Circular_arc_point_3; 

      typedef typename AlphaComplex3::Geom_traits              Geom_traits; 

      typedef typename Geom_traits::Kernel                     Input_kernel; 


      typedef typename CGAL::Simple_cartesian<CGAL::Gmpq>      Exact_input_kernel;

#ifdef CGAL_VERSION_GEQ_4_10
      typedef Exact_input_kernel Exact_geom_traits;
#else
      typedef typename 
      CGAL::Regular_triangulation_euclidean_traits_3
      <Exact_input_kernel>                                     Exact_geom_traits;
#endif
      
      typedef typename CGAL::Exact_spherical_kernel_3          Exact_spherical_kernel;

      typedef typename LinearIntervalKernel3::Point_3          Point_3_output; 

      typedef typename LinearIntervalKernel3::Vector_3         Vector_3_output; 

      typedef typename LinearIntervalKernel3::FT               FT_output; 

      typedef T_Converter_geometric_objects_3_to_interval
      <LinearIntervalKernel3>                                  Converter_traits;

      typedef typename Converter_traits::Point_3_converter     Point_converter;

      typedef typename AlphaComplex3::Edge                     Edge;

      typedef typename AlphaComplex3::Facet                    Facet;

      typedef typename AlphaComplex3::Cell_handle              Cell_handle;

      typedef typename AlphaComplex3::Facet_circulator         Facet_circulator;

      typedef typename AlphaComplex3::Triangulation::Geom_traits::
      Construct_weighted_circumcenter_3                        Construct_weighted_circumcenter_3;

      typedef Trigonometric_interval_kernel::Multiply_by_pi    Multiply_by_pi;

      typedef Trigonometric_interval_kernel::Get_arc_cosinus   Get_arc_cosinus;

      template <class TempInputKernel, class TempSphericalKernel>
      class Point_builder
      {
	
      public:

	inline typename TempInputKernel::Point_3 operator()(Cell_handle c)const
	{
#ifdef CGAL_VERSION_GEQ_4_10
	  typename TempInputKernel::Weighted_point_3 p_1
	    (CGAL::Cartesian_converter<Geom_traits, TempInputKernel>()(c->vertex(0)->point()));
	  typename TempInputKernel::Weighted_point_3 p_2
	    (CGAL::Cartesian_converter<Geom_traits, TempInputKernel>()(c->vertex(1)->point()));
	  typename TempInputKernel::Weighted_point_3 p_3
	    (CGAL::Cartesian_converter<Geom_traits, TempInputKernel>()(c->vertex(2)->point()));
	  typename TempInputKernel::Weighted_point_3 p_4
	    (CGAL::Cartesian_converter<Geom_traits, TempInputKernel>()(c->vertex(3)->point()));
#else
	  typename TempInputKernel::Point_3 p_1
	    (CGAL::Cartesian_converter<Geom_traits, TempInputKernel>()(c->vertex(0)->point()));
	  typename TempInputKernel::Point_3 p_2
	    (CGAL::Cartesian_converter<Geom_traits, TempInputKernel>()(c->vertex(1)->point()));
	  typename TempInputKernel::Point_3 p_3
	    (CGAL::Cartesian_converter<Geom_traits, TempInputKernel>()(c->vertex(2)->point()));
	  typename TempInputKernel::Point_3 p_4
	    (CGAL::Cartesian_converter<Geom_traits, TempInputKernel>()(c->vertex(3)->point()));
#endif
	
	  return typename TempInputKernel::Construct_weighted_circumcenter_3()(p_1, p_2, p_3, p_4);
	}

	inline typename TempSphericalKernel::Circular_arc_point_3
	operator()(const Facet& f, const AlphaComplex3& A)const
	{
	  assert(A.classify(f.first) == AlphaComplex3::EXTERIOR);

	  typename TempSphericalKernel::Sphere_3 S_1
	    (CGAL::Cartesian_converter<Input_kernel, TempSphericalKernel>()
	     (f.first->vertex((f.second + 1) % 4)->point().point()),
	     CGAL::NT_converter<typename Input_kernel::FT, typename TempSphericalKernel::FT>()
	     (f.first->vertex((f.second + 1) % 4)->point().weight() + A.get_alpha()));
	  typename TempSphericalKernel::Sphere_3 S_2
	    (CGAL::Cartesian_converter<Input_kernel, TempSphericalKernel>()
	     (f.first->vertex((f.second + 2) % 4)->point().point()),
	     CGAL::NT_converter<typename Input_kernel::FT, typename TempSphericalKernel::FT>()
	     (f.first->vertex((f.second + 2) % 4)->point().weight() + A.get_alpha()));
	  typename TempSphericalKernel::Sphere_3 S_3
	    (CGAL::Cartesian_converter<Input_kernel, TempSphericalKernel>()
	     (f.first->vertex((f.second + 3) % 4)->point().point()),
	     CGAL::NT_converter<typename Input_kernel::FT, typename TempSphericalKernel::FT>()
	     (f.first->vertex((f.second + 3) % 4)->point().weight() + A.get_alpha()));

	  assert(typename TempSphericalKernel::Do_intersect_3()(S_1, S_2, S_3));
	  typename TempSphericalKernel::Intersect_3 intersection;
	  std::vector<CGAL::Object> intersections;
	  intersection(S_1, S_2, S_3, std::back_inserter(intersections));
	  assert(intersections.size() > 0);

	  typename TempSphericalKernel::Circular_arc_point_3 q = CGAL::object_cast
	    <std::pair<typename TempSphericalKernel::Circular_arc_point_3, unsigned> >
	    (intersections[0]).first;

	  if(intersections.size() < 2)
	    return q;

	  bool on_same_side;
	  typename TempSphericalKernel::Plane_3 P(S_1.center(), S_2.center(), S_3.center());
	  typename TempSphericalKernel::Root_of_2 
	    side_q = q.x()*P.a() + q.y()*P.b() + q.z()*P.c() + P.d();

	  if(!A.is_infinite(f.first))
	    {
	      typename TempSphericalKernel::Point_3 p_ref
		(CGAL::Cartesian_converter<Input_kernel, TempSphericalKernel>()
		 (f.first->vertex(f.second)->point()));
	      typename TempSphericalKernel::FT
		side_p_ref = p_ref.x()*P.a() + p_ref.y()*P.b() + p_ref.z()*P.c() + P.d();
	      on_same_side = (CGAL::sign(side_p_ref*side_q) == CGAL::POSITIVE);
	    }
	  else
	    {
	      assert(!A.is_infinite(A.mirror_facet(f).first));
	      typename TempSphericalKernel::Point_3 p_ref
		(CGAL::Cartesian_converter<Input_kernel, TempSphericalKernel>()
		 (A.mirror_facet(f).first->vertex(A.mirror_facet(f).second)->point()));
	      typename TempSphericalKernel::FT
		side_p_ref = p_ref.x()*P.a() + p_ref.y()*P.b() + p_ref.z()*P.c() + P.d();
	      on_same_side = (CGAL::sign(side_p_ref*side_q) == CGAL::NEGATIVE);
	    }

	  if(on_same_side)
	    return q;
	  else
	    return CGAL::object_cast
	      <std::pair<typename TempSphericalKernel::Circular_arc_point_3, unsigned> >
	      (intersections[1]).first;
	}

	inline bool is_degenerated(const Facet& f, const AlphaComplex3& A)const
	{

	  typename TempSphericalKernel::Sphere_3 S_1
	    (CGAL::Cartesian_converter<Input_kernel, TempSphericalKernel>()
	     (f.first->vertex((f.second + 1) % 4)->point().point()),
	     CGAL::NT_converter<typename Input_kernel::FT, typename TempSphericalKernel::FT>()
	     (f.first->vertex((f.second + 1) % 4)->point().weight() + A.get_alpha()));
	  typename TempSphericalKernel::Sphere_3 S_2
	    (CGAL::Cartesian_converter<Input_kernel, TempSphericalKernel>()
	     (f.first->vertex((f.second + 2) % 4)->point().point()),
	     CGAL::NT_converter<typename Input_kernel::FT, typename TempSphericalKernel::FT>()
	     (f.first->vertex((f.second + 2) % 4)->point().weight() + A.get_alpha()));
	  typename TempSphericalKernel::Sphere_3 S_3
	    (CGAL::Cartesian_converter<Input_kernel, TempSphericalKernel>()
	     (f.first->vertex((f.second + 3) % 4)->point().point()),
	     CGAL::NT_converter<typename Input_kernel::FT, typename TempSphericalKernel::FT>()
	     (f.first->vertex((f.second + 3) % 4)->point().weight() + A.get_alpha()));

	  assert(typename TempSphericalKernel::Do_intersect_3()(S_1, S_2, S_3));
	  typename TempSphericalKernel::Intersect_3 intersection;
	  std::vector<CGAL::Object> intersections;
	  intersection(S_1, S_2, S_3, std::back_inserter(intersections));
	  return intersections.size() < 2;
	}

      };

      class Point_3_input
      {

	//Attributes

      private:
                       
	Facet           m_circular_arc_point;

	Cell_handle     m_circumcenter_point;

	bool            m_is_assigned;

	bool            m_is_circumcenter;

	Point_converter m_point_converter;

	Point_3_output* m_output_point;

	//Attributes

      public:

	inline Point_3_input(Cell_handle c)
	  : m_is_assigned(true),
	    m_is_circumcenter(true),
	    m_output_point(NULL)
	{
	  this->m_circumcenter_point = c;
	}

	inline Point_3_input(const Facet& f)
	  : m_is_assigned(true),
	    m_is_circumcenter(false),
	    m_output_point(NULL)
	{
	  this->m_circular_arc_point = f;
	}

	inline ~Point_3_input(void)
	{
	  if(this->m_output_point != NULL)
	    delete this->m_output_point;
	}

      public:

	inline bool is_circumcenter_point(void)const
	{
	  return this->m_is_assigned && this->m_is_circumcenter;
	}

	inline bool is_circular_arc_point(void)const
	{
	  return this->m_is_assigned && !this->m_is_circumcenter;
	}

	template <class TempInputKernel, class TempSphericalKernel>
	inline typename TempInputKernel::Point_3 
	get_circumcenter_point(void)const
	{
	  assert(this->is_circumcenter_point());
	  return Point_builder<TempInputKernel, TempSphericalKernel>()(this->m_circumcenter_point);
	}

	template <class TempInputKernel, class TempSphericalKernel>
	inline typename TempSphericalKernel::Circular_arc_point_3
	get_circular_arc_point(const AlphaComplex3& A)const
	{
	  assert(this->is_circular_arc_point());
	
	  try
	    {
	      return Point_builder<TempInputKernel, TempSphericalKernel>()
		(this->m_circular_arc_point, A);
	    }
	  catch(CGAL::Uncertain_conversion_exception e)
	    {
	      typename CGAL::Exact_spherical_kernel_3::Circular_arc_point_3 
		p = Point_builder<TempInputKernel, CGAL::Exact_spherical_kernel_3>()
		(this->m_circular_arc_point, A);
	      return typename TempSphericalKernel::Circular_arc_point_3
		(CGAL::NT_converter<typename CGAL::Exact_spherical_kernel_3::Root_of_2,
		 typename TempSphericalKernel::Root_of_2>()(p.x()),
		 CGAL::NT_converter<typename CGAL::Exact_spherical_kernel_3::Root_of_2,
		 typename TempSphericalKernel::Root_of_2>()(p.y()),
		 CGAL::NT_converter<typename CGAL::Exact_spherical_kernel_3::Root_of_2,
		 typename TempSphericalKernel::Root_of_2>()(p.z()));
	    }
	}

	inline const Point_3_output& get_output_point(const AlphaComplex3& A)
	{
	  if(this->m_output_point == NULL)
	    {
	      if(this->is_circumcenter_point())
		this->m_output_point = new Point_3_output
		  (CGAL::Cartesian_converter<Geom_traits, LinearIntervalKernel3>()
		   (this->template get_circumcenter_point<Geom_traits, SphericalKernel3>()));
	      else if(this->is_circular_arc_point())
		this->m_output_point = new Point_3_output
		  (this->m_point_converter
		   (this->template get_circular_arc_point<Geom_traits, SphericalKernel3>(A)));
	      else
		assert(false);
	    }

	  return *this->m_output_point;
	}

      };//end class Point_3_input

      //<source of the edge, index of the target, is Voronoi segment, is positively oriented>
      typedef boost::tuple<Point_3_input, unsigned, bool, bool>Boundary_edge;

      typedef std::vector<Boundary_edge>                       Boundary_edge_vector;

      typedef typename Boundary_edge_vector::const_iterator    Boundary_edges_iterator;

      // Attributes

    private:

      const AlphaComplex3* m_alpha_complex;

      Edge                 m_edge;

      Boundary_edge_vector m_boundary_edges;

      Point_3_output       m_Voronoi_facet_center;

      bool                 m_is_center_positively_oriented;

      Point_builder<Geom_traits, SphericalKernel3> m_point_builder;

      Point_builder<Exact_geom_traits, Exact_spherical_kernel> m_point_builder_exact;

      Get_arc_cosinus      m_get_arc_cosinus;

      Multiply_by_pi       m_multiply_by_pi;
      
      // Constructor

    public:

      inline T_Alpha_complex_3_edge_dual_restriction(const AlphaComplex3& alpha_complex,
						     const Edge& edge);
    
      // Accessors

    private:

      inline Point_3_input& get_source(Boundary_edge& edge);

      inline Point_3_input& get_target(Boundary_edge& edge);

    public:

      inline Point_3_output get_Voronoi_facet_center(void)const;

      inline unsigned get_number_of_boundary_edges(void)const;

      inline bool is_full_circle(void)const;

      inline bool is_degenerated_full_circle(void)const;

      inline bool is_center_positively_oriented(void)const;

      inline const Point_3_input& get_source(const Boundary_edge& edge)const;

      inline const Point_3_input& get_target(const Boundary_edge& edge)const;

      inline bool is_boundary_Voronoi_segment(const Boundary_edge& edge)const;

      inline bool is_boundary_circular_arc(const Boundary_edge& edge)const;

      inline bool is_positively_oriented(const Boundary_edge& edge)const;

      // Traversals

    public:

      inline Boundary_edges_iterator boundary_edges_begin(void)const;

      inline Boundary_edges_iterator boundary_edges_end(void)const;
    
      // Access to the area of the restriction

    private:
 
      template <class NT>
      inline FT_output multiply_by_pi(const NT& value)const;

      inline typename SphericalKernel3::FT get_circle_squared_radius(void)const;

      inline FT_output get_area_from_Voronoi_segment(Boundary_edge& edge);

      inline FT_output get_area_from_circular_arc(Boundary_edge& edge, 
						  const typename SphericalKernel3::FT& squared_radius);

      inline FT_output get_area_from_boundary_edge(Boundary_edge& edge, 
						   const typename SphericalKernel3::FT& squared_radius);

    public:

      inline FT_output area(void);

      // Building restriction

    private:

      inline CGAL::Sign is_last_edge_positively_oriented_filtered
      (const Point_3_input& source, const Point_3_input& target)const;

      template <class TempInputKernel, class TempSphericalKernel>
      inline CGAL::Uncertain<CGAL::Sign> is_last_edge_positively_oriented
      (const Point_3_input& source, const Point_3_input& target)const;

      //test whether a circular arc whose dual endpoints are start and end is degenerated
      inline bool is_degenerated(const Facet& start, const Facet& end)const;

      inline Facet get_first_cw_facet(const Facet& facet)const;

      inline Facet_circulator get_next_facet(Facet_circulator facet)const;

      inline void add_boundary_circular_arc_source(const Point_3_input& point);

      inline void add_boundary_Voronoi_segment_source(const Point_3_input& point);

      inline void build_from_interior_facet(const Facet& facet, bool is_open_arc);

      inline void build_from_regular_facet(const Facet& facet, Facet& facet_starting_arc, 
					   Facet& facet_ending_arc, bool& is_open_arc);

      inline void build_from_singular_facet(const Facet& facet, Facet& facet_starting_arc, 
					    Facet& facet_ending_arc, bool& is_open_arc);

      //If is_open_arc fstart must be singular or fstart must be
      //regular with interior coface(tetrahedron) to the side in the
      //direction of iteration over facets handle the arc
      inline void close_boundary(const Facet& facet, Facet& facet_starting_arc, 
				 Facet& facet_ending_arc, bool is_open_arc);

      //we turn cw (--) around edge oriented from vertex pointed by
      //e.second to vertex pointed by e.third (i.e. ccw seen from
      //e.second) and the facet is oriented : we describe face on sphere
      //associated to vertex pointed by e.second a regular edge contains
      //at least one circular arc on the boundary of it dual facet
      //arc_open is used to indicate that one arc from previous (regular
      //or singular) facet needs to be handled.
      inline void build(void);

    };//end class T_Alpha_complex_3_edge_dual_restriction

    template <class AlphaComplex3, class SphericalKernel3, class LinearIntervalKernel3>
    T_Alpha_complex_3_edge_dual_restriction< AlphaComplex3, SphericalKernel3, LinearIntervalKernel3>::
    T_Alpha_complex_3_edge_dual_restriction(const AlphaComplex3& alpha_complex,
					    const Edge& edge)
      : m_alpha_complex(&alpha_complex),
	m_edge(edge),
	m_Voronoi_facet_center(CGAL::Cartesian_converter<Input_kernel, LinearIntervalKernel3>()
			       (Construct_weighted_circumcenter_3()
				(edge.first->vertex(edge.second)->point(),
				 edge.first->vertex(edge.third)->point()))),
	m_is_center_positively_oriented(true)
    {
      this->build();
    }

    template <class AlphaComplex3, class SphericalKernel3, class LinearIntervalKernel3>
    typename 
    T_Alpha_complex_3_edge_dual_restriction< AlphaComplex3, SphericalKernel3, LinearIntervalKernel3>::
    Point_3_output 
    T_Alpha_complex_3_edge_dual_restriction< AlphaComplex3, SphericalKernel3, LinearIntervalKernel3>::
    get_Voronoi_facet_center(void)const
    {
      return this->m_Voronoi_facet_center;
    }

    template <class AlphaComplex3, class SphericalKernel3, class LinearIntervalKernel3>
    unsigned
    T_Alpha_complex_3_edge_dual_restriction< AlphaComplex3, SphericalKernel3, LinearIntervalKernel3>::
    get_number_of_boundary_edges(void)const
    {
      return this->m_boundary_edges.size();
    }

    template <class AlphaComplex3, class SphericalKernel3, class LinearIntervalKernel3>
    bool
    T_Alpha_complex_3_edge_dual_restriction< AlphaComplex3, SphericalKernel3, LinearIntervalKernel3>::
    is_full_circle(void)const
    {
      return (*this->m_alpha_complex).classify(this->m_edge) == AlphaComplex3::SINGULAR;
    }

    template <class AlphaComplex3, class SphericalKernel3, class LinearIntervalKernel3>
    bool
    T_Alpha_complex_3_edge_dual_restriction< AlphaComplex3, SphericalKernel3, LinearIntervalKernel3>::
    is_degenerated_full_circle(void)const
    {
      //Catch cases where it is not considered a full circle but it
      //has only one boundary edge, that is necessarily the full
      //intersection circle between the two spheres of the alpha-edge.
      return (this->m_boundary_edges.size() == 1);
    }

    template <class AlphaComplex3, class SphericalKernel3, class LinearIntervalKernel3>
    bool
    T_Alpha_complex_3_edge_dual_restriction< AlphaComplex3, SphericalKernel3, LinearIntervalKernel3>::
    is_center_positively_oriented(void)const
    {
      return this->m_is_center_positively_oriented;
    }

    template <class AlphaComplex3, class SphericalKernel3, class LinearIntervalKernel3>
    typename T_Alpha_complex_3_edge_dual_restriction< AlphaComplex3, SphericalKernel3, LinearIntervalKernel3>::
    Point_3_input&
    T_Alpha_complex_3_edge_dual_restriction< AlphaComplex3, SphericalKernel3, LinearIntervalKernel3>::
    get_source(Boundary_edge& edge)
    {
      assert(!this->is_full_circle());
      return boost::get<0>(edge);
    }

    template <class AlphaComplex3, class SphericalKernel3, class LinearIntervalKernel3>
    typename T_Alpha_complex_3_edge_dual_restriction< AlphaComplex3, SphericalKernel3, LinearIntervalKernel3>::
    Point_3_input&
    T_Alpha_complex_3_edge_dual_restriction< AlphaComplex3, SphericalKernel3, LinearIntervalKernel3>::
    get_target(Boundary_edge& edge)
    {
      assert(!this->is_full_circle());
      return this->get_source(this->m_boundary_edges[boost::get<1>(edge)]);
    }

    template <class AlphaComplex3, class SphericalKernel3, class LinearIntervalKernel3>
    const typename T_Alpha_complex_3_edge_dual_restriction< AlphaComplex3, SphericalKernel3, LinearIntervalKernel3>::
    Point_3_input&
    T_Alpha_complex_3_edge_dual_restriction< AlphaComplex3, SphericalKernel3, LinearIntervalKernel3>::
    get_source(const Boundary_edge& edge)const
    {
      assert(!this->is_full_circle());
      return boost::get<0>(edge);
    }

    template <class AlphaComplex3, class SphericalKernel3, class LinearIntervalKernel3>
    const typename T_Alpha_complex_3_edge_dual_restriction< AlphaComplex3, SphericalKernel3, LinearIntervalKernel3>::
    Point_3_input&
    T_Alpha_complex_3_edge_dual_restriction< AlphaComplex3, SphericalKernel3, LinearIntervalKernel3>::
    get_target(const Boundary_edge& edge)const
    {
      assert(!this->is_full_circle());
      return this->get_source(this->m_boundary_edges[boost::get<1>(edge)]);
    }

    template <class AlphaComplex3, class SphericalKernel3, class LinearIntervalKernel3>
    bool
    T_Alpha_complex_3_edge_dual_restriction< AlphaComplex3, SphericalKernel3, LinearIntervalKernel3>::
    is_boundary_Voronoi_segment(const Boundary_edge& edge)const
    {
      assert(!this->is_full_circle());
      return boost::get<2>(edge);
    }

    template <class AlphaComplex3, class SphericalKernel3, class LinearIntervalKernel3>
    bool
    T_Alpha_complex_3_edge_dual_restriction< AlphaComplex3, SphericalKernel3, LinearIntervalKernel3>::
    is_boundary_circular_arc(const Boundary_edge& edge)const
    {
      assert(!this->is_full_circle());
      return !this->is_boundary_Voronoi_segment(edge);
    }

    template <class AlphaComplex3, class SphericalKernel3, class LinearIntervalKernel3>
    bool
    T_Alpha_complex_3_edge_dual_restriction< AlphaComplex3, SphericalKernel3, LinearIntervalKernel3>::
    is_positively_oriented(const Boundary_edge& edge)const
    {
      assert(!this->is_full_circle());
      return boost::get<3>(edge);
    }

    template <class AlphaComplex3, class SphericalKernel3, class LinearIntervalKernel3>
    typename T_Alpha_complex_3_edge_dual_restriction< AlphaComplex3, SphericalKernel3, LinearIntervalKernel3>::
    Boundary_edges_iterator
    T_Alpha_complex_3_edge_dual_restriction< AlphaComplex3, SphericalKernel3, LinearIntervalKernel3>::
    boundary_edges_begin(void)const
    {
      return this->m_boundary_edges.begin();
    }

    template <class AlphaComplex3, class SphericalKernel3, class LinearIntervalKernel3>
    typename T_Alpha_complex_3_edge_dual_restriction< AlphaComplex3, SphericalKernel3, LinearIntervalKernel3>::
    Boundary_edges_iterator
    T_Alpha_complex_3_edge_dual_restriction< AlphaComplex3, SphericalKernel3, LinearIntervalKernel3>::
    boundary_edges_end(void)const
    {
      return this->m_boundary_edges.end();
    }

    template <class AlphaComplex3, class SphericalKernel3, class LinearIntervalKernel3> 
    template <class NT>
    typename T_Alpha_complex_3_edge_dual_restriction<AlphaComplex3, SphericalKernel3, LinearIntervalKernel3>::FT_output  
    T_Alpha_complex_3_edge_dual_restriction<AlphaComplex3, SphericalKernel3, LinearIntervalKernel3>::  
    multiply_by_pi(const NT& value)const
    {
      return this->m_multiply_by_pi(value);
    }

    template <class AlphaComplex3, class SphericalKernel3, class LinearIntervalKernel3> 
    typename SphericalKernel3::FT
    T_Alpha_complex_3_edge_dual_restriction<AlphaComplex3, SphericalKernel3, LinearIntervalKernel3>::  
    get_circle_squared_radius(void)const
    {
      typename SphericalKernel3::Sphere_3 S_1
	(CGAL::Cartesian_converter<Input_kernel, SphericalKernel3>()
	 (this->m_edge.first->vertex(this->m_edge.second)->point().point()),
	 CGAL::NT_converter<typename Input_kernel::FT, typename SphericalKernel3::FT>()
	 (this->m_edge.first->vertex(this->m_edge.second)->point().weight() + 
	  (*this->m_alpha_complex).get_alpha()));
      typename SphericalKernel3::Sphere_3 S_2
      (CGAL::Cartesian_converter<Input_kernel, SphericalKernel3>()
       (this->m_edge.first->vertex(this->m_edge.third)->point().point()),
       CGAL::NT_converter<typename Input_kernel::FT, typename SphericalKernel3::FT>()
       (this->m_edge.first->vertex(this->m_edge.third)->point().weight() + 
	(*this->m_alpha_complex).get_alpha()));
      assert(typename SphericalKernel3::Do_intersect_3()(S_1, S_2));
      typename SphericalKernel3::Intersect_3 intersection;
      CGAL::Object obj = intersection(S_1, S_2);
      
      if(!obj.is<typename SphericalKernel3::Circle_3>())
	return 0;
      
      typename SphericalKernel3::Circle_3 
      C = CGAL::object_cast<typename SphericalKernel3::Circle_3>(obj);
      return C.squared_radius();
    }

    template <class AlphaComplex3, class SphericalKernel3, class LinearIntervalKernel3> 
    typename T_Alpha_complex_3_edge_dual_restriction<AlphaComplex3, SphericalKernel3, LinearIntervalKernel3>::FT_output
    T_Alpha_complex_3_edge_dual_restriction<AlphaComplex3, SphericalKernel3, LinearIntervalKernel3>::  
    get_area_from_Voronoi_segment(Boundary_edge& edge)
    {
      Vector_3_output u = this->get_source(edge).get_output_point(*this->m_alpha_complex) -
	this->m_Voronoi_facet_center;
      Vector_3_output v = this->get_target(edge).get_output_point(*this->m_alpha_complex) - 
	this->m_Voronoi_facet_center;
      
      return
	CGAL::sqrt(CGAL::cross_product(u, v).squared_length()) / 2 * (this->is_positively_oriented(edge) ? 1 : -1);
    }

    template <class AlphaComplex3, class SphericalKernel3, class LinearIntervalKernel3> 
    typename T_Alpha_complex_3_edge_dual_restriction<AlphaComplex3, SphericalKernel3, LinearIntervalKernel3>::FT_output
    T_Alpha_complex_3_edge_dual_restriction<AlphaComplex3, SphericalKernel3, LinearIntervalKernel3>::  
    get_area_from_circular_arc(Boundary_edge& edge, const typename SphericalKernel3::FT& squared_radius)
    {
      //Previously unhandled case : if degenerated, squared radius of
      //circular arc is 0 and we should return a null area.
      // assert(squared_radius > 0);
      if(squared_radius == 0)
	return 0;
      FT_output sr = CGAL::NT_converter<typename SphericalKernel3::FT, FT_output>()(squared_radius);
      Vector_3_output u = this->get_source(edge).get_output_point(*this->m_alpha_complex) - 
	this->m_Voronoi_facet_center;
      Vector_3_output v = this->get_target(edge).get_output_point(*this->m_alpha_complex) - 
	this->m_Voronoi_facet_center;
      FT_output cos_u_v = (u * v)/ sr;
      FT_output angle = this->m_get_arc_cosinus(cos_u_v);
      if(!this->is_positively_oriented(edge))
	angle = this->multiply_by_pi(2) - angle;
      return sr * angle / FT_output(2);
    }

    template <class AlphaComplex3, class SphericalKernel3, class LinearIntervalKernel3> 
    typename T_Alpha_complex_3_edge_dual_restriction<AlphaComplex3, SphericalKernel3, LinearIntervalKernel3>::FT_output
    T_Alpha_complex_3_edge_dual_restriction<AlphaComplex3, SphericalKernel3, LinearIntervalKernel3>::  
    get_area_from_boundary_edge(Boundary_edge& edge, 
				const typename SphericalKernel3::FT& squared_radius)
    {
      if(this->is_boundary_Voronoi_segment(edge))
	{
	  return this->get_area_from_Voronoi_segment(edge);
	}
      else
	{
	  return this->get_area_from_circular_arc(edge, squared_radius);
	}
    }

    template <class AlphaComplex3, class SphericalKernel3, class LinearIntervalKernel3>
    typename T_Alpha_complex_3_edge_dual_restriction< AlphaComplex3, SphericalKernel3, LinearIntervalKernel3>::
    FT_output
    T_Alpha_complex_3_edge_dual_restriction< AlphaComplex3, SphericalKernel3, LinearIntervalKernel3>::
    area(void)
    {
      CGAL::Protect_FPU_rounding<true> protector(CGAL_FE_TONEAREST);
      typename SphericalKernel3::FT squared_radius = 0;

      //do the computation iff there is at least one area computation from circular arc boundary.
      if((*this->m_alpha_complex).classify(this->m_edge) != AlphaComplex3::INTERIOR)
	squared_radius = this->get_circle_squared_radius();
      
      FT_output area = 0;
      if(this->is_full_circle() || this->is_degenerated_full_circle())
	return this->multiply_by_pi(squared_radius);
      else
	for(unsigned i = 0; i < this->m_boundary_edges.size(); i++)
	  {
	    area += this->get_area_from_boundary_edge(this->m_boundary_edges[i], squared_radius);
	  }
      return area;
    }

    template <class AlphaComplex3, class SphericalKernel3, class LinearIntervalKernel3>
    CGAL::Sign
    T_Alpha_complex_3_edge_dual_restriction< AlphaComplex3, SphericalKernel3, LinearIntervalKernel3>::
    is_last_edge_positively_oriented_filtered(const Point_3_input& source, const Point_3_input& target)const
    {
      try
	{
	  return CGAL::get_certain(this->is_last_edge_positively_oriented
				   <Geom_traits, SphericalKernel3>(source, target));
	}
      catch(CGAL::Uncertain_conversion_exception e)
	{
	  CGAL::Uncertain<CGAL::Sign> s = this->is_last_edge_positively_oriented
	    <Exact_geom_traits, Exact_spherical_kernel>(source, target);
	  return s.inf() == s.sup() ? CGAL::get_certain(s) : CGAL::ZERO;
	}
    }

    template <class AlphaComplex3, class SphericalKernel3, class LinearIntervalKernel3>
    template <class TempInputKernel, class TempSphericalKernel>
    CGAL::Uncertain<CGAL::Sign>
    T_Alpha_complex_3_edge_dual_restriction< AlphaComplex3, SphericalKernel3, LinearIntervalKernel3>::
    is_last_edge_positively_oriented(const Point_3_input& source, const Point_3_input& target)const
    {
      typename TempSphericalKernel::Point_3 v1
	(CGAL::Cartesian_converter<Geom_traits, TempSphericalKernel>()
	 (this->m_edge.first->vertex(this->m_edge.third)->point()));
      typename TempSphericalKernel::Point_3 v2
      (CGAL::Cartesian_converter<Geom_traits, TempSphericalKernel>()
       (this->m_edge.first->vertex(this->m_edge.second)->point()));
      if(source.is_circumcenter_point() && target.is_circumcenter_point())
	{
	  typename TempSphericalKernel::Point_3 s
	    (CGAL::Cartesian_converter<TempInputKernel, TempSphericalKernel>()
	     (source.template get_circumcenter_point<TempInputKernel, TempSphericalKernel>()));
	  typename TempSphericalKernel::Point_3 t
	    (CGAL::Cartesian_converter<TempInputKernel, TempSphericalKernel>()
	     (target.template get_circumcenter_point<TempInputKernel, TempSphericalKernel>()));
	  return Orientation_with_roots_3()
	    (s.x() - v1.x(), t.x() - v1.x(), v2.x() - v1.x(),
	     s.y() - v1.y(), t.y() - v1.y(), v2.y() - v1.y(),
	     s.z() - v1.z(), t.z() - v1.z(), v2.z() - v1.z());
	}
      else if(source.is_circular_arc_point() && target.is_circumcenter_point())
	{
	  typename TempSphericalKernel::Circular_arc_point_3 s = 
	    source.template get_circular_arc_point<TempInputKernel, TempSphericalKernel>(*this->m_alpha_complex);
	  typename TempSphericalKernel::Point_3 t
	    (CGAL::Cartesian_converter<TempInputKernel, TempSphericalKernel>()
	     (target.template get_circumcenter_point<TempInputKernel, TempSphericalKernel>()));
	  return Orientation_with_roots_3()
	    (s.x() - v1.x(), t.x() - v1.x(), v2.x() - v1.x(),
	     s.y() - v1.y(), t.y() - v1.y(), v2.y() - v1.y(),
	     s.z() - v1.z(), t.z() - v1.z(), v2.z() - v1.z());
	}
      else if(source.is_circumcenter_point() && target.is_circular_arc_point())
	{
	  typename TempSphericalKernel::Point_3 s
	    (CGAL::Cartesian_converter<TempInputKernel, TempSphericalKernel>()
	     (source.template get_circumcenter_point<TempInputKernel, TempSphericalKernel>()));
	  typename TempSphericalKernel::Circular_arc_point_3 t = 
	    target.template get_circular_arc_point<TempInputKernel, TempSphericalKernel>(*this->m_alpha_complex);
	  return Orientation_with_roots_3()
	    (s.x() - v1.x(), t.x() - v1.x(), v2.x() - v1.x(),
	     s.y() - v1.y(), t.y() - v1.y(), v2.y() - v1.y(),
	     s.z() - v1.z(), t.z() - v1.z(), v2.z() - v1.z());
	}
      else
	{
	  typename TempSphericalKernel::Circular_arc_point_3 s = 
	    source.template get_circular_arc_point<TempInputKernel, TempSphericalKernel>(*this->m_alpha_complex);
	  typename TempSphericalKernel::Circular_arc_point_3 t = 
	  target.template get_circular_arc_point<TempInputKernel, TempSphericalKernel>(*this->m_alpha_complex);
	  return Orientation_with_roots_3()
	  (s.x() - v1.x(), t.x() - v1.x(), v2.x() - v1.x(),
	   s.y() - v1.y(), t.y() - v1.y(), v2.y() - v1.y(),
	   s.z() - v1.z(), t.z() - v1.z(), v2.z() - v1.z());
	}
    }

    template <class AlphaComplex3, class SphericalKernel3, class LinearIntervalKernel3>
    bool
    T_Alpha_complex_3_edge_dual_restriction< AlphaComplex3, SphericalKernel3, LinearIntervalKernel3>::
    is_degenerated(const Facet& start, const Facet& end)const
    {
      if( 
	 (start.first != end.first || start.second != end.second) &&
	 (start.first != this->m_alpha_complex->mirror_facet(end).first ||
	  start.second != this->m_alpha_complex->mirror_facet(end).second)
	  )
	return false;

      try
	{
	  return this->m_point_builder.is_degenerated(start, *this->m_alpha_complex);
	}
      catch(CGAL::Uncertain_conversion_exception e)
	{
	  return this->m_point_builder_exact.is_degenerated(start, *this->m_alpha_complex);
	}
    }

    template <class AlphaComplex3, class SphericalKernel3, class LinearIntervalKernel3>
    typename T_Alpha_complex_3_edge_dual_restriction< AlphaComplex3, SphericalKernel3, LinearIntervalKernel3>::
    Facet
    T_Alpha_complex_3_edge_dual_restriction< AlphaComplex3, SphericalKernel3, LinearIntervalKernel3>::
    get_first_cw_facet(const Facet& facet)const
    {
      int v_1 = facet.first->index(this->m_edge.first->vertex(this->m_edge.second));
      int v_2 = facet.first->index(this->m_edge.first->vertex(this->m_edge.third));
      if(AlphaComplex3::next_around_edge(v_1, v_2) == facet.second)
	return facet;
      else
	return this->m_alpha_complex->mirror_facet(facet);
    }

    template <class AlphaComplex3, class SphericalKernel3, class LinearIntervalKernel3>
    typename T_Alpha_complex_3_edge_dual_restriction< AlphaComplex3, SphericalKernel3, LinearIntervalKernel3>::
    Facet_circulator
    T_Alpha_complex_3_edge_dual_restriction< AlphaComplex3, SphericalKernel3, LinearIntervalKernel3>::
    get_next_facet(Facet_circulator facet)const
    {
      --facet;
      while((*this->m_alpha_complex).classify(*facet) == AlphaComplex3::EXTERIOR)
	--facet;

      return facet;
    }

    template <class AlphaComplex3, class SphericalKernel3, class LinearIntervalKernel3>
    void
    T_Alpha_complex_3_edge_dual_restriction< AlphaComplex3, SphericalKernel3, LinearIntervalKernel3>::
    add_boundary_circular_arc_source(const Point_3_input& point)
    {
      assert(!this->is_full_circle());
      if(!this->m_boundary_edges.empty())
	{
	  CGAL::Sign sign = this->is_last_edge_positively_oriented_filtered
	    (boost::get<0>(this->m_boundary_edges.back()), point);
	  if(sign == CGAL::NEGATIVE)
	    {
	      this->m_is_center_positively_oriented = false;
	      boost::get<3>(this->m_boundary_edges.back()) = false;
	    }
	}
    
      this->m_boundary_edges.push_back(Boundary_edge(point, 
						     this->get_number_of_boundary_edges() + 1,
						     false,
						     true));
    
    }

    template <class AlphaComplex3, class SphericalKernel3, class LinearIntervalKernel3>
    void
    T_Alpha_complex_3_edge_dual_restriction< AlphaComplex3, SphericalKernel3, LinearIntervalKernel3>::
    add_boundary_Voronoi_segment_source(const Point_3_input& point)
    {
      assert(!this->is_full_circle());
      if(!this->m_boundary_edges.empty())
	{
	  CGAL::Sign sign = this->is_last_edge_positively_oriented_filtered
	    (boost::get<0>(this->m_boundary_edges.back()), point);
	  if(sign == CGAL::NEGATIVE)
	    {
	      this->m_is_center_positively_oriented = false;
	      boost::get<3>(this->m_boundary_edges.back()) = false;
	    }
	}
      this->m_boundary_edges.push_back(Boundary_edge(point, 
						     this->get_number_of_boundary_edges() + 1,
						     true,
						     true));
    }

    template <class AlphaComplex3, class SphericalKernel3, class LinearIntervalKernel3>
    void
    T_Alpha_complex_3_edge_dual_restriction< AlphaComplex3, SphericalKernel3, LinearIntervalKernel3>::
    build_from_interior_facet(const Facet& facet, bool is_open_arc)
    {
      assert(!is_open_arc);
      this->add_boundary_Voronoi_segment_source((*this->m_alpha_complex).mirror_facet(facet).first); 
    }

    template <class AlphaComplex3, class SphericalKernel3, class LinearIntervalKernel3>
    void
    T_Alpha_complex_3_edge_dual_restriction< AlphaComplex3, SphericalKernel3, LinearIntervalKernel3>::
    build_from_regular_facet(const Facet& facet, Facet& facet_starting_arc, 
			     Facet& facet_ending_arc, bool& is_open_arc)
    {
      if(is_open_arc)
	{
	  //handle prev arc , add segment joining intersection of 3 spheres and dual of the interior tetrahedron
	  //in this case the interior coface(tetrahedron) of the facet lies to the side in the direction of iteration over facets
	  assert((*this->m_alpha_complex).classify
		 ((*this->m_alpha_complex).mirror_facet(facet).first) == AlphaComplex3::EXTERIOR);

	  facet_ending_arc = (*this->m_alpha_complex).mirror_facet(facet); 
	  if(!this->is_degenerated(facet_starting_arc,facet_ending_arc))
	    this->add_boundary_circular_arc_source(facet_starting_arc);
	  this->add_boundary_Voronoi_segment_source(facet_ending_arc);

	  is_open_arc = false;
	}
      else
	{
	  if((*this->m_alpha_complex).classify
	     ((*this->m_alpha_complex).mirror_facet(facet).first) == AlphaComplex3::EXTERIOR)
	    {
	      //add segment joining intersection of 3 spheres and dual of the interior tetrahedron
	      //in this case the interior coface(tetrahedron) of the facet lies to the side in the direction of iteration over facets
	      //(actually this case will arise in case fcurrent==fstart)
	      facet_ending_arc = (*this->m_alpha_complex).mirror_facet(facet);
	      this->add_boundary_Voronoi_segment_source(facet_ending_arc);
	    }
	  else
	    {
	      //add segment dual of the interior tetrahedron and joining intersection of 3 spheres                  
	      //in this case the interior coface(tetrahedron) of the facet lies to the side in the direction opposite to that of iteration over facets
	      //update start point of arc to be handled at next facet, set arc_open=1
	      facet_starting_arc = facet; 
	      this->add_boundary_Voronoi_segment_source
	      ((*this->m_alpha_complex).mirror_facet(facet).first);
	      is_open_arc = true;
	    }
	}
    }

    template <class AlphaComplex3, class SphericalKernel3, class LinearIntervalKernel3>
    void
    T_Alpha_complex_3_edge_dual_restriction< AlphaComplex3, SphericalKernel3, LinearIntervalKernel3>::
    build_from_singular_facet(const Facet& facet, Facet& facet_starting_arc, 
			      Facet& facet_ending_arc, bool& is_open_arc)
    {
      facet_ending_arc = (*this->m_alpha_complex).mirror_facet(facet); 
      if(is_open_arc)
	{
	  //handle prev arc , add segment joining two intersection points of 3 spheres and update start point of arc to be handled at next facet
	  if(!this->is_degenerated(facet_starting_arc,facet_ending_arc))
	    this->add_boundary_circular_arc_source(facet_starting_arc);
	  this->add_boundary_Voronoi_segment_source(facet_ending_arc);

	  facet_starting_arc = facet;
	}
      else
	{
	  //add segment joining two intersection points of 3 spheres and update start point of arc to be handled at next facet, set arc_open=1
	  //(actually this case will arise in case fcurrent==fstart)
	  facet_starting_arc = facet;
	  this->add_boundary_Voronoi_segment_source(facet_ending_arc);
		
	  is_open_arc = true;
	}
    }

    template <class AlphaComplex3, class SphericalKernel3, class LinearIntervalKernel3>
    void
    T_Alpha_complex_3_edge_dual_restriction< AlphaComplex3, SphericalKernel3, LinearIntervalKernel3>::
    close_boundary(const Facet& facet, Facet& facet_starting_arc, 
		   Facet& facet_ending_arc, bool is_open_arc)
    {
      assert(!this->is_full_circle());

      if(is_open_arc)
	{
	  assert(((*this->m_alpha_complex).classify(facet) == AlphaComplex3::SINGULAR) ||
		 ((*this->m_alpha_complex).classify(facet.first) == AlphaComplex3::INTERIOR && 
		  (*this->m_alpha_complex).classify
		  ((*this->m_alpha_complex).mirror_facet(facet).first) == AlphaComplex3::EXTERIOR));
	
	  //facet_ending_arc = facet; 
	  facet_ending_arc = (*this->m_alpha_complex).mirror_facet(facet);
	
	  if(!this->is_degenerated(facet_starting_arc,facet_ending_arc))
	    this->add_boundary_circular_arc_source(facet_starting_arc);
	}
    
      boost::get<1>(this->m_boundary_edges.back()) = 0;
      CGAL::Sign sign = this->is_last_edge_positively_oriented_filtered
	(this->get_source(this->m_boundary_edges.back()),
	 this->get_target(this->m_boundary_edges.back()));
      if(sign == CGAL::NEGATIVE)
	{
	  this->m_is_center_positively_oriented = false;
	  boost::get<3>(this->m_boundary_edges.back()) = false;
	}
    }

    template <class AlphaComplex3, class SphericalKernel3, class LinearIntervalKernel3>
    void
    T_Alpha_complex_3_edge_dual_restriction< AlphaComplex3, SphericalKernel3, LinearIntervalKernel3>::
    build(void)
    {
      assert(!(*this->m_alpha_complex).is_infinite(this->m_edge));  
      assert((*this->m_alpha_complex).classify(this->m_edge) != AlphaComplex3::EXTERIOR);     
                                                        
      if(this->is_full_circle())
	return;
    
      Facet_circulator it = (*this->m_alpha_complex).incident_facets(this->m_edge);
      it = this->get_next_facet(it);
      Facet_circulator end = it;
        
      bool    is_open_arc = false;        
      Facet   facet_starting_arc;
      Facet   facet_ending_arc;
                
      do
	{            
	  Facet facet = this->get_first_cw_facet(*it);
	  switch((*this->m_alpha_complex).classify(facet))
	    {
	    case AlphaComplex3::INTERIOR :
	      this->build_from_interior_facet(facet, is_open_arc); 
	      break;
	    case AlphaComplex3::SINGULAR : 
	      this->build_from_singular_facet(facet, facet_starting_arc, facet_ending_arc, is_open_arc); 
	      break;
	    case AlphaComplex3::REGULAR : 
	      this->build_from_regular_facet(facet, facet_starting_arc, facet_ending_arc, is_open_arc); 
	      break;
	    default:
	      assert(false);
	      break;
	    }
          
	  it = this->get_next_facet(it);
	}
      while(it != end);

      this->close_boundary(get_first_cw_facet(*it), facet_starting_arc, facet_ending_arc, is_open_arc);
    }

  }//end namespace GT

}//end namespace SBL

#endif
