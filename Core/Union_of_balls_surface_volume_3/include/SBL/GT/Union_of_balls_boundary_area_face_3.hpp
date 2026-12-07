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
#ifndef _SBL_GT_UNION_OF_BALLS_BOUNDARY_AREA_FACE_3_HPP_
#define _SBL_GT_UNION_OF_BALLS_BOUNDARY_AREA_FACE_3_HPP_

/** \file Union_of_balls_boundary_area_face_3.hpp
    \brief Pyramid base area for computation of the volume of the boundary of the union of 3D balls with a half-edge data structure for CGAL.
    \author Tom Dreyfus
    \details 
    <b>Namespace</b>: GT\n

    <b>Dependency level</b>: 1\n
 
    <b>Dependency list</b> :

    \li SBL/GT/Spherical_kernel_extension_3.hpp
 
    <b>External Dependency list</b> : None\n
*/

//todo: rename Union_of_balls_boundary_3_face_area.hpp

#ifndef _STL_ASSERT_H_
#define _STL_ASSERT_H_
#include <assert.h>
#endif

#ifndef _CGAL_EXACT_SPHERICAL_KERNEL_3_H_
#include <CGAL/Exact_spherical_kernel_3.h>
#endif

#ifndef _SBL_GT_SPHERICAL_KERNEL_EXTENSION_3_HPP_
#include <SBL/GT/Spherical_kernel_extension_3.hpp>
#endif

#ifndef _SBL_GT_TRIGONOMETRIC_INTERVAL_KERNEL_HPP_
#include <SBL/GT/Trigonometric_interval_kernel.hpp>
#endif

#ifndef _SBL_GT_CONVERTER_GEOMETRIC_OBJECTS_3_TO_INTERVAL_HPP_
#include <SBL/GT/Converter_geometric_objects_3_to_interval.hpp>
#endif

namespace SBL
{

  namespace GT
  {
    
    //List of classes
    template <class UnionOfBallsBoundary3, class SphericalKernel3, class LinearIntervalKernel3> 
    class T_Union_of_balls_boundary_area_face_3;      

    /**
     */
    template<class UnionOfBallsBoundary3, 
	     class SphericalKernel3,
	     class LinearIntervalKernel3> 
    class T_Union_of_balls_boundary_area_face_3
    {
      
    public:
      
      typedef T_Union_of_balls_boundary_area_face_3
      <UnionOfBallsBoundary3, SphericalKernel3, 
       LinearIntervalKernel3>                                 Self;

      typedef typename UnionOfBallsBoundary3::Face_handle     Face_handle;

      //Output geometric objects

    private:

      typedef typename LinearIntervalKernel3::FT              FT;

      typedef typename LinearIntervalKernel3::Point_3         Point_3;

      typedef typename LinearIntervalKernel3::Sphere_3        Sphere_3;

      typedef typename LinearIntervalKernel3::Circle_3        Circle_3;

      typedef typename LinearIntervalKernel3::Vector_3        Vector_3;

      //Conversions

    private:

      typedef T_Converter_geometric_objects_3_to_interval
      <LinearIntervalKernel3>                                 Converter;

      typedef typename Converter::FT_converter                FT_converter;

      typedef typename Converter::Point_3_converter           Point_3_converter;

      typedef typename Converter::Sphere_3_converter          Sphere_3_converter;

      typedef typename Converter::Circle_3_converter          Circle_3_converter;

      typedef typename Converter::Vector_3_converter          Vector_3_converter;

      //Spherical kernel computations

    private:

      typedef T_Spherical_kernel_extension_3<SphericalKernel3>Spherical_kernel_extension_3;

      typedef typename Spherical_kernel_extension_3::
      Circular_arc_vector_3                                   Circular_arc_vector_3;

      typedef typename Spherical_kernel_extension_3::
      Circular_arc_point_3                                    Circular_arc_point_3;

      typedef typename Spherical_kernel_extension_3::
      Construct_tangent_vector_3                              Construct_tangent_vector_3;
      typedef T_Spherical_kernel_extension_3<CGAL::Exact_spherical_kernel_3> Spherical_kernel_extension_3_exact;

      typedef typename Spherical_kernel_extension_3_exact::
      Construct_tangent_vector_3                              Construct_tangent_vector_3_exact;

      //Union Of Balls Boundary objects

    private:

      typedef typename UnionOfBallsBoundary3::Halfedge_handle      Halfedge_handle;

      typedef typename UnionOfBallsBoundary3::Vertex_handle        Vertex_handle;

      typedef typename UnionOfBallsBoundary3::Hole_leader_iterator Hole_leader_iterator;

      //Trigonometric calculations

    private:

      typedef Trigonometric_interval_kernel::Multiply_by_pi  Multiply_by_pi;

      typedef Trigonometric_interval_kernel::Get_arc_cosinus Get_arc_cosinus;

      //! \name Attributes
      //! @{

    private:

      Construct_tangent_vector_3 m_construct_tangent_vector_3;

      Construct_tangent_vector_3_exact m_construct_tangent_vector_3_exact;

      Multiply_by_pi             m_multiply_by_pi;

      Get_arc_cosinus            m_get_arc_cosinus;

      FT_converter               m_ft_converter;

      Point_3_converter          m_point_converter;

      Sphere_3_converter         m_sphere_converter;

      Circle_3_converter         m_circle_converter;

      Vector_3_converter         m_vector_converter;

      UnionOfBallsBoundary3&  m_boundary;

      std::map<Vertex_handle, Circular_arc_point_3> m_circular_arc_points_map;

      std::map<Halfedge_handle, CGAL::Sign> m_is_largest_part_of_circle_map;

      std::map<Halfedge_handle, FT> m_geodesic_curvature_map;

      //! @}
      //! \name Constructors
      //! @{

    public:

      inline T_Union_of_balls_boundary_area_face_3(UnionOfBallsBoundary3& boundary);

      //! @}
      //! \name Functors
      //! @{

    public:

      inline FT operator()(Face_handle f)const;

      //! @}
      //! \name Build Area
      //! @{

    private:

      inline Halfedge_handle get_next_halfedge(Halfedge_handle h)const;

      template <class NT>
      inline FT multiply_by_pi(const NT& value)const;

      inline FT get_angle_modulo_pi(const Vector_3& V_1, const Vector_3& V_2)const;

      inline FT get_angle_modulo_2_pi(const Vector_3& V1, const Vector_3& V2, CGAL::Sign sign)const;

      inline FT get_circular_arc_angle(Halfedge_handle h,
				       const Point_3& center)const;

      inline Vector_3 get_tangent(Halfedge_handle h, Vertex_handle v)const;

      inline const FT& get_geodesic_curvature(Halfedge_handle h)const;

      inline void set_geodesic_curvature(Halfedge_handle h);

      inline FT get_area_of_sphere(Face_handle f)const;

      //exact comparison is required !!
      CGAL::Sign is_largest_part_of_circle_filtered(Halfedge_handle h)const;

      template <class TempSphericalKernel>
      inline CGAL::Uncertain<CGAL::Sign> is_largest_part_of_circle(Halfedge_handle h)const;

      inline bool is_incident_to_face_of_smallest_part_of_sphere_filtered(Halfedge_handle h)const;

      template <class TempSphericalKernel>
      inline CGAL::Uncertain<bool> is_incident_to_face_of_smallest_part_of_sphere(Halfedge_handle h)const;

      inline FT get_sum_of_angles_of_halfedges_of_face
      (Halfedge_handle h)const;

      inline FT get_sum_of_integrated_geodesic_curvatures_of_face
      (Halfedge_handle h)const;

      inline FT get_area_of_simply_connected_face
      (Face_handle face, Halfedge_handle h, bool is_hole)const;

      //! @}

    };//end class T_Union_of_balls_boundary_area_face_3

    //Implementation

    template <class UnionOfBallsBoundary3, class SphericalKernel3, class LinearIntervalKernel3> 
    T_Union_of_balls_boundary_area_face_3<UnionOfBallsBoundary3, SphericalKernel3, LinearIntervalKernel3>::  
    T_Union_of_balls_boundary_area_face_3(UnionOfBallsBoundary3& boundary)
      : m_boundary(boundary)
    {
      CGAL::Protect_FPU_rounding<true> protector(CGAL_FE_TONEAREST);
      for(typename UnionOfBallsBoundary3::Halfedge_iterator
	    it = boundary.halfedges_begin(); it != boundary.halfedges_end(); it++)
	if(!it->is_degenerated())
	  {
	    this->set_geodesic_curvature(it); 
	    if(!it->is_degenerated_full_circle() && !it->is_full_circle())
	      this->m_is_largest_part_of_circle_map.insert
		(std::make_pair(it,  this->is_largest_part_of_circle_filtered(it)));
	  }
      else
	this->set_geodesic_curvature(it);

      for(typename UnionOfBallsBoundary3::Vertex_iterator
	    it = boundary.vertices_begin(); it != boundary.vertices_end(); it++)
	{
	  try
	    {
	      this->m_circular_arc_points_map.insert
		(std::make_pair(it, boundary.template get_point<SphericalKernel3>(it)));
	    }
	  catch(CGAL::Uncertain_conversion_exception e)
	    {
	      typename CGAL::Exact_spherical_kernel_3::Circular_arc_point_3 
		p = boundary.template get_point<CGAL::Exact_spherical_kernel_3>(it);
	      typename SphericalKernel3::Circular_arc_point_3 q
		(CGAL::NT_converter<typename CGAL::Exact_spherical_kernel_3::Root_of_2,
		 typename SphericalKernel3::Root_of_2>()(p.x()),
		 CGAL::NT_converter<typename CGAL::Exact_spherical_kernel_3::Root_of_2,
		 typename SphericalKernel3::Root_of_2>()(p.y()),
		 CGAL::NT_converter<typename CGAL::Exact_spherical_kernel_3::Root_of_2,
		 typename SphericalKernel3::Root_of_2>()(p.z()));
	      this->m_circular_arc_points_map.insert
		(std::make_pair(it, q));
	    }
	}
    }

    template <class UnionOfBallsBoundary3, class SphericalKernel3, class LinearIntervalKernel3> 
    typename T_Union_of_balls_boundary_area_face_3<UnionOfBallsBoundary3, SphericalKernel3, LinearIntervalKernel3>::FT
    T_Union_of_balls_boundary_area_face_3<UnionOfBallsBoundary3, SphericalKernel3, LinearIntervalKernel3>::  
    operator()(Face_handle face)const
    {
      CGAL::Protect_FPU_rounding<true> protector(CGAL_FE_TONEAREST);
      if(face->is_degenerated())
	return CGAL::to_interval(0);

      if(face->is_full_sphere())
	return this->get_area_of_sphere(face); 
          
      FT area = this->get_area_of_simply_connected_face(face, face->halfedge(), false);
      for(Hole_leader_iterator it = this->m_boundary.holes_begin(face); it != this->m_boundary.holes_end(face); it++)
	area -= this->get_area_of_simply_connected_face(face, *it, true);
      
      return area;
    }

    template <class UnionOfBallsBoundary3, class SphericalKernel3, class LinearIntervalKernel3> 
    typename T_Union_of_balls_boundary_area_face_3<UnionOfBallsBoundary3, SphericalKernel3, LinearIntervalKernel3>::Halfedge_handle
    T_Union_of_balls_boundary_area_face_3<UnionOfBallsBoundary3, SphericalKernel3, LinearIntervalKernel3>::
    get_next_halfedge(Halfedge_handle h)const
    {
      //Particular case with tangent balls : it exists degenerated
      //halfedges that points to himself
      Halfedge_handle begin = h;
      do
	{
	  h = h->next();
	}
      while(h->is_degenerated() && h != begin);
      return h;
    }

    template <class UnionOfBallsBoundary3, class SphericalKernel3, class LinearIntervalKernel3> 
    template <class NT>
    typename T_Union_of_balls_boundary_area_face_3<UnionOfBallsBoundary3, SphericalKernel3, LinearIntervalKernel3>::FT  
    T_Union_of_balls_boundary_area_face_3<UnionOfBallsBoundary3, SphericalKernel3, LinearIntervalKernel3>::  
    multiply_by_pi(const NT& value)const
    {
      return this->m_multiply_by_pi(value);
    }

    template <class UnionOfBallsBoundary3, class SphericalKernel3, class LinearIntervalKernel3> 
    typename T_Union_of_balls_boundary_area_face_3<UnionOfBallsBoundary3, SphericalKernel3, LinearIntervalKernel3>::FT
    T_Union_of_balls_boundary_area_face_3<UnionOfBallsBoundary3, SphericalKernel3, LinearIntervalKernel3>::  
    get_angle_modulo_pi(const Vector_3& V_1, const Vector_3& V_2)const
    {
      FT dot_product = V_1[0]*V_2[0] + V_1[1]*V_2[1] + V_1[2]*V_2[2];
      FT V_1_squared_norm = V_1[0]*V_1[0] + V_1[1]*V_1[1] + V_1[2]*V_1[2];
      FT V_2_squared_norm = V_2[0]*V_2[0] + V_2[1]*V_2[1] + V_2[2]*V_2[2];
      FT cos_V_1_V_2 = dot_product/CGAL::sqrt(V_1_squared_norm*V_2_squared_norm);
      assert(this->m_get_arc_cosinus(cos_V_1_V_2) >= 0 && this->m_get_arc_cosinus(cos_V_1_V_2) <= this->multiply_by_pi(1));
      return this->m_get_arc_cosinus(cos_V_1_V_2);
    }

    template <class UnionOfBallsBoundary3, class SphericalKernel3, class LinearIntervalKernel3> 
    typename T_Union_of_balls_boundary_area_face_3<UnionOfBallsBoundary3, SphericalKernel3, LinearIntervalKernel3>::FT
    T_Union_of_balls_boundary_area_face_3<UnionOfBallsBoundary3, SphericalKernel3, LinearIntervalKernel3>::  
    get_angle_modulo_2_pi(const Vector_3& V_1, const Vector_3& V_2, CGAL::Sign sign)const
    {
    
      return sign != CGAL::NEGATIVE ? 
	this->get_angle_modulo_pi(V_1, V_2) : 
	this->multiply_by_pi(2) - this->get_angle_modulo_pi(V_1, V_2);
    }

    template <class UnionOfBallsBoundary3, class SphericalKernel3, class LinearIntervalKernel3> 
    typename T_Union_of_balls_boundary_area_face_3<UnionOfBallsBoundary3, SphericalKernel3, LinearIntervalKernel3>::
    Vector_3
    T_Union_of_balls_boundary_area_face_3<UnionOfBallsBoundary3, SphericalKernel3, LinearIntervalKernel3>::  
    get_tangent(Halfedge_handle h, Vertex_handle v)const
    {
      assert(this->m_circular_arc_points_map.find(v) != this->m_circular_arc_points_map.end());
      return this->m_vector_converter
	(this->m_construct_tangent_vector_3
	 (this->m_boundary.template get_supporting_sphere<SphericalKernel3>(h->face()),
	  this->m_boundary.template get_supporting_sphere<SphericalKernel3>(h->opposite()->face()),
	  this->m_circular_arc_points_map.find(v)->second));
    }

    template <class UnionOfBallsBoundary3, class SphericalKernel3, class LinearIntervalKernel3> 
    typename T_Union_of_balls_boundary_area_face_3<UnionOfBallsBoundary3, SphericalKernel3, LinearIntervalKernel3>::FT
    T_Union_of_balls_boundary_area_face_3<UnionOfBallsBoundary3, SphericalKernel3, LinearIntervalKernel3>::  
    get_circular_arc_angle(Halfedge_handle h, const Point_3& center)const
    { 
      assert(this->m_circular_arc_points_map.find(h->vertex()) != this->m_circular_arc_points_map.end());
      assert(this->m_circular_arc_points_map.find(h->opposite()->vertex()) != this->m_circular_arc_points_map.end());
      assert(this->m_is_largest_part_of_circle_map.find(h) != this->m_is_largest_part_of_circle_map.end());
      Point_3 p = 
	this->m_point_converter(this->m_circular_arc_points_map.find(h->opposite()->vertex())->second);
      Point_3 q = 
	this->m_point_converter(this->m_circular_arc_points_map.find(h->vertex())->second);

      CGAL::Sign sign = this->m_is_largest_part_of_circle_map.find(h)->second;
      return this->get_angle_modulo_2_pi(p - center, q - center, sign);
    }

    template <class UnionOfBallsBoundary3, class SphericalKernel3, class LinearIntervalKernel3> 
    const typename T_Union_of_balls_boundary_area_face_3<UnionOfBallsBoundary3, SphericalKernel3, LinearIntervalKernel3>::FT&
    T_Union_of_balls_boundary_area_face_3<UnionOfBallsBoundary3, SphericalKernel3, LinearIntervalKernel3>::  
    get_geodesic_curvature(Halfedge_handle h)const
    {
      assert(this->m_geodesic_curvature_map.find(h) != this->m_geodesic_curvature_map.end());

      return this->m_geodesic_curvature_map.find(h)->second;
    }

    template <class UnionOfBallsBoundary3, class SphericalKernel3, class LinearIntervalKernel3> 
    void
    T_Union_of_balls_boundary_area_face_3<UnionOfBallsBoundary3, SphericalKernel3, LinearIntervalKernel3>::  
    set_geodesic_curvature(Halfedge_handle h)
    {
      assert(this->m_geodesic_curvature_map.find(h) == this->m_geodesic_curvature_map.end());

      //If degenerated, the halfedge corresponds to a circle reduced
      //to a point. It should have an infinite geodesic_curvature, but
      //it seems that it tends to -2PI. Note that since there is only
      //one not degenerate face to the halfedge, it is necessarily the
      //largest, hence the negative value.
      if(h->is_degenerated())
	{
	  this->m_geodesic_curvature_map.insert(std::make_pair(h, this->multiply_by_pi(-2)));
	  return;
	}
      typename SphericalKernel3::Circle_3 
	C = this->m_boundary.template get_supporting_circle<SphericalKernel3>(h);
      typename SphericalKernel3::Sphere_3 
	S = this->m_boundary.template get_supporting_sphere<SphericalKernel3>(h->face());
      FT squared_geodesic_curvature = 
	this->m_ft_converter(CGAL::squared_distance(C.center(), S.center())/
			     (C.squared_radius()*S.squared_radius()));

      FT geodesic_curvature = CGAL::sqrt(squared_geodesic_curvature);
      //If incident to a circle reduced to a point, it seems that it
      //the geodesic curvature is always negative, meaning that the
      //face of halfedge is always the largest face to the halfedge,
      //hence the negative value (normal since there is only one face
      //?)
      if(h->is_degenerated_full_circle())
	geodesic_curvature *= -1;
      else
	geodesic_curvature = 
	  (this->is_incident_to_face_of_smallest_part_of_sphere_filtered(h) ? 1 : -1) * geodesic_curvature;
      this->m_geodesic_curvature_map.insert(std::make_pair(h, geodesic_curvature));
    }

    template <class UnionOfBallsBoundary3, class SphericalKernel3, class LinearIntervalKernel3> 
    typename T_Union_of_balls_boundary_area_face_3<UnionOfBallsBoundary3, SphericalKernel3, LinearIntervalKernel3>::FT
    T_Union_of_balls_boundary_area_face_3<UnionOfBallsBoundary3, SphericalKernel3, LinearIntervalKernel3>::  
    get_area_of_sphere(Face_handle f)const
    {
      FT squared_radius = this->m_ft_converter
	(this->m_boundary.template get_supporting_sphere<SphericalKernel3>(f).squared_radius());
      return this->multiply_by_pi(4*squared_radius);
    }

    template <class UnionOfBallsBoundary3, class SphericalKernel3, class LinearIntervalKernel3> 
    CGAL::Sign
    T_Union_of_balls_boundary_area_face_3<UnionOfBallsBoundary3, SphericalKernel3, LinearIntervalKernel3>:: 
    is_largest_part_of_circle_filtered(Halfedge_handle h)const
    {
      try
	{
	  return CGAL::get_certain(this->template is_largest_part_of_circle<SphericalKernel3>(h));
	}
      catch(CGAL::Uncertain_conversion_exception e)
	{
	  CGAL::Uncertain<CGAL::Sign> s = this->template is_largest_part_of_circle<CGAL::Exact_spherical_kernel_3>(h);
	  return s.inf() == s.sup() ? CGAL::get_certain(s) : CGAL::ZERO;
	}
    }

    template <class UnionOfBallsBoundary3, class SphericalKernel3, class LinearIntervalKernel3> 
    template <class TempSphericalKernel>
    CGAL::Uncertain<CGAL::Sign>
    T_Union_of_balls_boundary_area_face_3<UnionOfBallsBoundary3, SphericalKernel3, LinearIntervalKernel3>:: 
    is_largest_part_of_circle(Halfedge_handle h)const
    {
      typename TempSphericalKernel::Circular_arc_3 C = 
	this->m_boundary.template get_circular_arc<TempSphericalKernel>(h);

      typename TempSphericalKernel::Sphere_3 S_1 =
	this->m_boundary.template get_supporting_sphere<TempSphericalKernel>(h->face());

      typename TempSphericalKernel::Sphere_3 S_2 = 
	this->m_boundary.template get_supporting_sphere<TempSphericalKernel>(h->opposite()->face());
      
      return typename SBL::GT::T_Spherical_kernel_extension_3<TempSphericalKernel>::Is_largest_circular_arc_3()(C, S_1, S_2);
    }

    template <class UnionOfBallsBoundary3, class SphericalKernel3, class LinearIntervalKernel3> 
    bool
    T_Union_of_balls_boundary_area_face_3<UnionOfBallsBoundary3, SphericalKernel3, LinearIntervalKernel3>:: 
    is_incident_to_face_of_smallest_part_of_sphere_filtered
    (Halfedge_handle h)const
    {
      try
	{
	  return CGAL::get_certain(this->template is_incident_to_face_of_smallest_part_of_sphere<SphericalKernel3>(h));
	}
      catch(CGAL::Uncertain_conversion_exception e)
	{	
	  CGAL::Uncertain<bool> b = this->template is_incident_to_face_of_smallest_part_of_sphere<CGAL::Exact_spherical_kernel_3>(h);
	  return b.inf() == b.sup() ? CGAL::get_certain(b) : false;
	}	
    }

    template <class UnionOfBallsBoundary3, class SphericalKernel3, class LinearIntervalKernel3> 
    template <class TempSphericalKernel>
    CGAL::Uncertain<bool>
    T_Union_of_balls_boundary_area_face_3<UnionOfBallsBoundary3, SphericalKernel3, LinearIntervalKernel3>:: 
    is_incident_to_face_of_smallest_part_of_sphere
    (Halfedge_handle h)const
    {
      typename TempSphericalKernel::Circle_3 C = 
	this->m_boundary.template get_supporting_circle<TempSphericalKernel>(h);
      typename TempSphericalKernel::Sphere_3 S_1 = 
	this->m_boundary.template get_supporting_sphere<TempSphericalKernel>(h->face());
      typename TempSphericalKernel::Sphere_3 S_2 = 
	this->m_boundary.template get_supporting_sphere<TempSphericalKernel>(h->opposite()->face());
    
      //if centers of spheres are on both sides of the plane containing the intersection circle, it is false.
      if((C.center() - S_1.center()) * (C.center() - S_2.center()) < 0)
	return false;
      else
	return S_1.squared_radius() < S_2.squared_radius();
    }

    template <class UnionOfBallsBoundary3, class SphericalKernel3, class LinearIntervalKernel3> 
    typename T_Union_of_balls_boundary_area_face_3<UnionOfBallsBoundary3, SphericalKernel3, LinearIntervalKernel3>::FT
    T_Union_of_balls_boundary_area_face_3<UnionOfBallsBoundary3, SphericalKernel3, LinearIntervalKernel3>::  
    get_sum_of_angles_of_halfedges_of_face(Halfedge_handle h)const
    {
      FT angles = 0;

      if(h->is_full_circle())
	return angles;

      Halfedge_handle end_face = this->get_next_halfedge(h);
    
      //external angle between h(i) and h(i+1) is the angle between tangents on shared vertex
      h = end_face;
      do
	{
	  if(h->is_degenerated_full_circle())
	    {
	      h = this->get_next_halfedge(h);
	      angles += this->multiply_by_pi(1);
	    }
	  else
	    {
	      Vector_3 t = this->get_tangent(h, h->vertex());
	      h = this->get_next_halfedge(h);
	      Vector_3 u = this->get_tangent(h, h->opposite()->vertex());
	      FT angle = this->get_angle_modulo_pi(t, u);

	      angles += angle;
	    }
	
	}
      while(h != end_face);

      return angles;
    }

    template <class UnionOfBallsBoundary3, class SphericalKernel3, class LinearIntervalKernel3> 
    typename T_Union_of_balls_boundary_area_face_3<UnionOfBallsBoundary3, SphericalKernel3, LinearIntervalKernel3>::FT
    T_Union_of_balls_boundary_area_face_3<UnionOfBallsBoundary3, SphericalKernel3, LinearIntervalKernel3>::  
    get_sum_of_integrated_geodesic_curvatures_of_face(Halfedge_handle h)const
    {
      FT geodesic_curvatures = 0;

      Halfedge_handle end_face = this->get_next_halfedge(h);
      h = end_face;
      if(h->is_degenerated())
	return this->get_geodesic_curvature(h);
      do
	{
	  typename SphericalKernel3::Circle_3 
	    C = this->m_boundary.template get_supporting_circle<SphericalKernel3>(h);
	  FT arc_length;
	  if(h->is_full_circle() || h->is_degenerated_full_circle())
	    arc_length = 
	      this->multiply_by_pi(2) * 
	      CGAL::sqrt(this->m_ft_converter(C.squared_radius()));
	  else
	    {
	      arc_length = 
		this->get_circular_arc_angle(h,  this->m_point_converter(C.center())) *
		CGAL::sqrt(this->m_ft_converter(C.squared_radius()));
	    }

	  geodesic_curvatures += arc_length * this->get_geodesic_curvature(h);
	    
	  h = this->get_next_halfedge(h);
	}
      while(h != end_face);

      return geodesic_curvatures;
    }

    template <class UnionOfBallsBoundary3, class SphericalKernel3, class LinearIntervalKernel3> 
    typename T_Union_of_balls_boundary_area_face_3<UnionOfBallsBoundary3, SphericalKernel3, LinearIntervalKernel3>::FT
    T_Union_of_balls_boundary_area_face_3<UnionOfBallsBoundary3, SphericalKernel3, LinearIntervalKernel3>::  
    get_area_of_simply_connected_face(Face_handle face, Halfedge_handle h, bool is_hole)const
    {
      assert(h->face() == face);
 
      FT sum_of_angles = this->get_sum_of_angles_of_halfedges_of_face(h);
      if(is_hole)
	sum_of_angles *= -1;
 
      FT sum_of_geodesic_curvatures = 
	this->get_sum_of_integrated_geodesic_curvatures_of_face(h);
      if(is_hole)
	sum_of_geodesic_curvatures *= -1;       
   
      FT squared_radius_of_sphere = this->m_ft_converter
	(this->m_boundary.template get_supporting_sphere<SphericalKernel3>(face).squared_radius());

      CGAL::Uncertain<bool> b = (this->multiply_by_pi(2) >= sum_of_angles + sum_of_geodesic_curvatures);
      assert((b.inf() != b.sup()) || b);
      return squared_radius_of_sphere * 
	(this->multiply_by_pi(2) - sum_of_angles - sum_of_geodesic_curvatures);
    }

  }//end namespace GT

}//end namespace SBL

#endif
