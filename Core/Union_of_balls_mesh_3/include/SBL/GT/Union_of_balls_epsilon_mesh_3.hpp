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
#ifndef _SBL_GT_UNION_OF_BALLS_EPSILON_MESH_3_HPP_
#define _SBL_GT_UNION_OF_BALLS_EPSILON_MESH_3_HPP_

/** \file Union_of_balls_epsilon_mesh_3.hpp
   \brief Construction of the mesh of the union of 3D balls such that any point at the surface of the union of balls has a point of the mesh in its epsilon-neighborhood.
   \author Frederic Cazals and Tom Dreyfus
   \details 
   <b>Namespace</b>: GT\n

   <b>Dependency level</b>: 1\n
 
   <b>Dependency list</b> :

   \li SBL/GT/Union_of_balls_boundary_3_side.hpp

   \li SBL/GT/Union_of_balls_boundary_3_data_structures.hpp

   \li SBL/CADS/Union_find.hpp
 
   <b>External Dependency list</b> : None\n
*/

#ifndef _STL_ASSERT_H_
#define _STL_ASSERT_H_
#include <assert.h>
#endif

#ifndef _STL_VECTOR_
#define _STL_VECTOR_
#include <vector>
#endif

#ifndef _STL_CMATH_
#define _STL_CMATH_
#include <cmath> 
#endif

#ifndef _SBL_GT_UNION_OF_BALLS_BOUNDARY_3_SIDE_HPP_
#include <SBL/GT/Union_of_balls_boundary_3_side.hpp>
#endif

#ifndef _CGAL_ALGEBRAIC_KERNEL_FOR_SPHERES_2_3_H_
#define _CGAL_ALGEBRAIC_KERNEL_FOR_SPHERES_2_3_H_
#include <CGAL/Algebraic_kernel_for_spheres_2_3.h>
#endif

#ifndef _CGAL_SPHERICAL_KERNEL_3_H_
#define _CGAL_SPHERICAL_KERNEL_3_H_
#include <CGAL/Spherical_kernel_3.h>
#endif

#ifndef _CGAL_MESH_TRIANGULATION_3_H_
#define _CGAL_MESH_TRIANGULATION_3_H_
#include <CGAL/Mesh_triangulation_3.h>
#endif

#ifndef _CGAL_MESH_COMPLEX_3_IN_TRIANGULATION_3_H_
#define _CGAL_MESH_COMPLEX_3_IN_TRIANGULATION_3_H_
#include <CGAL/Mesh_complex_3_in_triangulation_3.h>
#endif

#ifndef _CGAL_MESH_CRITERIA_3_H_
#define _CGAL_MESH_CRITIRIA_3_H_
#include <CGAL/Mesh_criteria_3.h>
#endif

#ifndef _CGAL_IMPLICIT_MESH_DOMAIN_3_H_
#define _CGAL_IMPLICIT_MESH_DOMAIN_3_H_
// Change following the Implicit_mesh_domain_3 deprecation/deprecated
//#include <CGAL/Implicit_mesh_domain_3.h>
#include <CGAL/Labeled_mesh_domain_3.h>
#endif

#ifndef _CGAL_MESH_DOMAIN_WITH_POLYLINE_FEATURES_3_H_
#define _CGAL_MESH_DOMAIN_WITH_POLYLINE_FEATURES_3_H_
#include <CGAL/Mesh_domain_with_polyline_features_3.h>
#endif

#ifndef _CGAL_MAKE_MESH_3_H_
#define _CGAL_MAKE_MESH_3_H_
#include <CGAL/make_mesh_3.h>
#endif

#ifndef _CGAL_MIN_SPHERE_OF_SPHERES_D_H_
#define _CGAL_MIN_SPHERE_OF_SPHERES_D_H_
#include <CGAL/Min_sphere_of_spheres_d.h>  
#endif  


namespace SBL
{ 

  namespace GT
  { 

    //List of classes 
    template <class UnionOfBallsBoundary3, bool EXTERIOR_TAG>  class T_Union_of_balls_epsilon_mesh_3;   

    
    /**
       \sbl_add_package_main_class{Union_of_balls_mesh_3, T_Union_of_balls_epsilon_mesh_3,
       Construction of the mesh of the union of 3D balls such that any point at the surface of the union of balls has a point of the mesh in its epsilon-neighborhood.,
       \details ...
       }
     
    */
    template <class UnionOfBallsBoundary3, bool EXTERIOR_TAG = false>  
    class T_Union_of_balls_epsilon_mesh_3
    {

      //! \name Public Types
      //! @{
      
    public:

      typedef T_Union_of_balls_epsilon_mesh_3<UnionOfBallsBoundary3,
					      EXTERIOR_TAG>           Self;
            
      typedef typename UnionOfBallsBoundary3::Traits                  GeometricKernel;

      typedef GeometricKernel                                         K;
            
      typedef typename UnionOfBallsBoundary3::Weighted_alpha_complex_3 Alpha_complex;

      //! Number type used for representing coordinates of 3D balls and points.
      typedef typename GeometricKernel::FT                            FT;

      typedef typename GeometricKernel::Vector_3                      Vector_3;

      typedef typename GeometricKernel::Sphere_3                      Sphere_3;

      //! Representation of a 3D point.
      typedef typename GeometricKernel::Point_3                       Point_3;

      typedef typename std::vector<FT>                                FT_vector;

      typedef GT::T_Union_of_balls_boundary_3_side
      <Alpha_complex, EXTERIOR_TAG>                                   Union_of_balls_boundary_3_side;


      typedef CGAL::Min_sphere_of_spheres_d_traits_3<GeometricKernel, 
						     double>          MinSphereTraits;

      typedef CGAL::Min_sphere_of_spheres_d<MinSphereTraits>          Min_sphere;  
      // Change following the Implicit_mesh_domain_3 deprecation/deprecated
      // Nb: function call should be Mesh_domain domain =    Mesh_domain::create_implicit_mesh_domain(my_function,  Sphere_3(CGAL::ORIGIN, 2.));
      // typedef CGAL::Implicit_mesh_domain_3<Union_of_balls_boundary_3_side, GeometricKernel>               Implicit_mesh_domain;
      typedef CGAL::Labeled_mesh_domain_3<GeometricKernel>                                                   Implicit_mesh_domain; 
      typedef CGAL::Mesh_domain_with_polyline_features_3<Implicit_mesh_domain>                               Mesh_domain;

      typedef typename CGAL::Mesh_triangulation_3
      <Mesh_domain, GeometricKernel>::type                            Mesh_triangulation;

      typedef CGAL::Mesh_complex_3_in_triangulation_3
      <Mesh_triangulation, typename Mesh_domain::Corner_index,
       typename Mesh_domain::Curve_segment_index>                     C3t3;

      typedef CGAL::Mesh_criteria_3<Mesh_triangulation>               Mesh_criteria;

      class Unit_sphere_side
      {
      public:
	inline FT operator()(const Point_3& p)const
	{
	  return p.x()*p.x() + p.y()*p.y() + p.z()*p.z() - 1;
	}
      };

      // Change following the Implicit_mesh_domain_3 deprecation/deprecated
      // Nb: function call should be Mesh_domain domain =    Mesh_domain::create_implicit_mesh_domain(my_function,  Sphere_3(CGAL::ORIGIN, 2.));
      // typedef CGAL::Implicit_mesh_domain_3<Unit_sphere_side, GeometricKernel>                             Mesh_domain_unit_sphere;
      typedef CGAL::Labeled_mesh_domain_3<GeometricKernel>                                                   Mesh_domain_unit_sphere;
      typedef typename CGAL::Mesh_triangulation_3<Mesh_domain_unit_sphere, GeometricKernel>::type            Mesh_triangulation_unit_sphere;

      typedef CGAL::Mesh_complex_3_in_triangulation_3
      <Mesh_triangulation_unit_sphere>                                C3t3_unit_sphere;

      typedef CGAL::Mesh_criteria_3<Mesh_triangulation_unit_sphere>   Mesh_criteria_unit_sphere;

      typedef CGAL::Algebraic_kernel_for_spheres_2_3<double>          AK;

      typedef CGAL::Spherical_kernel_3
      <CGAL::Simple_cartesian<double>, AK >                           Spherical_kernel;

      typedef typename Spherical_kernel::Circular_arc_3               Circular_arc_3;
  
      //! @}
      //! \name Attributes
      //! @{
  
    public:

      unsigned m_minimal_number_of_points_on_arcs;
  
      //! @}
      //! \name Constructors
      //! @{
  
    public:

      inline T_Union_of_balls_epsilon_mesh_3(void);
  
      //! @}
      //! \name Parameters
      //! @{
  
    public:

      inline void set_minimal_number_of_points_on_arcs(unsigned n);

      //! @}
      //! \name Functor
      //! @{

    public:

      template <class OutputIterator>
      inline OutputIterator operator()(UnionOfBallsBoundary3& boundary, const FT& epsilon,
				       OutputIterator out)const;

    private:

      template <class OutputIterator>
      inline OutputIterator mesh_unit_sphere(const FT& epsilon, OutputIterator out)const;

      //! \brief Translates each input point on the boundary of the sphere of v and check that it is in the Voronoi cell dual of v.
      //! \details More precisely, a point on the boundary of v is in
      //! its Voronoi region iff it is on the boundary of the union of
      //! all balls. Note that the translation is done by translating
      //! the center of the unit sphere and by dilatation w.r.t the
      //! radius of v.
      template <class InputIterator, class OutputIterator>
      inline OutputIterator add_sampling_of_sphere(InputIterator begin, InputIterator end, 
						   const typename UnionOfBallsBoundary3::Weighted_alpha_complex_3& alpha_complex, 
						   typename UnionOfBallsBoundary3::Weighted_alpha_complex_3::Vertex_handle v,
						   OutputIterator out)const;

      inline void add_features_to_domain(UnionOfBallsBoundary3& boundary, const FT& epsilon, 
					 Mesh_domain& domain)const;
  
      template <class OutputIterator>
      inline  OutputIterator add_circular_1_feature(const Circular_arc_3& C,
						    const FT& epsilon, OutputIterator out)const;
  
      template <class OutputIterator>
      inline  OutputIterator add_full_circle(UnionOfBallsBoundary3& boundary, 
					     typename UnionOfBallsBoundary3::Halfedge_handle h,
					     const FT& epsilon, OutputIterator out)const;
  
      template <class OutputIterator>
      inline  OutputIterator add_circular_arc(UnionOfBallsBoundary3& boundary, 
					      typename UnionOfBallsBoundary3::Halfedge_handle h,
					      const FT& epsilon, OutputIterator out)const;

      //! @}

    };//end T_Union_of_balls_epsilon_mesh_3

    //Implementation

    template <class UnionOfBallsBoundary3, bool EXTERIOR_TAG>
    T_Union_of_balls_epsilon_mesh_3<UnionOfBallsBoundary3, EXTERIOR_TAG>::
    T_Union_of_balls_epsilon_mesh_3(void)
      : m_minimal_number_of_points_on_arcs(10)
    {
    }

    template <class UnionOfBallsBoundary3, bool EXTERIOR_TAG>
    void
    T_Union_of_balls_epsilon_mesh_3<UnionOfBallsBoundary3, EXTERIOR_TAG>::
    set_minimal_number_of_points_on_arcs(unsigned n)
    {
      this->m_minimal_number_of_points_on_arcs = n;
    }

    template <class UnionOfBallsBoundary3, bool EXTERIOR_TAG>
    template <class OutputIterator>
    OutputIterator
    T_Union_of_balls_epsilon_mesh_3<UnionOfBallsBoundary3, EXTERIOR_TAG>::
    mesh_unit_sphere(const FT& epsilon, OutputIterator out)const
    {
      Unit_sphere_side side;
      Sphere_3 S(Point_3(0, 0, 0), 1);
      // Change following the Implicit_mesh_domain_3 deprecation/deprecated
      // Mesh_domain_unit_sphere domain(side, S);
      Mesh_domain_unit_sphere domain = Mesh_domain_unit_sphere::create_implicit_mesh_domain(side, S);
    
      //facet size is the radius of the surface Delaunay ball of a facet:
      //in the worst case, the facet is on a planar surface patch
      //containing the center of the surface Delaunay ball. It follows
      //that the size of the edges of the facet is at most twice the
      //radius of the surface Delaunay ball. Then we set the radius to epsilon.
      Mesh_criteria_unit_sphere criteria(CGAL::parameters::facet_size = epsilon);
      C3t3_unit_sphere c3t3 = CGAL::make_mesh_3<C3t3_unit_sphere>(domain, criteria, 
								  CGAL::parameters::no_lloyd(), 
								  CGAL::parameters::no_odt(), 
								  CGAL::parameters::no_perturb(), 
								  CGAL::parameters::no_exude());
      for(typename C3t3_unit_sphere::Triangulation::Finite_vertices_iterator
	    it = c3t3.triangulation().finite_vertices_begin(); 
	  it != c3t3.triangulation().finite_vertices_end(); it++)
	{
	  *out = it->point().point();
	  out++;
	}

      return out;
    }

    //! \todo Do a version using the boundary: for each face, find the points on the right side of the oriented planes of the bounding circular arcs.
    template <class UnionOfBallsBoundary3, bool EXTERIOR_TAG>
    template <class InputIterator, class OutputIterator>
    OutputIterator
    T_Union_of_balls_epsilon_mesh_3<UnionOfBallsBoundary3, EXTERIOR_TAG>::
    add_sampling_of_sphere(InputIterator begin, InputIterator end, 
			   const typename UnionOfBallsBoundary3::Weighted_alpha_complex_3& alpha_complex, 
			   typename UnionOfBallsBoundary3::Weighted_alpha_complex_3::Vertex_handle v,
			   OutputIterator out)const
    {
      // unsigned n = 0;
      // unsigned accepted = 0;
      double r = CGAL::sqrt(CGAL::to_double((v->point().weight() + alpha_complex.get_alpha())));
      for(InputIterator it = begin; it != end; it++)
	{
	  // n++;
	  Point_3 p(v->point().point().x() + it->x()*r, v->point().point().y() + it->y()*r, v->point().point().z() + it->z()*r);
	  if(v == alpha_complex.nearest_power_vertex(p, v->cell()))
	    {
	      *out = typename OutputIterator::container_type::value_type
		(CGAL::to_double(p.x()), CGAL::to_double(p.y()), CGAL::to_double(p.z()));
	      out++;
	      // accepted++;
	    }
	}
      return out;
    }

    template <class UnionOfBallsBoundary3, bool EXTERIOR_TAG>
    void
    T_Union_of_balls_epsilon_mesh_3<UnionOfBallsBoundary3, EXTERIOR_TAG>::
    add_features_to_domain(UnionOfBallsBoundary3& boundary, const FT& epsilon, Mesh_domain& domain)const
    {
      typedef std::vector<Point_3> Polyline;
      std::vector<Polyline> polylines;
      std::set<typename UnionOfBallsBoundary3::Halfedge_handle> visited_edges;
      int nb = 0;
      for(typename UnionOfBallsBoundary3::Halfedge_iterator 
	    it = boundary.halfedges_begin(); it != boundary.halfedges_end(); it++)
	{
	  if(it->is_degenerated())
	    continue;

	  if(visited_edges.find(it->opposite()) != visited_edges.end())
	    continue;

	  visited_edges.insert(it);

	  polylines.push_back(Polyline());
	  if(it->is_full_circle())
	    this->add_full_circle(boundary, it, epsilon, std::back_inserter(polylines.back()));
	  else
	    this->add_circular_arc(boundary, it, epsilon, std::back_inserter(polylines.back()));
	  nb += polylines.back().size();
	}
      domain.add_features(polylines.begin(), polylines.end());
    }

    template <class UnionOfBallsBoundary3, bool EXTERIOR_TAG>
    template <class OutputIterator>
    OutputIterator
    T_Union_of_balls_epsilon_mesh_3<UnionOfBallsBoundary3, EXTERIOR_TAG>::
    add_circular_1_feature(const Circular_arc_3& C, const FT& epsilon, OutputIterator out)const
    {
      Point_3 s(CGAL::to_double(C.source().x()), CGAL::to_double(C.source().y()), CGAL::to_double(C.source().z()));
      Point_3 t(CGAL::to_double(C.target().x()), CGAL::to_double(C.target().y()), CGAL::to_double(C.target().z()));
      Point_3 c(CGAL::to_double(C.center().x()), CGAL::to_double(C.center().y()), CGAL::to_double(C.center().z()));

      //angle between the two vectors defining the circular arc
      double cosine = (s.x() - c.x())*(t.x() - c.x()) + (s.y() - c.y())*(t.y() - c.y()) + (s.z() - c.z())*(t.z() - c.z());
      cosine /= CGAL::to_double(C.supporting_circle().squared_radius());
      //Here I have to determine when angle is larger or lower than PI
      assert(false);
      double angle = std::acos(cosine);

      //number of points to generate on the circular arc
      double
	n = CGAL::sqrt(CGAL::to_double(C.supporting_circle().squared_radius()))*angle / 
	CGAL::to_double(2*epsilon);
      if(n < this->m_minimal_number_of_points_on_arcs)
	n = this->m_minimal_number_of_points_on_arcs;

      //Vector normal to the plane containing the circular arc
      Vector_3 V(CGAL::to_double(C.supporting_plane().a()),
		 CGAL::to_double(C.supporting_plane().b()),
		 CGAL::to_double(C.supporting_plane().c()));
      V = V / CGAL::sqrt(CGAL::to_double(V.squared_length()));
      double new_cos = std::cos(1./n*angle);
      double new_sin = std::sin(1./n*angle);

      //Rotation matrix on the circular arc
      double a00 = V.x()*V.x() + new_cos*(1 - V.x()*V.x());
      double a01 = V.x()*V.y()*(1 - new_cos) - V.z()*new_sin;
      double a02 = V.x()*V.z()*(1 - new_cos) + V.y()*new_sin;
      double a10 = V.x()*V.y()*(1 - new_cos) + V.z()*new_sin;
      double a11 = V.y()*V.y() + new_cos*(1 - V.y()*V.y());
      double a12 = V.y()*V.z()*(1 - new_cos) - V.x()*new_sin;
      double a20 = V.x()*V.z()*(1 - new_cos) - V.y()*new_sin;
      double a21 = V.y()*V.z()*(1 - new_cos) + V.x()*new_sin;
      double a22 = V.z()*V.z() + new_cos*(1 - V.z()*V.z());
      CGAL::Aff_transformation_3<K> 
	R(a00, a01, a02, a10, a11, a12, a20, a21, a22);

      //generate n points using the rotation matrix of the circular arc,
      //from the source to the target
      Point_3 p = s;
      for(unsigned i = 0; i < n; i++)
	{
	  *out = p;
	  out++;
	  p = R(p);
	}
      *out = t;
      out++;
      return out;
    }

    template <class UnionOfBallsBoundary3, bool EXTERIOR_TAG>
    template <class OutputIterator>
    OutputIterator
    T_Union_of_balls_epsilon_mesh_3<UnionOfBallsBoundary3, EXTERIOR_TAG>::
    add_circular_arc(UnionOfBallsBoundary3& boundary, 
		     typename UnionOfBallsBoundary3::Halfedge_handle h, 
		     const FT& epsilon, OutputIterator out)const
    {
      return this->add_circular_1_feature(boundary.template get_circular_arc<Spherical_kernel>(h),
					  epsilon, out);
    }

    template <class UnionOfBallsBoundary3, bool EXTERIOR_TAG>
    template <class OutputIterator>
    OutputIterator
    T_Union_of_balls_epsilon_mesh_3<UnionOfBallsBoundary3, EXTERIOR_TAG>::
    add_full_circle(UnionOfBallsBoundary3& boundary, 
		    typename UnionOfBallsBoundary3::Halfedge_handle h, 
		    const FT& epsilon, OutputIterator out)const
    {
      return this->add_circular_1_feature(Circular_arc_3(boundary.template get_supporting_circle<Spherical_kernel>(h)),
					  epsilon, out);
    }

    template <class UnionOfBallsBoundary3, bool EXTERIOR_TAG>
    template <class OutputIterator>
    OutputIterator
    T_Union_of_balls_epsilon_mesh_3<UnionOfBallsBoundary3, EXTERIOR_TAG>::
    operator()(UnionOfBallsBoundary3& boundary, const FT& epsilon, OutputIterator out)const
    {
      // //add features to output
      // std::set<typename UnionOfBallsBoundary3::Halfedge_handle> visited_edges;
      // for(typename UnionOfBallsBoundary3::Halfedge_iterator 
      // 	  it = boundary.halfedges_begin(); it != boundary.halfedges_end(); it++)
      //   {
      // 	if(it->is_degenerated())
      // 	  continue;

      // 	if(visited_edges.find(it->opposite()) != visited_edges.end())
      // 	  continue;

      // 	visited_edges.insert(it);

      // 	if(it->is_full_circle())
      // 	  out = this->add_full_circle(boundary, it, epsilon, out);
      // 	else
      // 	  out = this->add_circular_arc(boundary, it, epsilon, out);
      //   }

      //since we use the unit sphere for creating the epsilon sampling,
      //we need to use a custom epsilon for ensuring the epsilon-sampling
      FT largest_radius = 0;
      for(typename UnionOfBallsBoundary3::Weighted_alpha_complex_3::Finite_vertices_iterator
	    it = boundary.get_alpha_complex().finite_vertices_begin(); 
	  it != boundary.get_alpha_complex().finite_vertices_end(); it++)
	if(it->point().weight() + boundary.get_alpha_complex().get_alpha() > largest_radius)
	  largest_radius = it->point().weight() + boundary.get_alpha_complex().get_alpha();

      std::vector<Point_3> unit_sphere_sampling;
      FT unit_epsilon = epsilon/CGAL::sqrt(CGAL::to_double(largest_radius));
      this->mesh_unit_sphere(unit_epsilon, std::back_inserter(unit_sphere_sampling));

      for(typename UnionOfBallsBoundary3::Weighted_alpha_complex_3::Finite_vertices_iterator
	    it = boundary.get_alpha_complex().finite_vertices_begin(); 
	  it != boundary.get_alpha_complex().finite_vertices_end(); it++)
	if(boundary.get_alpha_complex().classify(it) != UnionOfBallsBoundary3::Weighted_alpha_complex_3::INTERIOR &&
	   boundary.get_alpha_complex().classify(it) != UnionOfBallsBoundary3::Weighted_alpha_complex_3::EXTERIOR)
	  {
	    out = this->add_sampling_of_sphere(unit_sphere_sampling.begin(), unit_sphere_sampling.end(), 
					       boundary.get_alpha_complex(), it, out);
	  }
    
      return out;
    }

  }//end namespace GT

}//end namespace SBL

#endif
