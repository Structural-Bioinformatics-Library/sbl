#ifndef _SBL_GT_UNION_OF_BALLS_EPSILON_MESH_3_HPP_
#define _SBL_GT_UNION_OF_BALLS_EPSILON_MESH_3_HPP_

/** \file Union_of_balls_epsilon_mesh_3.hpp
   \brief Construction of the mesh of the union of 3D balls such that any point at the surface of the union of balls has a point of the mesh in its epsilon-neighborhood.
   \author Tom Dreyfus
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

#ifndef _SBL_GT_UNION_OF_BALLS_VOLUME_3_DETERMINANT_TWO_ROOTS_HPP_
#include <SBL/GT/Union_of_balls_volume_3_determinant_two_roots.hpp>
#endif

#ifndef _SBL_GT_UNION_OF_BALLS_BOUNDARY_3_SIDE_HPP_
#include <SBL/GT/Union_of_balls_boundary_3_side.hpp>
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
#include <CGAL/Implicit_mesh_domain_3.h> 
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
       \addPackageComponent{Union_of_balls_mesh_3,
     
       \class T_Union_of_balls_epsilon_mesh_3
     
       \brief Construction of the mesh of the union of 3D balls such that any point at the surface of the union of balls has a point of the mesh in its epsilon-neighborhood.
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

      typedef typename GeometricKernel::FT                            FT;

      typedef typename GeometricKernel::Vector_3                      Vector_3;

      typedef typename GeometricKernel::Sphere_3                      Sphere_3;

      typedef typename GeometricKernel::Point_3                       Point_3;

      typedef typename std::vector<FT>                                FT_vector;

      typedef GT::T_Union_of_balls_boundary_3_side
      <Alpha_complex, EXTERIOR_TAG>                                   Union_of_balls_boundary_3_side;


      typedef CGAL::Min_sphere_of_spheres_d_traits_3<GeometricKernel, 
						     double>          MinSphereTraits;

      typedef CGAL::Min_sphere_of_spheres_d<MinSphereTraits>          Min_sphere;  

      typedef CGAL::Implicit_mesh_domain_3
      <Union_of_balls_boundary_3_side, GeometricKernel>               Implicit_mesh_domain;

      typedef CGAL::Mesh_domain_with_polyline_features_3
      <Implicit_mesh_domain>                                          Mesh_domain;

      typedef typename CGAL::Mesh_triangulation_3
      <Mesh_domain, GeometricKernel>::type                            Mesh_triangulation;

      typedef CGAL::Mesh_complex_3_in_triangulation_3
      <Mesh_triangulation, typename Mesh_domain::Corner_index,
       typename Mesh_domain::Curve_segment_index>                     C3t3;

      typedef CGAL::Mesh_criteria_3<Mesh_triangulation>               Mesh_criteria;

      struct Unit_sphere_side
      {
	inline CGAL::Sign operator()(const Point_3& p)const
	{
	  return CGAL::sign(p.x()*p.x() + p.y()*p.y() + p.z()*p.z() - 1);
	}
      };

      typedef CGAL::Implicit_mesh_domain_3
      <Unit_sphere_side, GeometricKernel>                             Mesh_domain_unit_sphere;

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

      inline C3t3 operator()(UnionOfBallsBoundary3& boundary, const FT& epsilon)const;

      template <class OutputIterator>
      inline OutputIterator operator()(UnionOfBallsBoundary3& boundary, const FT& epsilon,
				       OutputIterator out)const;

    private:

      template <class OutputIterator>
      inline OutputIterator mesh_unit_sphere(const FT& epsilon, OutputIterator out)const;

      inline void add_features_to_domain(UnionOfBallsBoundary3& boundary, const FT& epsilon, 
					 Mesh_domain& domain)const;
  
      template <class OutputIterator>
      inline  OutputIterator add_circular_1_feature(UnionOfBallsBoundary3& boundary, typename UnionOfBallsBoundary3::Halfedge_handle h,
						    const FT& epsilon, OutputIterator out)const;
  
      template <class OutputIterator>
      inline  OutputIterator add_full_circle(UnionOfBallsBoundary3& boundary, 
					     typename UnionOfBallsBoundary3::Halfedge_handle h,
					     const FT& epsilon, OutputIterator out)const;
  
      template <class OutputIterator>
      inline  OutputIterator add_circular_arc(UnionOfBallsBoundary3& boundary, 
					      typename UnionOfBallsBoundary3::Halfedge_handle h,
					      const FT& epsilon, OutputIterator out)const;

      inline CGAL::Sign is_largest_part_of_circle(UnionOfBallsBoundary3& boundary, 
						  typename UnionOfBallsBoundary3::Halfedge_handle h)const;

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
  
      Mesh_domain_unit_sphere domain(side, S);
    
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
	  *out = typename OutputIterator::container_type::value_type
	    (CGAL::to_double(it->point().point().x()),
	     CGAL::to_double(it->point().point().y()),
	     CGAL::to_double(it->point().point().z()));
	  out++;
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
    add_circular_1_feature(UnionOfBallsBoundary3& boundary, typename UnionOfBallsBoundary3::Halfedge_handle h, 
			   const FT& epsilon, OutputIterator out)const
    {
      Circular_arc_3 C = boundary.template get_circular_arc<Spherical_kernel>(h);
      Point_3 s(CGAL::to_double(C.source().x()), CGAL::to_double(C.source().y()), CGAL::to_double(C.source().z()));
      Point_3 t(CGAL::to_double(C.target().x()), CGAL::to_double(C.target().y()), CGAL::to_double(C.target().z()));
      Point_3 c(CGAL::to_double(C.center().x()), CGAL::to_double(C.center().y()), CGAL::to_double(C.center().z()));

      //angle between the two vectors defining the circular arc
      double cosine = (s.x() - c.x())*(t.x() - c.x()) + (s.y() - c.y())*(t.y() - c.y()) + (s.z() - c.z())*(t.z() - c.z());
      cosine /= CGAL::to_double(C.supporting_circle().squared_radius());
      double angle = std::acos(cosine);

      if(h->is_full_circle() || h->is_degenerated_full_circle())
	angle = 2*CGAL_PI;
      
      bool is_largest = (this->is_largest_part_of_circle(boundary, h) == CGAL::NEGATIVE);
      if(is_largest == (angle < CGAL_PI))
	angle = 2*CGAL_PI - angle;
      
      if(angle == 0)
	return;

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
      double new_cos = std::cos(1/n*angle);
      double new_sin = std::sin(1/n*angle);

      //Rotation matrix on the circular arc
      CGAL::Aff_transformation_3<K> 
	R(V.x()*V.x() + new_cos*(1 - V.x()*V.x()), 
	  V.x()*V.y()*(1 - new_cos) - V.z()*new_sin,
	  V.x()*V.z()*(1 - new_cos) - V.y()*new_sin,
	  0.,
	  V.x()*V.y()*(1 - new_cos) - V.z()*new_sin,
	  V.y()*V.y() + new_cos*(1 - V.y()*V.y()), 
	  V.y()*V.z()*(1 - new_cos) - V.x()*new_sin,
	  0.,
	  V.x()*V.z()*(1 - new_cos) - V.y()*new_sin,
	  V.y()*V.z()*(1 - new_cos) - V.x()*new_sin,
	  V.z()*V.z() + new_cos*(1 - V.z()*V.z()), 
	  0.);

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
    CGAL::Sign
    T_Union_of_balls_epsilon_mesh_3<UnionOfBallsBoundary3, EXTERIOR_TAG>::
    is_largest_part_of_circle(UnionOfBallsBoundary3& boundary, typename UnionOfBallsBoundary3::Halfedge_handle h)const
    {
	Circular_arc_3 C = boundary.template get_circular_arc<Spherical_kernel>(h);
	Sphere_3 S_1 = boundary.template get_supporting_sphere<Spherical_kernel>(h->face());
	Sphere_3 S_2 = boundary.template get_supporting_sphere<Spherical_kernel>(h->opposite()->face());

	Root_of_2 xs = C.source().x() - C.center().x();
	Root_of_2 ys = C.source().y() - C.center().y();
	Root_of_2 zs = C.source().z() - C.center().z();
	Root_of_2 xt = C.target().x() - C.center().x();
	Root_of_2 yt = C.target().y() - C.center().y();
	Root_of_2 zt = C.target().z() - C.center().z();
	typename Spherical_kernel::FT xa = S_2.center().x() - S_1.center().x();
	typename Spherical_kernel::FT ya = S_2.center().y() - S_1.center().y();
	typename Spherical_kernel::FT za = S_2.center().z() - S_1.center().z();

	return SBL::GT::Union_of_balls_volume_3_determinant_two_roots()(xs, xt, xa, 
									ys, yt, ya,
									zs, zt, za);
    }

    template <class UnionOfBallsBoundary3, bool EXTERIOR_TAG>
    template <class OutputIterator>
    OutputIterator
    T_Union_of_balls_epsilon_mesh_3<UnionOfBallsBoundary3, EXTERIOR_TAG>::
    add_circular_arc(UnionOfBallsBoundary3& boundary, 
		     typename UnionOfBallsBoundary3::Halfedge_handle h, 
		     const FT& epsilon, OutputIterator out)const
    {
      return this->add_circular_1_feature(boundary, h, epsilon, out);
    }

    template <class UnionOfBallsBoundary3, bool EXTERIOR_TAG>
    template <class OutputIterator>
    OutputIterator
    T_Union_of_balls_epsilon_mesh_3<UnionOfBallsBoundary3, EXTERIOR_TAG>::
    add_full_circle(UnionOfBallsBoundary3& boundary, 
		    typename UnionOfBallsBoundary3::Halfedge_handle h, 
		    const FT& epsilon, OutputIterator out)const
    {
      return this->add_circular_1_feature(boundary, h, epsilon, out);
    }

    template <class UnionOfBallsBoundary3, bool EXTERIOR_TAG>
    typename T_Union_of_balls_epsilon_mesh_3<UnionOfBallsBoundary3, EXTERIOR_TAG>::C3t3
    T_Union_of_balls_epsilon_mesh_3<UnionOfBallsBoundary3, EXTERIOR_TAG>::
    operator()(UnionOfBallsBoundary3& boundary, const FT& epsilon)const
    {
      assert(boundary.size_of_faces() > 0);

      //Construct the smallest sphere containing all the balls
      Min_sphere min_sphere;
      for(typename Alpha_complex::Finite_vertices_iterator
	    it = boundary.get_alpha_complex().finite_vertices_begin();
	  it != boundary.get_alpha_complex().finite_vertices_end(); it++)
	min_sphere.insert(std::make_pair(it->point().point(),
					 CGAL::sqrt(it->point().weight())));

      //Construct the bounding sphere of the domain using center of min_sphere
      typename Min_sphere::Cartesian_const_iterator x = min_sphere.center_cartesian_begin();
      typename Min_sphere::Cartesian_const_iterator y = x; y++;
      typename Min_sphere::Cartesian_const_iterator z = y; z++;
      Point_3 center(*x, *y, *z);

      Union_of_balls_boundary_3_side side(boundary.get_alpha_complex());
      bool is_center_inside = (side(center) < 0);
      //If the center lies inside the boundary, take it. Otherwise, take
      //any ball of the boundary and take as radius the diameter of the
      //smallest sphere containing all the balls.
      Sphere_3 S(is_center_inside ? 
		 center : 
		 boundary.get_alpha_complex().finite_vertices_begin()->point().point(),
		 (is_center_inside ? 1 : 4)  * min_sphere.radius()*min_sphere.radius());
  
      Mesh_domain domain(side, S);
    
      //facet size is the radius of the surface Delaunay ball of a facet:
      //in the worst case, the facet is on a planar surface patch
      //containing the center of the surface Delaunay ball. It follows
      //that the size of the edges of the facet is at most twice the
      //radius of the surface Delaunay ball. Then we set the radius to epsilon.
      Mesh_criteria criteria(CGAL::parameters::facet_size = epsilon);
      return CGAL::make_mesh_3<C3t3>(domain, criteria, 
				     CGAL::parameters::no_lloyd(), 
				     CGAL::parameters::no_odt(), 
				     CGAL::parameters::no_perturb(), 
				     CGAL::parameters::no_exude());
    
    }

    template <class UnionOfBallsBoundary3, bool EXTERIOR_TAG>
    template <class OutputIterator>
    OutputIterator
    T_Union_of_balls_epsilon_mesh_3<UnionOfBallsBoundary3, EXTERIOR_TAG>::
    operator()(UnionOfBallsBoundary3& boundary, const FT& epsilon, OutputIterator out)const
    {
      //since we use the unit sphere for creating the epsilon sampling, we need 
      FT largest_radius = 0;
      for(typename UnionOfBallsBoundary3::Weighted_alpha_complex_3::Finite_vertices_iterator
	    it = boundary.get_alpha_complex().finite_vertices_begin(); 
	  it != boundary.get_alpha_complex().finite_vertices_end(); it++)
	if(it->point().weight() > largest_radius)
	  largest_radius = it->point().weight();

    
      std::list<Point_3> unit_sphere_mesh;
      this->mesh_unit_sphere(epsilon/largest_radius, std::back_inserter(unit_sphere_mesh));

      C3t3 c3t3 = (*this)(boundary, epsilon);
      for(typename C3t3::Triangulation::Finite_vertices_iterator
	    it = c3t3.triangulation().finite_vertices_begin(); 
	  it != c3t3.triangulation().finite_vertices_end(); it++)
	{
	  *out = typename OutputIterator::container_type::value_type
	    (CGAL::to_double(it->point().point().x()),
	     CGAL::to_double(it->point().point().y()),
	     CGAL::to_double(it->point().point().z()));
	  out++;
	}
    
      return out;
    }

  }//end namespace GT

}//end namespace SBL

#endif
