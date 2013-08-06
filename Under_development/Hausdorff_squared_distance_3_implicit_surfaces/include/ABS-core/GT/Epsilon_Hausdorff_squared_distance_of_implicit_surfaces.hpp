#ifndef _GT_EPSILON_HAUSDORFF_SQUARED_DISTANCE_OF_IMPLICIT_SURFACES_HPP_
#define _GT_EPSILON_HAUSDORFF_SQUARED_DISTANCE_OF_IMPLICIT_SURFACES_HPP_

#ifndef _STL_ASSERT_H_
#define _STL_ASSERT_H_
#include <assert.h>
#endif

#ifndef _CGAL_UTILITY_H_
#define _CGAL_UTILITY_H_
#include <CGAL/utility.h>
#endif

#ifndef _CGAL_SURFACE_MESH_VERTEX_BASE_3_H_
#define _CGAL_SURFACE_MESH_VERTEX_BASE_3_H_
#include <CGAL/Surface_mesh_vertex_base_3.h>
#endif

#ifndef _CGAL_SURFACE_MESH_CELL_BASE_3_H_
#define _CGAL_SURFACE_MESH_CELL_BASE_3_H_
#include <CGAL/Surface_mesh_cell_base_3.h>
#endif

#ifndef _CGAL_TRIANGULATION_DATA_STRUCTURE_3_H_
#define _CGAL_TRIANGULATION_DATA_STRUCTURE_3_H_
#include <CGAL/Triangulation_data_structure_3.h>
#endif

#ifndef _CGAL_DELAUNAY_TRIANGULATION_3_H_
#define _CGAL_DELAUNAY_TRIANGULATION_3_H_
#include <CGAL/Delaunay_triangulation_3.h>
#endif

#ifndef _CGAL_COMPLEX_2_IN_TRIANGULATION_3_H_
#define _CGAL_COMPLEX_2_IN_TRIANGULATION_3_H_
#include <CGAL/Complex_2_in_triangulation_3.h>
#endif

#ifndef _CGAL_MAKE_SURFACE_MESH_H_
#define _CGAL_MAKE_SURFACE_MESH_H_
#include <CGAL/make_surface_mesh.h>
#endif

#ifndef _GT_HAUSDORFF_POINT_SET_SQUARED_DISTANCE_HPP_
#include "GT/Hausdorff_point_set_squared_distance.hpp"
#endif

namespace GT
{

  //List of classes
  template <class GeometricKernel> 
  struct T_Epsilon_Hausdorff_squared_distance_of_implicit_surfaces;

  template <class _GeometricKernel> 
  struct T_Epsilon_Hausdorff_squared_distance_of_implicit_surfaces
  {

    //Public types

  public:

    typedef _GeometricKernel                                                           GeometricKernel;

    typedef T_Epsilon_Hausdorff_squared_distance_of_implicit_surfaces
    <GeometricKernel>                                                                  Self;

    typedef typename GeometricKernel::FT                                               FT;

    typedef std::pair<FT, FT>                                                          Signed_result;

    typedef std::pair<Signed_result, Signed_result>                                    result_type;

    typedef typename GeometricKernel::Point_3                                          Point_3;

    typedef std::vector<Point_3>                                                       Point_3_vector;

    typedef CGAL::Surface_mesh_vertex_base_3<GeometricKernel>                          Vertex_base;

    typedef CGAL::Surface_mesh_cell_base_3<GeometricKernel>                            Cell_base;

    typedef CGAL::Triangulation_data_structure_3<Vertex_base, Cell_base>               Tds;

    typedef CGAL::Delaunay_triangulation_3<GeometricKernel, Tds>                       Delaunay_triangulation;

    typedef CGAL::Complex_2_in_triangulation_3<Delaunay_triangulation>                 Complex_2_in_triangulation_3;

    struct Epsilon_criteria;

    typedef T_Signed_Hausdorff_point_set_squared_distance<Delaunay_triangulation>      Signed_Hausdorff_point_set_squared_distance;


    //Functors

  public:

    template <class ImplicitSurface1, class ImplicitSurface2>
    result_type operator()(const FT& epsilon, 
			   ImplicitSurface1& IS_1, 
			   ImplicitSurface2& IS_2,
			   std::pair<Point_3, Point_3>& res_1,
			   std::pair<Point_3, Point_3>& res_2,
			   std::pair<Point_3, Point_3>& res_3,
			   std::pair<Point_3, Point_3>& res_4)const;

    template <class ImplicitSurface1, class ImplicitSurface2>
    result_type operator()(const FT& epsilon, 
			   ImplicitSurface1& IS_1, 
			   ImplicitSurface2& IS_2)const;

    //Methods

  private:

    template <class ImplicitSurface, class OutputIterator>
    OutputIterator construct_sample_of_implicit_surface(const FT& epsilon, ImplicitSurface& IS, 
							OutputIterator out)const;

    template <class SurfaceFunction>
    Signed_result construct_signed_distance(const Delaunay_triangulation& Dt_1,
					    const Delaunay_triangulation& Dt_2,
					    SurfaceFunction& f,
					    std::pair<Point_3, Point_3>& points_1,
					    std::pair<Point_3, Point_3>& points_2)const;

  };//end struct T_Epsilon_Hausdorff_squared_distance_of_implicit_surfaces

  //Implementation

  template <class GeometricKernel>
  struct 
  T_Epsilon_Hausdorff_squared_distance_of_implicit_surfaces<GeometricKernel>::Epsilon_criteria
  {

  public:

    typedef typename Delaunay_triangulation::Facet Facet;

    typedef int Quality;

  private:

    FT m_epsilon;

  public:

    Epsilon_criteria(const FT& epsilon)
      : m_epsilon(epsilon)
    {
    }

    bool is_bad(Facet f, Quality& q)const
    {
      if((CGAL::squared_distance(f.first->vertex((1 + f.second) % 4)->point(),
				 f.first->vertex((2 + f.second) % 4)->point())
	  > 4*m_epsilon*m_epsilon) ||
	 (CGAL::squared_distance(f.first->vertex((1 + f.second) % 4)->point(),
				 f.first->vertex((3 + f.second) % 4)->point())
	  > 4*m_epsilon*m_epsilon) ||
	 (CGAL::squared_distance(f.first->vertex((2 + f.second) % 4)->point(),
				 f.first->vertex((3 + f.second) % 4)->point())
	  > 4*m_epsilon*m_epsilon))
	return true;
      return false;
    }

  };//end struct T_Epsilon_Hausdorff_squared_distance_of_implicit_surfaces::Epsilon_criteria

  template <class GeometricKernel>
  template <class ImplicitSurface1, class ImplicitSurface2> 
  typename T_Epsilon_Hausdorff_squared_distance_of_implicit_surfaces<GeometricKernel>::result_type
  T_Epsilon_Hausdorff_squared_distance_of_implicit_surfaces<GeometricKernel>::operator()
    (const FT& epsilon, 
     ImplicitSurface1& IS_1, 
     ImplicitSurface2& IS_2,
     std::pair<Point_3, Point_3>& res_1,
     std::pair<Point_3, Point_3>& res_2,
     std::pair<Point_3, Point_3>& res_3,
     std::pair<Point_3, Point_3>& res_4)const
  {  
    std::vector<Point_3> points_1;
    Delaunay_triangulation Dt_1;
    this->construct_sample_of_implicit_surface(epsilon / 2, IS_1,
					       std::back_inserter(points_1));  
    for(unsigned i = 0; i < points_1.size(); i++)
      Dt_1.insert(points_1[i]);

    std::cout << "mesh first surface ok: " << points_1.size() << std::endl;
    std::ofstream out_1("surface_1.pts");
    out_1 << Dt_1.number_of_vertices() << std::endl;
    for(typename Delaunay_triangulation::Finite_vertices_iterator 
	  it = Dt_1.finite_vertices_begin(); it != Dt_1.finite_vertices_end(); it++)
      out_1 << it->point() << " 0" << std::endl;
    out_1.close();

    std::vector<Point_3> points_2;
    Delaunay_triangulation Dt_2;
    this->construct_sample_of_implicit_surface(epsilon / 2, IS_2,
					       std::back_inserter(points_2));    
    for(unsigned i = 0; i < points_2.size(); i++)
      Dt_2.insert(points_2[i]);

    std::cout << "mesh second surface ok: " << points_2.size() << std::endl;
    std::ofstream out_2("surface_2.pts");
    out_2 << Dt_2.number_of_vertices() << std::endl;
    for(typename Delaunay_triangulation::Finite_vertices_iterator 
	  it = Dt_2.finite_vertices_begin(); it != Dt_2.finite_vertices_end(); it++)
      out_2 << it->point() << " 0" << std::endl;
    out_2.close();

    return result_type
      (this->construct_signed_distance(Dt_1, Dt_2, IS_1, res_1, res_2),
       this->construct_signed_distance(Dt_2, Dt_1, IS_2, res_3, res_4));
  }

  template <class GeometricKernel>
  template <class ImplicitSurface1, class ImplicitSurface2> 
  typename T_Epsilon_Hausdorff_squared_distance_of_implicit_surfaces<GeometricKernel>::result_type
  T_Epsilon_Hausdorff_squared_distance_of_implicit_surfaces<GeometricKernel>::operator()
    (const FT& epsilon, 
     ImplicitSurface1& IS_1, 
     ImplicitSurface2& IS_2)const
  {
    std::pair<Point_3, Point_3> res_1;
    std::pair<Point_3, Point_3> res_2;
    std::pair<Point_3, Point_3> res_3;
    std::pair<Point_3, Point_3> res_4;
  
    return (*this)(epsilon, IS_1, IS_2, res_1, res_2, res_3, res_4);
  }

  template <class GeometricKernel> 
  template <class ImplicitSurface, class OutputIterator> 
  OutputIterator
  T_Epsilon_Hausdorff_squared_distance_of_implicit_surfaces<GeometricKernel>::
  construct_sample_of_implicit_surface(const FT& epsilon,
				       ImplicitSurface& IS,
				       OutputIterator out)const
  {
    Delaunay_triangulation Dt;
    Complex_2_in_triangulation_3 c2t3(Dt);
    Epsilon_criteria criteria(epsilon);
 
    CGAL::make_surface_mesh(c2t3, IS, criteria, CGAL::Non_manifold_tag());
    for(typename Delaunay_triangulation::Finite_vertices_iterator
	  it = Dt.finite_vertices_begin(); it != Dt.finite_vertices_end(); it++)
      {
	*out = it->point();
	out++;
      }
    return out;
  }

  template <class GeometricKernel> 
  template <class SurfaceFunction>
  typename T_Epsilon_Hausdorff_squared_distance_of_implicit_surfaces<GeometricKernel>::Signed_result
  T_Epsilon_Hausdorff_squared_distance_of_implicit_surfaces<GeometricKernel>::
  construct_signed_distance(const Delaunay_triangulation& Dt_1,
			    const Delaunay_triangulation& Dt_2,
			    SurfaceFunction& f,
			    std::pair<Point_3, Point_3>& points_1,
			    std::pair<Point_3, Point_3>& points_2)const
  {
    Signed_result res(0, 0);
    int i = 0;
    Point_3 q;
    for(typename Delaunay_triangulation::Finite_vertices_iterator 
	  it = Dt_1.finite_vertices_begin(); it !=  Dt_1.finite_vertices_end(); it++)
      {
	FT d = Signed_Hausdorff_point_set_squared_distance()(it->point(), Dt_2, q);
	d *= (f.function()(q) < 0)?(-1):1;
	if(d < 0)
	  {
	    if(d < -res.first)
	      {
		res.first = -d;
		points_1 = std::make_pair(it->point(), q);
	      }
	  }
	else if(d > 0)
	  {
	    if(d > res.second)
	      {
		res.second = d;
		points_2 = std::make_pair(it->point(), q);
	      }
	  }
	i++;
      }
    
    return Signed_result(res.first, res.second);
  }

}//end namespace GT

#endif
