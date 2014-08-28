#ifndef _SBL_GT_IO_WEIGHTED_ALPHA_COMPLEX_3_VMD_OUTPUT_HPP_
#define _SBL_GT_IO_WEIGHTED_ALPHA_COMPLEX_3_VMD_OUTPUT_HPP_

/** \file Weighted_alpha_complex_3_VMD_output.hpp
   \brief Enriched 3D Weighted alpha-complex with VMD output.
   \author Tom Dreyfus
   \details 
   <b>Namespace</b>: GT\n

   <b>Dependency level</b>: 4\n

   <b>Dependency list</b>:

   \li SBL/GT/Weighted_alpha_complex_extension_3.hpp
 
   <b>External Dependency list</b> : 

   \li CGAL
*/

#ifndef _STL_IOSTREAM_
#define _STL_IOSTREAM_
#include <iostream>
#endif

#ifndef _CGAL_ALPHA_SHAPE_3_H_
#define _CGAL_ALPHA_SHAPE_3_H_
#include <CGAL/Alpha_shape_3.h>
#endif

#ifndef _CGAL_FIXED_ALPHA_SHAPE_3_H_
#define _CGAL_FIXED_ALPHA_SHAPE_3_H_
#include <CGAL/Fixed_alpha_shape_3.h>
#endif

namespace SBL
{

  namespace IO
  {


    template <class Dt>
    inline std::ostream& VMD_draw(std::ostream& out, typename CGAL::Fixed_alpha_shape_3<Dt>::Vertex_handle v, 
				  CGAL::Fixed_alpha_shape_3<Dt>& alpha_complex, unsigned vertex_resolution = 20)
    {
      assert(!alpha_complex.is_infinite(v));

      if(alpha_complex.classify(v) == CGAL::Fixed_alpha_shape_3<Dt>::EXTERIOR)
	return out;

      double x = CGAL::to_double(v->point().point().x());
      double y = CGAL::to_double(v->point().point().y());
      double z = CGAL::to_double(v->point().point().z());
      double w = CGAL::sqrt(CGAL::to_double(v->point().weight()));
      out << "graphics top sphere {" << x << " " << y << " " << z << "} radius " << w << " resolution " << vertex_resolution << std::endl;

      return out;
    }

    template <class Dt>
    inline std::ostream& VMD_draw(std::ostream& out, typename CGAL::Fixed_alpha_shape_3<Dt>::Edge e, 
				  CGAL::Fixed_alpha_shape_3<Dt>& alpha_complex, double edge_radius = 0.05)
    {
      assert(!alpha_complex.is_infinite(e.first->vertex(e.second)));
      assert(!alpha_complex.is_infinite(e.first->vertex(e.third)));

      if(alpha_complex.classify(e) == CGAL::Fixed_alpha_shape_3<Dt>::EXTERIOR)
	return out;

      typename CGAL::Fixed_alpha_shape_3<Dt>::Vertex_handle v1 = e.first->vertex(e.second);
      typename CGAL::Fixed_alpha_shape_3<Dt>::Vertex_handle v2 = e.first->vertex(e.third);
      double x1 = CGAL::to_double(v1->point().point().x());
      double x2 = CGAL::to_double(v2->point().point().x());
      double y1 = CGAL::to_double(v1->point().point().y());
      double y2 = CGAL::to_double(v2->point().point().y());
      double z1 = CGAL::to_double(v1->point().point().z());
      double z2 = CGAL::to_double(v2->point().point().z());
      out << "graphics top cylinder {" << x1 << " " << y1 << " " << z1 << "} {" << x2 << " " << y2 << " " << z2 << "} radius " << edge_radius << std::endl;

      return out;
    }

    template <class Dt>
    inline std::ostream& VMD_draw(std::ostream& out, const typename CGAL::Fixed_alpha_shape_3<Dt>::Facet& f, 
				  CGAL::Fixed_alpha_shape_3<Dt>& alpha_complex)
    {
      assert(!alpha_complex.is_infinite(f.first->vertex((f.second + 1) % 4)));
      assert(!alpha_complex.is_infinite(f.first->vertex((f.second + 2) % 4)));
      assert(!alpha_complex.is_infinite(f.first->vertex((f.second + 3) % 4)));

      if(alpha_complex.classify(f) == CGAL::Fixed_alpha_shape_3<Dt>::EXTERIOR)
	return out;

      typename CGAL::Fixed_alpha_shape_3<Dt>::Vertex_handle v1 = f.first->vertex((f.second + 1) % 4);
      typename CGAL::Fixed_alpha_shape_3<Dt>::Vertex_handle v2 = f.first->vertex((f.second + 2) % 4);
      typename CGAL::Fixed_alpha_shape_3<Dt>::Vertex_handle v3 = f.first->vertex((f.second + 3) % 4);
      double x1 = CGAL::to_double(v1->point().point().x());
      double x2 = CGAL::to_double(v2->point().point().x());
      double x3 = CGAL::to_double(v3->point().point().x());
      double y1 = CGAL::to_double(v1->point().point().y());
      double y2 = CGAL::to_double(v2->point().point().y());
      double y3 = CGAL::to_double(v3->point().point().y());
      double z1 = CGAL::to_double(v1->point().point().z());
      double z2 = CGAL::to_double(v2->point().point().z());
      double z3 = CGAL::to_double(v3->point().point().z());
      out << "graphics top triangle {" 
	  << x1 << " " << y1 << " " << z1 << "} {" 
	  << x2 << " " << y2 << " " << z2 << "} {" 
	  << x3 << " " << y3 << " " << z3 << "}"  << std::endl;
      return out;
    }

    template <class Dt>
    inline std::ostream& VMD_draw(std::ostream& out, CGAL::Fixed_alpha_shape_3<Dt>& alpha_complex, 
				  unsigned vertex_resolution = 20, double edge_radius = 0.05)
    {
      for(typename CGAL::Fixed_alpha_shape_3<Dt>::Finite_vertices_iterator it = alpha_complex.finite_vertices_begin();
	  it != alpha_complex.finite_vertices_end(); it++)
	VMD_draw(out, it, alpha_complex, vertex_resolution);
      for(typename CGAL::Fixed_alpha_shape_3<Dt>::Finite_edges_iterator it = alpha_complex.finite_edges_begin();
	  it != alpha_complex.finite_edges_end(); it++)
	VMD_draw(out, *it, alpha_complex, edge_radius);
      for(typename CGAL::Fixed_alpha_shape_3<Dt>::Finite_facets_iterator it = alpha_complex.finite_facets_begin();
	  it != alpha_complex.finite_facets_end(); it++)
	VMD_draw(out, *it, alpha_complex);

      return out;
    }

    template <class Dt, class ExactAlphaComparisonTag>
    inline std::ostream& VMD_draw(std::ostream& out, typename CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>::Vertex_handle v, 
				  CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>& alpha_complex, unsigned vertex_resolution = 20)
    {
      assert(!alpha_complex.is_infinite(v));

      if(alpha_complex.classify(v) == CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>::EXTERIOR)
	return out;

      double x = CGAL::to_double(v->point().point().x());
      double y = CGAL::to_double(v->point().point().y());
      double z = CGAL::to_double(v->point().point().z());
      double w = CGAL::sqrt(CGAL::to_double(v->point().weight()));
      out << "graphics top sphere {" << x << " " << y << " " << z << "} radius " << w << " resolution " << vertex_resolution << std::endl;

      return out;
    }

    template <class Dt, class ExactAlphaComparisonTag>
    inline std::ostream& VMD_draw(std::ostream& out, const typename CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>::Edge& e,
				  CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>& alpha_complex, double edge_radius = 0.05)
    {
      assert(!alpha_complex.is_infinite(e.first->vertex(e.second)));
      assert(!alpha_complex.is_infinite(e.first->vertex(e.third)));

      if(alpha_complex.classify(e) == CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>::EXTERIOR)
	return out;

      typename CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>::Vertex_handle v1 = e.first->vertex(e.second);
      typename CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>::Vertex_handle v2 = e.first->vertex(e.third);
      double x1 = CGAL::to_double(v1->point().point().x());
      double x2 = CGAL::to_double(v2->point().point().x());
      double y1 = CGAL::to_double(v1->point().point().y());
      double y2 = CGAL::to_double(v2->point().point().y());
      double z1 = CGAL::to_double(v1->point().point().z());
      double z2 = CGAL::to_double(v2->point().point().z());
      out << "graphics top cylinder {" << x1 << " " << y1 << " " << z1 << "} {" << x2 << " " << y2 << " " << z2 << "} radius " << edge_radius << std::endl;

      return out;
    }

    template <class Dt, class ExactAlphaComparisonTag>
    inline std::ostream& VMD_draw(std::ostream& out, const typename CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>::Facet& f, 
				  CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>& alpha_complex)
    {
      assert(!alpha_complex.is_infinite(f.first->vertex((f.second + 1) % 4)));
      assert(!alpha_complex.is_infinite(f.first->vertex((f.second + 2) % 4)));
      assert(!alpha_complex.is_infinite(f.first->vertex((f.second + 3) % 4)));

      if(alpha_complex.classify(f) == CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>::EXTERIOR)
	return out;

      typename CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>::Vertex_handle v1 = f.first->vertex((f.second + 1) % 4);
      typename CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>::Vertex_handle v2 = f.first->vertex((f.second + 2) % 4);
      typename CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>::Vertex_handle v3 = f.first->vertex((f.second + 3) % 4);
      double x1 = CGAL::to_double(v1->point().point().x());
      double x2 = CGAL::to_double(v2->point().point().x());
      double x3 = CGAL::to_double(v3->point().point().x());
      double y1 = CGAL::to_double(v1->point().point().y());
      double y2 = CGAL::to_double(v2->point().point().y());
      double y3 = CGAL::to_double(v3->point().point().y());
      double z1 = CGAL::to_double(v1->point().point().z());
      double z2 = CGAL::to_double(v2->point().point().z());
      double z3 = CGAL::to_double(v3->point().point().z());
      out << "graphics top triangle {" 
	  << x1 << " " << y1 << " " << z1 << "} {" 
	  << x2 << " " << y2 << " " << z2 << "} {" 
	  << x3 << " " << y3 << " " << z3 << "}"  << std::endl;
      return out;
    }

    template <class Dt, class ExactAlphaComparisonTag>
    inline std::ostream& VMD_draw(std::ostream& out, CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>& alpha_complex,
				  unsigned vertex_resolution = 20, double edge_radius = 0.05)
    {
      for(typename  CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>::Finite_vertices_iterator it = alpha_complex.finite_vertices_begin();
	  it != alpha_complex.finite_vertices_end(); it++)
	VMD_draw(out, it, alpha_complex, vertex_resolution);
      for(typename  CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>::Finite_edges_iterator it = alpha_complex.finite_edges_begin();
	  it != alpha_complex.finite_edges_end(); it++)
	VMD_draw(out, *it, alpha_complex, edge_radius);
      for(typename  CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>::Finite_facets_iterator it = alpha_complex.finite_facets_begin();
	  it != alpha_complex.finite_facets_end(); it++)
	VMD_draw(out, *it, alpha_complex);

      return out;
    }

  }//end namespace IO

}//end namespace SBL



#endif
