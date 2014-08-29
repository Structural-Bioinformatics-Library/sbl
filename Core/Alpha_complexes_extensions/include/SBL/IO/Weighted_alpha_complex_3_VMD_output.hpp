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

#ifndef _CGAL_ALPHA_SHAPE_3_H_
#define _CGAL_ALPHA_SHAPE_3_H_
#include <CGAL/Alpha_shape_3.h>
#endif

#ifndef _CGAL_FIXED_ALPHA_SHAPE_3_H_
#define _CGAL_FIXED_ALPHA_SHAPE_3_H_
#include <CGAL/Fixed_alpha_shape_3.h>
#endif

#ifndef _SBL_IO_VMD_DRAWER_HPP_
#include <SBL/IO/VMD_drawer.hpp>
#endif

namespace SBL
{

  namespace IO
  {

    // template <class Dt>
    // inline void VMD_draw(VMD_drawer& drawer, 
    // 			 const std::pair<typename CGAL::Fixed_alpha_shape_3<Dt>::Vertex_handle,  
    // 			 const CGAL::Fixed_alpha_shape_3<Dt>& >& object)
    // {
    //   typename CGAL::Fixed_alpha_shape_3<Dt>::Vertex_handle v = object.first;
    //   const CGAL::Fixed_alpha_shape_3<Dt>& alpha_complex = object.second;
    //   assert(!alpha_complex.is_infinite(v));

    //   if(alpha_complex.classify(v) == CGAL::Fixed_alpha_shape_3<Dt>::EXTERIOR)
    // 	return;

    //   double x = CGAL::to_double(v->point().point().x());
    //   double y = CGAL::to_double(v->point().point().y());
    //   double z = CGAL::to_double(v->point().point().z());
    //   double w = CGAL::sqrt(CGAL::to_double(v->point().weight()));
    //   drawer << "graphics top sphere {" << x << " " << y << " " << z 
    // 	     << "} radius " << w << " resolution " << drawer.get_vertex_resolution()
    // 	     << "\n";
    // }

    // template <class Dt>
    // inline void VMD_draw(VMD_drawer& drawer, 
    // 			 const std::pair<const typename CGAL::Fixed_alpha_shape_3<Dt>::Edge&,  
    // 			 const CGAL::Fixed_alpha_shape_3<Dt>& >& object)
    // {
    //   const typename CGAL::Fixed_alpha_shape_3<Dt>::Edge& e = object.first;
    //   const CGAL::Fixed_alpha_shape_3<Dt>& alpha_complex = object.second;

    //   assert(!alpha_complex.is_infinite(e.first->vertex(e.second)));
    //   assert(!alpha_complex.is_infinite(e.first->vertex(e.third)));

    //   if(alpha_complex.classify(e) == CGAL::Fixed_alpha_shape_3<Dt>::EXTERIOR)
    // 	return;

    //   typename CGAL::Fixed_alpha_shape_3<Dt>::Vertex_handle v1 = e.first->vertex(e.second);
    //   typename CGAL::Fixed_alpha_shape_3<Dt>::Vertex_handle v2 = e.first->vertex(e.third);
    //   double x1 = CGAL::to_double(v1->point().point().x());
    //   double x2 = CGAL::to_double(v2->point().point().x());
    //   double y1 = CGAL::to_double(v1->point().point().y());
    //   double y2 = CGAL::to_double(v2->point().point().y());
    //   double z1 = CGAL::to_double(v1->point().point().z());
    //   double z2 = CGAL::to_double(v2->point().point().z());
    //   drawer << "graphics top cylinder {" << x1 << " " << y1 << " " << z1 << "} {" << x2 << " " << y2 << " " << z2 << "} radius " << drawer.get_edge_radius() << "\n";

    // }

    // template <class Dt>
    // inline void VMD_draw(VMD_drawer& drawer, 
    // 			 const std::pair<const typename CGAL::Fixed_alpha_shape_3<Dt>::Facet&, 
    // 			 const CGAL::Fixed_alpha_shape_3<Dt>&>& object)
    // {
    //   const typename CGAL::Fixed_alpha_shape_3<Dt>::Facet& f = object.first;
    //   const CGAL::Fixed_alpha_shape_3<Dt>& alpha_complex = object.second;

    //   assert(!alpha_complex.is_infinite(f.first->vertex((f.second + 1) % 4)));
    //   assert(!alpha_complex.is_infinite(f.first->vertex((f.second + 2) % 4)));
    //   assert(!alpha_complex.is_infinite(f.first->vertex((f.second + 3) % 4)));

    //   if(alpha_complex.classify(f) == CGAL::Fixed_alpha_shape_3<Dt>::EXTERIOR)
    // 	return;

    //   typename CGAL::Fixed_alpha_shape_3<Dt>::Vertex_handle v1 = f.first->vertex((f.second + 1) % 4);
    //   typename CGAL::Fixed_alpha_shape_3<Dt>::Vertex_handle v2 = f.first->vertex((f.second + 2) % 4);
    //   typename CGAL::Fixed_alpha_shape_3<Dt>::Vertex_handle v3 = f.first->vertex((f.second + 3) % 4);
    //   double x1 = CGAL::to_double(v1->point().point().x());
    //   double x2 = CGAL::to_double(v2->point().point().x());
    //   double x3 = CGAL::to_double(v3->point().point().x());
    //   double y1 = CGAL::to_double(v1->point().point().y());
    //   double y2 = CGAL::to_double(v2->point().point().y());
    //   double y3 = CGAL::to_double(v3->point().point().y());
    //   double z1 = CGAL::to_double(v1->point().point().z());
    //   double z2 = CGAL::to_double(v2->point().point().z());
    //   double z3 = CGAL::to_double(v3->point().point().z());
    //   drawer << "graphics top triangle {" 
    // 	  << x1 << " " << y1 << " " << z1 << "} {" 
    // 	  << x2 << " " << y2 << " " << z2 << "} {" 
    // 	  << x3 << " " << y3 << " " << z3 << "}"  << "\n";
    // }

    // template <class Dt>
    // inline void VMD_draw(VMD_drawer& drawer, const CGAL::Fixed_alpha_shape_3<Dt>& alpha_complex)
    // {
    //   for(typename CGAL::Fixed_alpha_shape_3<Dt>::Finite_vertices_iterator it = alpha_complex.finite_vertices_begin();
    // 	  it != alpha_complex.finite_vertices_end(); it++)
    // 	VMD_draw(drawer, std::make_pair(it, alpha_complex));
    //   for(typename CGAL::Fixed_alpha_shape_3<Dt>::Finite_edges_iterator it = alpha_complex.finite_edges_begin();
    // 	  it != alpha_complex.finite_edges_end(); it++)
    // 	VMD_draw(drawer, std::make_pair(*it, alpha_complex));
    //   for(typename CGAL::Fixed_alpha_shape_3<Dt>::Finite_facets_iterator it = alpha_complex.finite_facets_begin();
    // 	  it != alpha_complex.finite_facets_end(); it++)
    // 	VMD_draw(drawer, std::make_pair(*it, alpha_complex));

    // }

 

    template <class Dt, class ExactAlphaComparisonTag>
    struct VMD_draw<std::pair<typename CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>::Vertex_handle,  
			      const CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>*> >
    {

      inline void operator()(VMD_drawer& drawer, 
			     const std::pair<typename CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>::Vertex_handle,  
			     const CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>*>& object)const
      {
	typename CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>::Vertex_handle v = object.first;
	const CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>& alpha_complex = *object.second;
	assert(!alpha_complex.is_infinite(v));

	if(alpha_complex.classify(v) == CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>::EXTERIOR)
	  return;

	double x = CGAL::to_double(v->point().point().x());
	double y = CGAL::to_double(v->point().point().y());
	double z = CGAL::to_double(v->point().point().z());
	double w = CGAL::sqrt(CGAL::to_double(v->point().weight()));
	drawer << "graphics top sphere {" << x << " " << y << " " << z 
	       << "} radius " << w << " resolution " << drawer.get_vertex_resolution()
	       << "\n";
      }
    };

    template <class Dt, class ExactAlphaComparisonTag>
    struct VMD_draw<boost::tuple<typename CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>::Vertex_handle,  
				 typename CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>::Vertex_handle,  
				 const CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>*> >
    {

    private:

      template <class InputIterator>
      inline void operator()(VMD_drawer& drawer, 
			     InputIterator begin, InputIterator end, 
			     const CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>* alpha_complex)const
      {
	for(InputIterator it = begin; it != end; it++)
	  VMD_draw<std::pair<typename CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>::Vertex_handle,  
			     const CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>*> >()(drawer, std::make_pair(it, alpha_complex));
	  
      }

    public:

      inline void operator()(VMD_drawer& drawer, 
			     const boost::tuple<typename CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>::Vertex_handle,  
			     typename CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>::Vertex_handle,  
			     const CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>*>& object)const
      {
	(*this)(drawer, object.get<0>(), object.get<1>(), object.get<2>());
      }
    };


    template <class Dt, class ExactAlphaComparisonTag>
    struct VMD_draw<std::pair<const typename CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>::Edge&,  
			      const CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>*> >
    {
      inline void operator()(VMD_drawer& drawer, 
			     const std::pair<const typename CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>::Edge&,  
			     const CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>*>& object)const
      {
	const typename CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>::Edge& e = object.first;
	const CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>& alpha_complex = *object.second;

	assert(!alpha_complex.is_infinite(e.first->vertex(e.second)));
	assert(!alpha_complex.is_infinite(e.first->vertex(e.third)));

	if(alpha_complex.classify(e) == CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>::EXTERIOR)
	  return;

	typename CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>::Vertex_handle v1 = e.first->vertex(e.second);
	typename CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>::Vertex_handle v2 = e.first->vertex(e.third);
	double x1 = CGAL::to_double(v1->point().point().x());
	double x2 = CGAL::to_double(v2->point().point().x());
	double y1 = CGAL::to_double(v1->point().point().y());
	double y2 = CGAL::to_double(v2->point().point().y());
	double z1 = CGAL::to_double(v1->point().point().z());
	double z2 = CGAL::to_double(v2->point().point().z());
	drawer << "graphics top cylinder {" << x1 << " " << y1 << " " << z1 << "} {" << x2 << " " << y2 << " " << z2 << "} radius " << drawer.get_edge_radius() << "\n";

      }
    };


    template <class Dt, class ExactAlphaComparisonTag>
    struct VMD_draw<std::pair<const typename CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>::Facet&, 
			      const CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>*> >
    {

      inline void operator()(VMD_drawer& drawer, 
			     const std::pair<const typename CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>::Facet&, 
			     const CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>*>& object)const
      {
	const typename CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>::Facet& f = object.first;
	const CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>& alpha_complex = *object.second;

	assert(!alpha_complex.is_infinite(f.first->vertex((f.second + 1) % 4)));
	assert(!alpha_complex.is_infinite(f.first->vertex((f.second + 2) % 4)));
	assert(!alpha_complex.is_infinite(f.first->vertex((f.second + 3) % 4)));

	if(alpha_complex.classify(f) == CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>::EXTERIOR)
	  return;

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
	drawer << "graphics top triangle {" 
	       << x1 << " " << y1 << " " << z1 << "} {" 
	       << x2 << " " << y2 << " " << z2 << "} {" 
	       << x3 << " " << y3 << " " << z3 << "}"  << "\n";
      }
    };


    template <class Dt, class ExactAlphaComparisonTag>
    struct VMD_draw<CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>* >
    {

      inline void operator()(VMD_drawer& drawer, const CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>* alpha_complex)const
      {
	for(typename CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>::Finite_vertices_iterator it = alpha_complex->finite_vertices_begin();
	    it != alpha_complex->finite_vertices_end(); it++)
	  VMD_draw<std::pair<typename CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>::Vertex_handle,  
			      const CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>*> >()(drawer, std::make_pair(it, alpha_complex));
	for(typename CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>::Finite_edges_iterator it = alpha_complex->finite_edges_begin();
	    it != alpha_complex->finite_edges_end(); it++)
	  VMD_draw<std::pair<const typename CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>::Edge&,  
			      const CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>*> >()(drawer, std::make_pair(*it, alpha_complex));
	for(typename CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>::Finite_facets_iterator it = alpha_complex->finite_facets_begin();
	    it != alpha_complex->finite_facets_end(); it++)
	  VMD_draw<std::pair<const typename CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>::Facet&,  
			      const CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>*> >()(drawer, std::make_pair(*it, alpha_complex));

      }
    };

  }//end namespace IO

}//end namespace SBL

#endif
