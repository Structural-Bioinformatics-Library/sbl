#ifndef _SBL_GT_IO_TRIANGULATION_3_VMD_DRAW_HPP_
#define _SBL_GT_IO_TRIANGULATION_3_VMD_DRAW_HPP_

/** \file Triangulation_3_VMD_draw.hpp
   \brief Enriched 3D Weighted alpha-complex with VMD draw.
   \author Tom Dreyfus
   \details 
   <b>Namespace</b>: GT\n

   <b>Dependency level</b>: 4\n

   <b>Dependency list</b>:

   \li SBL/GT/Triangulation_extension_3.hpp
 
   <b>External Dependency list</b> : 

   \li CGAL
*/

#ifndef _CGAL_TRIANGULATION_3_H_
#define _CGAL_TRIANGULATION_3_H_
#include <CGAL/Triangulation_3.h>
#endif

#ifndef _CGAL_TRIANGULATION_VERTEX_BASE_WITH_INFO_3_H_
#define _CGAL_TRIANGULATION_VERTEX_BASE_WITH_INFO_3_H_
#include <CGAL/Triangulation_vertex_base_with_info_3.h>
#endif

#ifndef _SBL_IO_VMD_DRAW_HPP_
#include <SBL/IO/VMD_draw.hpp>
#endif

namespace SBL
{

  namespace IO
  {

    template <class Drawer, class K>
    struct VMD_draw<Drawer, CGAL::Point_3<K> >
    {
      inline VMD_draw(Drawer& drawer, const CGAL::Point_3<K>& p)
      {
	double x = CGAL::to_double(p.x());
	double y = CGAL::to_double(p.y());
	double z = CGAL::to_double(p.z());
	//	drawer << "graphics top sphere {" << x << " " << y << " " << z 
	//     << "} radius " << drawer.get_vertex_radius() << " resolution " << drawer.get_vertex_resolution()
	//     << "\n";
	drawer << "graphics top point {" << x << " " << y << " " << z << "}\n";
      }
      template <class InputIterator>
      inline VMD_draw(Drawer& drawer, const std::pair<InputIterator, InputIterator>& range)
      {
	for(InputIterator it = range.first; it != range.second; it++)
	  drawer << *it;
      }
    };

    template <class Drawer, class K>
    struct VMD_draw<Drawer, std::pair<CGAL::Point_3<K>, CGAL::Point_3<K> > >
    {
      inline VMD_draw(Drawer& drawer, const std::pair<CGAL::Point_3<K>, CGAL::Point_3<K> >& p)
      {
    	double x1 = CGAL::to_double(p.first.x());
    	double y1 = CGAL::to_double(p.first.y());
    	double z1 = CGAL::to_double(p.first.z());
    	double y2 = CGAL::to_double(p.second.y());
    	double x2 = CGAL::to_double(p.second.x());
    	double z2 = CGAL::to_double(p.second.z());
    	drawer << "graphics top cylinder {" << x1 << " " << y1 << " " << z1 << "} {" << x2 << " " << y2 << " " << z2 << "} radius " << drawer.get_edge_radius() << "\n";
      }
    };

    template <class Drawer, class K>
    struct VMD_draw<Drawer, CGAL::Triple<CGAL::Point_3<K>, CGAL::Point_3<K>, CGAL::Point_3<K> > >
    {
      inline VMD_draw(Drawer& drawer, const CGAL::Triple<CGAL::Point_3<K>, CGAL::Point_3<K>, CGAL::Point_3<K> >& p)
      {
    	double x1 = CGAL::to_double(p.first.x());
    	double y1 = CGAL::to_double(p.first.y());
    	double z1 = CGAL::to_double(p.first.z());
    	double y2 = CGAL::to_double(p.second.y());
    	double x2 = CGAL::to_double(p.second.x());
    	double z2 = CGAL::to_double(p.second.z());
    	double y3 = CGAL::to_double(p.third.y());
    	double x3 = CGAL::to_double(p.third.x());
    	double z3 = CGAL::to_double(p.third.z());
	drawer << "graphics top triangle {" 
	       << x1 << " " << y1 << " " << z1 << "} {" 
	       << x2 << " " << y2 << " " << z2 << "} {" 
	       << x3 << " " << y3 << " " << z3 << "}"  << "\n";
      }
    };

    template <class Drawer, class Gt, class Vb>
    struct VMD_draw<Drawer, CGAL::Triangulation_vertex_base_3<Gt, Vb> >
    {
      inline VMD_draw(Drawer& drawer, const CGAL::Triangulation_vertex_base_3<Gt, Vb>& v)
      {
	VMD_draw<Drawer, typename Gt::Point_3>(drawer, v.point());
      }

      template <class InputIterator>
      inline VMD_draw(Drawer& drawer, const std::pair<InputIterator, InputIterator>& range)
      {
	for(InputIterator it = range.first; it != range.second; it++)
	  VMD_draw<Drawer, typename InputIterator::value_type>(drawer, *it);
      }
    };

    template <class Drawer, class Info, class Gt, class Vb>
    struct VMD_draw<Drawer, CGAL::Triangulation_vertex_base_with_info_3<Info, Gt, Vb> >
    {
      inline VMD_draw(Drawer& drawer, const CGAL::Triangulation_vertex_base_with_info_3<Info, Gt, Vb>& v)
      {
	VMD_draw<Drawer, Vb>(drawer, v.point());
      }

      template <class InputIterator>
      inline VMD_draw(Drawer& drawer, const std::pair<InputIterator, InputIterator>& range)
      {
	for(InputIterator it = range.first; it != range.second; it++)
	  VMD_draw<Drawer, typename InputIterator::value_type>(drawer, *it);
      }
    };
 

    template <class Drawer, class Gt, class Cb, class Allocator, bool Const>
    struct VMD_draw<Drawer, CGAL::Triple<CGAL::internal::CC_iterator<CGAL::Compact_container<CGAL::Triangulation_cell_base_3<Gt, Cb>, Allocator>, Const>, int, int> >
    {
      inline VMD_draw(Drawer& drawer, 
		      const CGAL::Triple<CGAL::internal::CC_iterator<CGAL::Compact_container<CGAL::Triangulation_cell_base_3<Gt, Cb>, Allocator>, Const>, int, int>& e)
      {
	VMD_draw<Drawer, std::pair<typename Gt::Point_3, typename Gt::Point_3> >(drawer, std::make_pair(e.first->vertex(e.second)->point(), e.first->vertex(e.third)->point()));
      }
    };

    template <class Drawer, class Gt, class Cb, class Allocator, bool Const>
    struct VMD_draw<Drawer, std::pair<CGAL::internal::CC_iterator<CGAL::Compact_container<CGAL::Triangulation_cell_base_3<Gt, Cb>, Allocator>, Const>, int> >
    {
      inline VMD_draw(Drawer& drawer, 
		      const std::pair<CGAL::internal::CC_iterator<CGAL::Compact_container<CGAL::Triangulation_cell_base_3<Gt, Cb>, Allocator>, Const>, int>& f)
      {
	VMD_draw<Drawer, CGAL::Triple<typename Gt::Point_3, typename Gt::Point_3, typename Gt::Point_3> >
	  (drawer, CGAL::make_triple(f.first->vertex((f.second + 1) % 4)->point(),
				     f.first->vertex((f.second + 2) % 4)->point(),
				     f.first->vertex((f.second + 3) % 4)->point()));
      }
    };


    template <class Drawer, class Gt, class Tds>
    struct VMD_draw<Drawer, CGAL::Triangulation_3<Gt, Tds>*>
    {
      inline VMD_draw(Drawer& drawer, CGAL::Triangulation_3<Gt, Tds>* triangulation)
      {
	for(typename CGAL::Triangulation_3<Gt, Tds>::Finite_edges_iterator it = triangulation->finite_edges_begin();
	    it != triangulation->finite_edges_end(); it++)
	  VMD_draw<Drawer, typename CGAL::Triangulation_3<Gt, Tds>::Edge>(drawer, *it);
	
	for(typename CGAL::Triangulation_3<Gt, Tds>::Finite_facets_iterator it = triangulation->finite_facets_begin();
	    it != triangulation->finite_facets_end(); it++)
	  VMD_draw<Drawer, typename CGAL::Triangulation_3<Gt, Tds>::Facet>(drawer, *it);
      }
    };

  }//end namespace IO

}//end namespace SBL

#endif
