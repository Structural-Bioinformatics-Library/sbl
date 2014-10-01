#ifndef _SBL_GT_IO_POINT_3_VMD_DRAW_HPP_
#define _SBL_GT_IO_POINT_3_VMD_DRAW_HPP_

/** \file Point_3_VMD_draw.hpp
   \brief Draw a 3D point in VMD format.
   \author Tom Dreyfus
   \details 
   <b>Namespace</b>: GT\n

   <b>Dependency level</b>: 4\n

   <b>Dependency list</b>:

   \li SBL/GT/Triangulation_extension_3.hpp
 
   <b>External Dependency list</b> : 

   \li CGAL
*/

#ifndef _CGAL_POINT_3_H_
#define _CGAL_POINT_3_H_
#include <CGAL/Point_3.h>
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

  }//end namespace IO

}//end namespace SBL

#endif
