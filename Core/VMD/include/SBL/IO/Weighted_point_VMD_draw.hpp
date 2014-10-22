#ifndef _SBL_IO_WEIGHTED_POINT_VMD_DRAW_HPP_
#define _SBL_IO_WEIGHTED_POINT_VMD_DRAW_HPP_

/** \file Weighted_point_VMD_draw.hpp
   \brief Draw a weighted point in VMD format.
   \author Frederic Cazals and Tom Dreyfus
   \details 
   <b>Namespace</b>: IO\n

   <b>Dependency level</b>: 1\n

   <b>Dependency list</b>:

   \li SBL/IO/VMD_draw.hpp
 
   <b>External Dependency list</b> : 

   \li CGAL
*/

#ifndef _CGAL_WEIGHTED_POINT_H_
#define _CGAL_WEIGHTED_POINT_H_
#include <CGAL/Weighted_point.h>
#endif

#ifndef _SBL_IO_VMD_DRAW_HPP_
#include <SBL/IO/VMD_draw.hpp>
#endif

namespace SBL
{

  namespace IO
  {

    //! Draws in VMD format a 3D sphere represented by the input 3D weighted point.
    template <class Drawer, class Point, class Weight>
    class VMD_draw<Drawer, CGAL::Weighted_point<Point, Weight> >
    {

    public:

      inline VMD_draw(Drawer& drawer, const CGAL::Weighted_point<Point, Weight>& p)
      {
	double x = CGAL::to_double(p.point().x());
	double y = CGAL::to_double(p.point().y());
	double z = CGAL::to_double(p.point().z());
	double w = CGAL::sqrt(CGAL::to_double(p.weight())) + drawer.get_added_radius();
	drawer << "graphics top sphere {" << x << " " << y << " " << z << "} radius " << w << " resolution " << drawer.get_vertex_resolution()
	       << "\n";
      }
      
      template <class InputIterator>
      inline VMD_draw(Drawer& drawer, const std::pair<InputIterator, InputIterator>& range)
      {
	for(InputIterator it = range.first; it != range.second; it++)
	  VMD_draw<Drawer, CGAL::Weighted_point<Point, Weight> >(drawer, *it);
      }
    };

    //! Draws in VMD format a 3D segment represented by the two input 3D weighted points.
    template <class Drawer, class Point, class Weight>
    class VMD_draw<Drawer, std::pair<CGAL::Weighted_point<Point, Weight>, CGAL::Weighted_point<Point, Weight> > >
    {
      
    public:

      inline VMD_draw(Drawer& drawer, const std::pair<CGAL::Weighted_point<Point, Weight>, CGAL::Weighted_point<Point, Weight> >& p)
      {
	VMD_draw<Drawer, std::pair<Point, Point> >(drawer, std::make_pair(p.first.point(), p.second.point()));
      }
    };

    //! Draws in VMD format a 3D triangle represented by the three input 3D weighted points.
    template <class Drawer, class Point, class Weight>
    class VMD_draw<Drawer, CGAL::Triple<CGAL::Weighted_point<Point, Weight>, CGAL::Weighted_point<Point, Weight>, CGAL::Weighted_point<Point, Weight> > >
    {

    public:

      inline VMD_draw(Drawer& drawer, const CGAL::Triple<CGAL::Weighted_point<Point, Weight>, CGAL::Weighted_point<Point, Weight>, CGAL::Weighted_point<Point, Weight> >& p)
      {
	VMD_draw<Drawer, CGAL::Triple<Point, Point, Point> >(drawer, CGAL::make_triple(p.first.point(), p.second.point(), p.third.point()));
      }
    }; 

  }//end namespace IO

}//end namespace SBL

#endif
