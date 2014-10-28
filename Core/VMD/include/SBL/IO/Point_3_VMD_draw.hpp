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
// Author(s)     : Frédéric Cazals <frederic.cazals@inria.fr>
//                 Tom Dreyfus <tom.dreyfus@inria.fr>
//                
//                
#ifndef _SBL_IO_POINT_3_VMD_DRAW_HPP_
#define _SBL_IO_POINT_3_VMD_DRAW_HPP_

/** \file Point_3_VMD_draw.hpp
   \brief Draw a 3D point in VMD format.
   \author Tom Dreyfus
   \details 
   <b>Namespace</b>: IO\n

   <b>Dependency level</b>: 1\n

   <b>Dependency list</b>:

   \li SBL/IO/VMD_draw.hpp
 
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

    //! Draws in VMD format a 3D point.
    template <class Drawer, class K>
    class VMD_draw<Drawer, CGAL::Point_3<K> >
    {

    public:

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

    //! Draws in VMD format a 3D segment.
    template <class Drawer, class K>
    class VMD_draw<Drawer, std::pair<CGAL::Point_3<K>, CGAL::Point_3<K> > >
    {

    public:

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

    //! Draws in VMD format a 3D triangle.
    template <class Drawer, class K>
    class VMD_draw<Drawer, CGAL::Triple<CGAL::Point_3<K>, CGAL::Point_3<K>, CGAL::Point_3<K> > >
    {

    public:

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

  }//end namespace IO

}//end namespace SBL

#endif
