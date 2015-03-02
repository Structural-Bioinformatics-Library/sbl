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
//                
#ifndef _SBL_IO_POINT_3_MOLECULAR_DRAW_HPP_
#define _SBL_IO_POINT_3_MOLECULAR_DRAW_HPP_

/** \file Point_3_molecular_draw.hpp
   \brief Draw a 3D point.
   \details 
   <b>Namespace</b>: IO\n

   <b>Dependency level</b>: 2\n

   <b>Dependency list</b>:

   \li SBL/IO/Molecular_draw.hpp

   \li SBL/IO/VMD_drawer.hpp

   \li SBL/IO/PyMOL_drawer.hpp
 
   <b>External Dependency list</b> : 

   \li CGAL
*/

#ifndef _CGAL_UTILITY_H_
#define _CGAL_UTILITY_H_
#include <CGAL/utility.h>
#endif

#ifndef _CGAL_POINT_3_H_
#define _CGAL_POINT_3_H_
#include <CGAL/Point_3.h>
#endif

#ifndef _SBL_IO_MOLECULAR_DRAW_HPP_
#include <SBL/IO/Molecular_draw.hpp>
#endif

#ifndef _SBL_IO_VMD_DRAWER_HPP_
#include <SBL/IO/VMD_drawer.hpp>
#endif

#ifndef _SBL_IO_PYMOL_DRAWER_HPP_
#include <SBL/IO/PyMOL_drawer.hpp>
#endif

namespace SBL
{

  namespace IO
  {

    //! Draws a 3D point in VMD format.
    template <class Dummy, class K>
    class Molecular_draw<T_VMD_drawer<Dummy>, CGAL::Point_3<K> >
    {

    public:

      inline Molecular_draw(T_VMD_drawer<Dummy>& drawer, const CGAL::Point_3<K>& p)
      {
	double x = CGAL::to_double(p.x());
	double y = CGAL::to_double(p.y());
	double z = CGAL::to_double(p.z());
	drawer << "graphics top point {" << x << " " << y << " " << z << "}\n";
      }
      template <class InputIterator>
      inline Molecular_draw(T_VMD_drawer<Dummy>& drawer, const std::pair<InputIterator, InputIterator>& range)
      {
	for(InputIterator it = range.first; it != range.second; it++)
	  drawer << *it;
      }
    };

    //! Draws a 3D point in PyMOL format.
    template <class Dummy, class K>
    class Molecular_draw<T_PyMOL_drawer<Dummy>, CGAL::Point_3<K> >
    {

    public:

      inline Molecular_draw(T_PyMOL_drawer<Dummy>& drawer, const CGAL::Point_3<K>& p)
      {
	double x = CGAL::to_double(p.x());
	double y = CGAL::to_double(p.y());
	double z = CGAL::to_double(p.z());
	drawer << "cgolist.extend([COLOR, " << drawer.get_default_color().template get<0>() << ", " << drawer.get_default_color().template get<1>() << ", " << drawer.get_default_color().template get<2>() << ", BEGIN, POINTS, VERTEX, " << x << ", " << y << ", " << z << ", END])\n";
      }
      template <class InputIterator>
      inline Molecular_draw(T_PyMOL_drawer<Dummy>& drawer, const std::pair<InputIterator, InputIterator>& range)
      {
	drawer << "cgolist.extend([COLOR, " << drawer.get_default_color().template get<0>() << ", " << drawer.get_default_color().template get<1>() << ", " << drawer.get_default_color().template get<2>() << ", BEGIN, POINTS";
	for(InputIterator it = range.first; it != range.second; it++)
	  { 
	    double x = CGAL::to_double((*it).x());
	    double y = CGAL::to_double((*it).y());
	    double z = CGAL::to_double((*it).z());
	    drawer << ", VERTEX, " << x << ", " << y << ", " << z;
	  }
	drawer << ", END])\n";
      }
    };

    //! Draws a 3D segment in VMD format.
    template <class Dummy, class K>
    class Molecular_draw<T_VMD_drawer<Dummy>, std::pair<CGAL::Point_3<K>, CGAL::Point_3<K> > >
    {

    public:

      inline Molecular_draw(T_VMD_drawer<Dummy>& drawer, const std::pair<CGAL::Point_3<K>, CGAL::Point_3<K> >& p)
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

    //! Draws a 3D segment in PyMOL format.
    template <class Dummy, class K>
    class Molecular_draw<T_PyMOL_drawer<Dummy>, std::pair<CGAL::Point_3<K>, CGAL::Point_3<K> > >
    {

    public:

      inline Molecular_draw(T_PyMOL_drawer<Dummy>& drawer, const std::pair<CGAL::Point_3<K>, CGAL::Point_3<K> >& p)
      {
    	double x1 = CGAL::to_double(p.first.x());
    	double y1 = CGAL::to_double(p.first.y());
    	double z1 = CGAL::to_double(p.first.z());
    	double y2 = CGAL::to_double(p.second.y());
    	double x2 = CGAL::to_double(p.second.x());
    	double z2 = CGAL::to_double(p.second.z());
	drawer << "cgolist.extend([COLOR, " << drawer.get_default_color().template get<0>() << ", " << drawer.get_default_color().template get<1>() << ", " << drawer.get_default_color().template get<2>()  << ", BEGIN, LINES, VERTEX, " << x1 << ", " << y1 << ", " << z1 << ", VERTEX, " << x2 << ", " << y2 << ", " << z2 << ", END])\n";
      }
      template <class InputIterator>
      inline Molecular_draw(T_PyMOL_drawer<Dummy>& drawer, const std::pair<InputIterator, InputIterator>& range)
      {
	drawer << "cgolist.extend([COLOR, " << drawer.get_default_color().template get<0>() << ", " << drawer.get_default_color().template get<1>() << ", " << drawer.get_default_color().template get<2>() << ", BEGIN, LINES";
	for(InputIterator it = range.first; it != range.second; it++)
	  { 
	    double x1 = CGAL::to_double((*it).first.x());
	    double y1 = CGAL::to_double((*it).first.y());
	    double z1 = CGAL::to_double((*it).first.z());
	    double y2 = CGAL::to_double((*it).second.y());
	    double x2 = CGAL::to_double((*it).second.x());
	    double z2 = CGAL::to_double((*it).second.z());
	    drawer << ", VERTEX, " << x1 << ", " << y1 << ", " << z1 << ", VERTEX, " << x2 << ", " << y2 << ", " << z2;
	  }
	drawer << ", END])\n";
      }
    };

    //! Draws a 3D triangle in VMD format.
    template <class Dummy, class K>
    class Molecular_draw<T_VMD_drawer<Dummy>, CGAL::Triple<CGAL::Point_3<K>, CGAL::Point_3<K>, CGAL::Point_3<K> > >
    {

    public:

      inline Molecular_draw(T_VMD_drawer<Dummy>& drawer, const CGAL::Triple<CGAL::Point_3<K>, CGAL::Point_3<K>, CGAL::Point_3<K> >& p)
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

      template <class InputIterator>
      inline Molecular_draw(T_VMD_drawer<Dummy>& drawer, const std::pair<InputIterator, InputIterator>& range)
      {
	for(InputIterator it = range.first; it != range.second; it++)
	  drawer << *it;
      }
    };

    //! Draws a 3D triangle in PyMOL format.
    template <class Dummy, class K>
    class Molecular_draw<T_PyMOL_drawer<Dummy>, CGAL::Triple<CGAL::Point_3<K>, CGAL::Point_3<K>, CGAL::Point_3<K> > >
    {

    public:

      inline Molecular_draw(T_PyMOL_drawer<Dummy>& drawer, const CGAL::Triple<CGAL::Point_3<K>, CGAL::Point_3<K>, CGAL::Point_3<K> >& p)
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
	drawer  << "cgolist.extend([COLOR, " << drawer.get_default_color().template get<0>() << ", " << drawer.get_default_color().template get<1>() << ", " << drawer.get_default_color().template get<2>() << ", BEGIN, TRIANGLES, VERTEX, " << x1 << ", " << y1 << ", " << z1 << ", VERTEX, " << x2 << ", " << y2 << ", " << z2 << ", VERTEX, " << x3 << ", " << y3 << ", " << z3 << ", END])\n";
      }
      template <class InputIterator>
      inline Molecular_draw(T_PyMOL_drawer<Dummy>& drawer, const std::pair<InputIterator, InputIterator>& range)
      {
	drawer << "cgolist.extend([COLOR, " << drawer.get_default_color().template get<0>() << ", " << drawer.get_default_color().template get<1>() << ", " << drawer.get_default_color().template get<2>()  << ", BEGIN, TRIANGLES";
	for(InputIterator it = range.first; it != range.second; it++)
	  { 
	    double x1 = CGAL::to_double((*it).first.x());
	    double y1 = CGAL::to_double((*it).first.y());
	    double z1 = CGAL::to_double((*it).first.z());
	    double y2 = CGAL::to_double((*it).second.y());
	    double x2 = CGAL::to_double((*it).second.x());
	    double z2 = CGAL::to_double((*it).second.z());
	    double y3 = CGAL::to_double((*it).third.y());
	    double x3 = CGAL::to_double((*it).third.x());
	    double z3 = CGAL::to_double((*it).third.z());
	    drawer << ", VERTEX, " << x1 << ", " << y1 << ", " << z1 << ", VERTEX, " << x2 << ", " << y2 << ", " << z2 << ", VERTEX, " << x3 << ", " << y3 << ", " << z3;
	  }
	drawer << ", END])\n";
      }
    };

  }//end namespace IO

}//end namespace SBL

#endif
