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

#ifndef _SBL_IO_WEIGHTED_POINT_MOLECULAR_DRAW_HPP_
#define _SBL_IO_WEIGHTED_POINT_MOLECULAR_DRAW_HPP_

/** \file Weighted_point_molecular_draw.hpp
   \brief Draw a weighted point in VMD or PyMOL format.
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

#ifndef _CGAL_WEIGHTED_POINT_H_
#define _CGAL_WEIGHTED_POINT_H_
#include <CGAL/Weighted_point.h>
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

    //! Draws in VMD format a 3D sphere represented by the input 3D weighted point.
    template <class Dummy, class Point, class Weight>
    class Molecular_draw<T_VMD_drawer<Dummy>, CGAL::Weighted_point<Point, Weight> >
    {

    public:

      inline Molecular_draw(T_VMD_drawer<Dummy>& drawer, const CGAL::Weighted_point<Point, Weight>& p)
      {
	double x = CGAL::to_double(p.point().x());
	double y = CGAL::to_double(p.point().y());
	double z = CGAL::to_double(p.point().z());
	double w = CGAL::sqrt(CGAL::to_double(p.weight())) + drawer.get_added_radius();
	drawer << "graphics top sphere {" << x << " " << y << " " << z << "} radius " << w << " resolution " << drawer.get_vertex_resolution()
	       << "\n";
      }
      
      template <class InputIterator>
      inline Molecular_draw(T_VMD_drawer<Dummy>& drawer, const std::pair<InputIterator, InputIterator>& range)
      {
	for(InputIterator it = range.first; it != range.second; it++)
	  Molecular_draw(drawer, *it);
      }
    };

    //! Draws in PyMOL format a 3D sphere represented by the input 3D weighted point.
    template <class Dummy, class Point, class Weight>
    class Molecular_draw<T_PyMOL_drawer<Dummy>, CGAL::Weighted_point<Point, Weight> >
    {

    public:

      inline Molecular_draw(T_PyMOL_drawer<Dummy>& drawer, const CGAL::Weighted_point<Point, Weight>& p)
      {
	double x = CGAL::to_double(p.point().x());
	double y = CGAL::to_double(p.point().y());
	double z = CGAL::to_double(p.point().z());
	double w = CGAL::sqrt(CGAL::to_double(p.weight())) + drawer.get_added_radius();
	drawer << "cgolist.extend([COLOR, " << drawer.get_default_color().template get<0>() << ", " << drawer.get_default_color().template get<1>() << ", " << drawer.get_default_color().template get<2>() << ", SPHERE, " << x << ", " << y << ", " << z << ", " << w << "])\n";
      }
      
      template <class InputIterator>
      inline Molecular_draw(T_VMD_drawer<Dummy>& drawer, const std::pair<InputIterator, InputIterator>& range)
      { 
	drawer << "cgolist.extend([COLOR, " << drawer.get_default_color().template get<0>() << ", " << drawer.get_default_color().template get<1>() << ", " << drawer.get_default_color().template get<2>();
	for(InputIterator it = range.first; it != range.second; it++)
	  {
	    double x = CGAL::to_double((*it).x());
	    double y = CGAL::to_double((*it).y());
	    double z = CGAL::to_double((*it).z());
	    double w = CGAL::to_double((*it).get_radius() + drawer.get_added_radius());
	    drawer << ", SPHERE, " << x << ", " << y << ", " << z << ", " << w;
	  }
	drawer << "])\n";
      }
    };

    //! Draws in VMD format a 3D segment represented by the two input 3D weighted points.
    template <class Dummy, class Point, class Weight>
    class Molecular_draw<T_VMD_drawer<Dummy>, std::pair<CGAL::Weighted_point<Point, Weight>, CGAL::Weighted_point<Point, Weight> > >
    {
      
    public:

      inline Molecular_draw(T_VMD_drawer<Dummy>& drawer, const std::pair<CGAL::Weighted_point<Point, Weight>, CGAL::Weighted_point<Point, Weight> >& p)
      {
	Molecular_draw<T_VMD_drawer<Dummy>, std::pair<Point, Point> >(drawer, std::make_pair(p.first.point(), p.second.point()));
      }

      template <class InputIterator>
      inline Molecular_draw(T_VMD_drawer<Dummy>& drawer, const std::pair<InputIterator, InputIterator>& range)
      {
	for(InputIterator it = range.first; it != range.second; it++)
	  Molecular_draw(drawer, *it);
      }
    };

    //! Draws in PyMOL format a 3D segment represented by the two input 3D weighted points.
    template <class Dummy, class Point, class Weight>
    class Molecular_draw<T_PyMOL_drawer<Dummy>, std::pair<CGAL::Weighted_point<Point, Weight>, CGAL::Weighted_point<Point, Weight> > >
    {
      
    public:

      inline Molecular_draw(T_PyMOL_drawer<Dummy>& drawer, const std::pair<CGAL::Weighted_point<Point, Weight>, CGAL::Weighted_point<Point, Weight> >& p)
      {
	Molecular_draw<T_PyMOL_drawer<Dummy>, std::pair<Point, Point> >(drawer, std::make_pair(p.first.point(), p.second.point()));
      }

      template <class InputIterator>
      inline Molecular_draw(T_PyMOL_drawer<Dummy>& drawer, const std::pair<InputIterator, InputIterator>& range)
      {
	for(InputIterator it = range.first; it != range.second; it++)
	  Molecular_draw(drawer, *it);
      }
    };

    //! Draws in VMD format a 3D triangle represented by the three input 3D weighted points.
    template <class Dummy, class Point, class Weight>
    class Molecular_draw<T_VMD_drawer<Dummy>, CGAL::Triple<CGAL::Weighted_point<Point, Weight>, CGAL::Weighted_point<Point, Weight>, CGAL::Weighted_point<Point, Weight> > >
    {

    public:

      inline Molecular_draw(T_VMD_drawer<Dummy>& drawer, const CGAL::Triple<CGAL::Weighted_point<Point, Weight>, CGAL::Weighted_point<Point, Weight>, CGAL::Weighted_point<Point, Weight> >& p)
      {
	Molecular_draw<T_VMD_drawer<Dummy>, CGAL::Triple<Point, Point, Point> >(drawer, CGAL::make_triple(p.first.point(), p.second.point(), p.third.point()));
      }

      template <class InputIterator>
      inline Molecular_draw(T_VMD_drawer<Dummy>& drawer, const std::pair<InputIterator, InputIterator>& range)
      {
	Molecular_draw<T_VMD_drawer<Dummy>, CGAL::Triple<Point, Point, Point> >(drawer, range);
      }
    };

    //! Draws in PyMOL format a 3D triangle represented by the three input 3D weighted points.
    template <class Dummy, class Point, class Weight>
    class Molecular_draw<T_PyMOL_drawer<Dummy>, CGAL::Triple<CGAL::Weighted_point<Point, Weight>, CGAL::Weighted_point<Point, Weight>, CGAL::Weighted_point<Point, Weight> > >
    {

    public:

      inline Molecular_draw(T_PyMOL_drawer<Dummy>& drawer, const CGAL::Triple<CGAL::Weighted_point<Point, Weight>, CGAL::Weighted_point<Point, Weight>, CGAL::Weighted_point<Point, Weight> >& p)
      {
	Molecular_draw<T_PyMOL_drawer<Dummy>, CGAL::Triple<Point, Point, Point> >(drawer, CGAL::make_triple(p.first.point(), p.second.point(), p.third.point()));
      }

      template <class InputIterator>
      inline Molecular_draw(T_PyMOL_drawer<Dummy>& drawer, const std::pair<InputIterator, InputIterator>& range)
      {
	Molecular_draw<T_PyMOL_drawer<Dummy>, CGAL::Triple<Point, Point, Point> >(drawer, range);
      }
    }; 

  }//end namespace IO

}//end namespace SBL

#endif
