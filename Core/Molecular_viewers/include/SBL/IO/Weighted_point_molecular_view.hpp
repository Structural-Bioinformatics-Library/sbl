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

#ifndef _SBL_IO_WEIGHTED_POINT_MOLECULAR_VIEW_HPP_
#define _SBL_IO_WEIGHTED_POINT_MOLECULAR_VIEW_HPP_

/** \file Weighted_point_molecular_view.hpp
   \brief View a weighted point in VMD or PyMOL format.
   \details 
   <b>Namespace</b>: IO\n

   <b>Dependency level</b>: 2\n

   <b>Dependency list</b>:

   \li SBL/IO/Molecular_view.hpp

   \li SBL/IO/VMD_viewer.hpp

   \li SBL/IO/PyMOL_viewer.hpp
 
   <b>External Dependency list</b> : 

   \li CGAL
*/
#ifdef CGAL_VERSION_GEQ_4_10

#ifndef _CGAL_WEIGHTED_POINT_3_H_
#define _CGAL_WEIGHTED_POINT_3_H_
#include <CGAL/Weighted_point_3.h>
#endif

#else

#ifndef _CGAL_WEIGHTED_POINT_H_
#define _CGAL_WEIGHTED_POINT_H_
#include <CGAL/Weighted_point.h>
#endif

#endif

#ifndef _SBL_IO_MOLECULAR_VIEW_HPP_
#include <SBL/IO/Molecular_view.hpp>
#endif

#ifndef _SBL_IO_VMD_VIEWER_HPP_
#include <SBL/IO/VMD_viewer.hpp>
#endif

#ifndef _SBL_IO_PYMOL_VIEWER_HPP_
#include <SBL/IO/PyMOL_viewer.hpp>
#endif

#ifdef CGAL_VERSION_GEQ_4_10

namespace SBL
{

  namespace IO
  {

    //! Views in VMD format a 3D sphere represented by the input 3D weighted point.
    template <class Dummy, class Kernel>
    class Molecular_view<T_VMD_viewer<Dummy>, CGAL::Weighted_point_3<Kernel> >
    {

    public:

      inline Molecular_view(T_VMD_viewer<Dummy>& viewer, const CGAL::Weighted_point_3<Kernel>& p)
      {
	double x = CGAL::to_double(p.point().x());
	double y = CGAL::to_double(p.point().y());
	double z = CGAL::to_double(p.point().z());
	double w = CGAL::sqrt(CGAL::to_double(p.weight()));
	viewer << "graphics top sphere {" << x << " " << y << " " << z << "} radius " << w << " resolution " << viewer.get_vertex_resolution()
	       << "\n";
      }
    };

    //! Views in PyMOL format a 3D sphere represented by the input 3D weighted point.
    template <class Dummy, class Kernel>
    class Molecular_view<T_PyMOL_viewer<Dummy>, CGAL::Weighted_point_3<Kernel> >
    {

    public:

      inline Molecular_view(T_PyMOL_viewer<Dummy>& viewer, const CGAL::Weighted_point_3<Kernel>& p)
      {
	double x = CGAL::to_double(p.point().x());
	double y = CGAL::to_double(p.point().y());
	double z = CGAL::to_double(p.point().z());
	double w = CGAL::sqrt(CGAL::to_double(p.weight()));
	viewer << "if cgolist == None:\n";
	viewer << "   cgolist = [COLOR, " << viewer.get_default_color().template get<0>() << ", " << viewer.get_default_color().template get<1>() << ", " << viewer.get_default_color().template get<2>() << "]\n";
	viewer << "cgolist.extend([SPHERE, " << x << ", " << y << ", " << z << ", " << w << "])\n";
      }
    };

    //! Views in VMD format a 3D segment represented by the two input 3D weighted points.
    template <class Dummy, class Kernel>
    class Molecular_view<T_VMD_viewer<Dummy>, std::pair<CGAL::Weighted_point_3<Kernel>, CGAL::Weighted_point_3<Kernel> > >
    {
      
    public:

      inline Molecular_view(T_VMD_viewer<Dummy>& viewer, const std::pair<CGAL::Weighted_point_3<Kernel>, CGAL::Weighted_point_3<Kernel> >& p)
      {
	Molecular_view<T_VMD_viewer<Dummy>, std::pair<typename Kernel::Point_3, typename Kernel::Point_3> >(viewer, std::make_pair(p.first.point(), p.second.point()));
      }
    };

    //! Views in PyMOL format a 3D segment represented by the two input 3D weighted points.
    template <class Dummy, class Kernel>
    class Molecular_view<T_PyMOL_viewer<Dummy>, std::pair<CGAL::Weighted_point_3<Kernel>, CGAL::Weighted_point_3<Kernel> > >
    {
      
    public:

      inline Molecular_view(T_PyMOL_viewer<Dummy>& viewer, const std::pair<CGAL::Weighted_point_3<Kernel>, CGAL::Weighted_point_3<Kernel> >& p)
      {
	Molecular_view<T_PyMOL_viewer<Dummy>, std::pair<typename Kernel::Point_3, typename Kernel::Point_3> >(viewer, std::make_pair(p.first.point(), p.second.point()));
      }
    };

    //! Views in VMD format a 3D triangle represented by the three input 3D weighted points.
    template <class Dummy, class Kernel>
    class Molecular_view<T_VMD_viewer<Dummy>, CGAL::Triple<CGAL::Weighted_point_3<Kernel>, CGAL::Weighted_point_3<Kernel>, CGAL::Weighted_point_3<Kernel> > >
    {

    public:

      inline Molecular_view(T_VMD_viewer<Dummy>& viewer, const CGAL::Triple<CGAL::Weighted_point_3<Kernel>, CGAL::Weighted_point_3<Kernel>, CGAL::Weighted_point_3<Kernel> >& p)
      {
	Molecular_view<T_VMD_viewer<Dummy>, CGAL::Triple<typename Kernel::Point_3, typename Kernel::Point_3, typename Kernel::Point_3> >(viewer, CGAL::make_triple(p.first.point(), p.second.point(), p.third.point()));
      }
    };

    //! Views in PyMOL format a 3D triangle represented by the three input 3D weighted points.
    template <class Dummy, class Kernel>
    class Molecular_view<T_PyMOL_viewer<Dummy>, CGAL::Triple<CGAL::Weighted_point_3<Kernel>, CGAL::Weighted_point_3<Kernel>, CGAL::Weighted_point_3<Kernel> > >
    {

    public:

      inline Molecular_view(T_PyMOL_viewer<Dummy>& viewer, const CGAL::Triple<CGAL::Weighted_point_3<Kernel>, CGAL::Weighted_point_3<Kernel>, CGAL::Weighted_point_3<Kernel> >& p)
      {
	Molecular_view<T_PyMOL_viewer<Dummy>, CGAL::Triple<typename Kernel::Point_3, typename Kernel::Point_3, typename Kernel::Point_3> >(viewer, CGAL::make_triple(p.first.point(), p.second.point(), p.third.point()));
      }
    }; 

  }//end namespace IO

}//end namespace SBL

#else
namespace SBL
{

  namespace IO
  {

    //! Views in VMD format a 3D sphere represented by the input 3D weighted point.
    template <class Dummy, class Point, class Weight>
    class Molecular_view<T_VMD_viewer<Dummy>, CGAL::Weighted_point<Point, Weight> >
    {

    public:

      inline Molecular_view(T_VMD_viewer<Dummy>& viewer, const CGAL::Weighted_point<Point, Weight>& p)
      {
	double x = CGAL::to_double(p.point().x());
	double y = CGAL::to_double(p.point().y());
	double z = CGAL::to_double(p.point().z());
	double w = CGAL::sqrt(CGAL::to_double(p.weight()));
	viewer << "graphics top sphere {" << x << " " << y << " " << z << "} radius " << w << " resolution " << viewer.get_vertex_resolution()
	       << "\n";
      }
    };

    //! Views in PyMOL format a 3D sphere represented by the input 3D weighted point.
    template <class Dummy, class Point, class Weight>
    class Molecular_view<T_PyMOL_viewer<Dummy>, CGAL::Weighted_point<Point, Weight> >
    {

    public:

      inline Molecular_view(T_PyMOL_viewer<Dummy>& viewer, const CGAL::Weighted_point<Point, Weight>& p)
      {
	double x = CGAL::to_double(p.point().x());
	double y = CGAL::to_double(p.point().y());
	double z = CGAL::to_double(p.point().z());
	double w = CGAL::sqrt(CGAL::to_double(p.weight()));
	viewer << "if cgolist == None:\n";
	viewer << "   cgolist = [COLOR, " << viewer.get_default_color().template get<0>() << ", " << viewer.get_default_color().template get<1>() << ", " << viewer.get_default_color().template get<2>() << "]\n";
	viewer << "cgolist.extend([SPHERE, " << x << ", " << y << ", " << z << ", " << w << "])\n";
      }
    };

    //! Views in VMD format a 3D segment represented by the two input 3D weighted points.
    template <class Dummy, class Point, class Weight>
    class Molecular_view<T_VMD_viewer<Dummy>, std::pair<CGAL::Weighted_point<Point, Weight>, CGAL::Weighted_point<Point, Weight> > >
    {
      
    public:

      inline Molecular_view(T_VMD_viewer<Dummy>& viewer, const std::pair<CGAL::Weighted_point<Point, Weight>, CGAL::Weighted_point<Point, Weight> >& p)
      {
	Molecular_view<T_VMD_viewer<Dummy>, std::pair<Point, Point> >(viewer, std::make_pair(p.first.point(), p.second.point()));
      }
    };

    //! Views in PyMOL format a 3D segment represented by the two input 3D weighted points.
    template <class Dummy, class Point, class Weight>
    class Molecular_view<T_PyMOL_viewer<Dummy>, std::pair<CGAL::Weighted_point<Point, Weight>, CGAL::Weighted_point<Point, Weight> > >
    {
      
    public:

      inline Molecular_view(T_PyMOL_viewer<Dummy>& viewer, const std::pair<CGAL::Weighted_point<Point, Weight>, CGAL::Weighted_point<Point, Weight> >& p)
      {
	Molecular_view<T_PyMOL_viewer<Dummy>, std::pair<Point, Point> >(viewer, std::make_pair(p.first.point(), p.second.point()));
      }
    };

    //! Views in VMD format a 3D triangle represented by the three input 3D weighted points.
    template <class Dummy, class Point, class Weight>
    class Molecular_view<T_VMD_viewer<Dummy>, CGAL::Triple<CGAL::Weighted_point<Point, Weight>, CGAL::Weighted_point<Point, Weight>, CGAL::Weighted_point<Point, Weight> > >
    {

    public:

      inline Molecular_view(T_VMD_viewer<Dummy>& viewer, const CGAL::Triple<CGAL::Weighted_point<Point, Weight>, CGAL::Weighted_point<Point, Weight>, CGAL::Weighted_point<Point, Weight> >& p)
      {
	Molecular_view<T_VMD_viewer<Dummy>, CGAL::Triple<Point, Point, Point> >(viewer, CGAL::make_triple(p.first.point(), p.second.point(), p.third.point()));
      }
    };

    //! Views in PyMOL format a 3D triangle represented by the three input 3D weighted points.
    template <class Dummy, class Point, class Weight>
    class Molecular_view<T_PyMOL_viewer<Dummy>, CGAL::Triple<CGAL::Weighted_point<Point, Weight>, CGAL::Weighted_point<Point, Weight>, CGAL::Weighted_point<Point, Weight> > >
    {

    public:

      inline Molecular_view(T_PyMOL_viewer<Dummy>& viewer, const CGAL::Triple<CGAL::Weighted_point<Point, Weight>, CGAL::Weighted_point<Point, Weight>, CGAL::Weighted_point<Point, Weight> >& p)
      {
	Molecular_view<T_PyMOL_viewer<Dummy>, CGAL::Triple<Point, Point, Point> >(viewer, CGAL::make_triple(p.first.point(), p.second.point(), p.third.point()));
      }
    }; 

  }//end namespace IO

}//end namespace SBL

#endif

#endif
