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
#ifndef _SBL_IO_POINT_3_MOLECULAR_VIEW_HPP_
#define _SBL_IO_POINT_3_MOLECULAR_VIEW_HPP_

/** \file Point_3_molecular_view.hpp
   \brief View a 3D point.
   \details 
   <b>Namespace</b>: IO\n

   <b>Dependency level</b>: 2\n

   <b>Dependency list</b>:

   \li SBL/IO/Molecular_view.hpp

   \li SBL/IO/VMD_viewer.hpp

   \li SBL/IO/PyMOL_viewer.hpp

   \li SBL/IO/ChimeraX_viewer.hpp
 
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

#ifndef _SBL_IO_MOLECULAR_VIEW_HPP_
#include <SBL/IO/Molecular_view.hpp>
#endif

#ifndef _SBL_IO_VMD_VIEWER_HPP_
#include <SBL/IO/VMD_viewer.hpp>
#endif

#ifndef _SBL_IO_PYMOL_VIEWER_HPP_
#include <SBL/IO/PyMOL_viewer.hpp>
#endif

#ifndef _SBL_IO_CHIMERAX_VIEWER_HPP_
#include <SBL/IO/ChimeraX_viewer.hpp>
#endif

namespace SBL
{

  namespace IO
  {

    //! Views a 3D point in VMD format.
    template <class Dummy, class K>
    class Molecular_view<T_VMD_viewer<Dummy>, CGAL::Point_3<K> >
    {

    public:

      inline Molecular_view(T_VMD_viewer<Dummy>& viewer, const CGAL::Point_3<K>& p)
      {
	double x = CGAL::to_double(p.x());
	double y = CGAL::to_double(p.y());
	double z = CGAL::to_double(p.z());
	viewer << "graphics top point {" << x << " " << y << " " << z << "}\n";
      }
    };

    //! Views a 3D point in PyMOL format.
    template <class Dummy, class K>
    class Molecular_view<T_PyMOL_viewer<Dummy>, CGAL::Point_3<K> >
    {

    public:

      inline Molecular_view(T_PyMOL_viewer<Dummy>& viewer, const CGAL::Point_3<K>& p)
      {
	double x = CGAL::to_double(p.x());
	double y = CGAL::to_double(p.y());
	double z = CGAL::to_double(p.z());
	viewer << "if cgolist == None:\n";
	viewer << "   cgolist = [BEGIN, POINTS, COLOR, " << viewer.get_default_color().template get<0>() << ", " << viewer.get_default_color().template get<1>() << ", " << viewer.get_default_color().template get<2>() << ", VERTEX, " << x << ", " << y << ", " << z << ", END]\n";
	viewer << "else:\n";
	viewer << "   cgolist.extend([BEGIN, POINTS, COLOR, " << viewer.get_default_color().template get<0>() << ", " << viewer.get_default_color().template get<1>() << ", " << viewer.get_default_color().template get<2>() << ", VERTEX, " << x << ", " << y << ", " << z << ", END])\n";
      }
    };

    //! Views a 3D segment in VMD format.
    template <class Dummy, class K>
    class Molecular_view<T_VMD_viewer<Dummy>, std::pair<CGAL::Point_3<K>, CGAL::Point_3<K> > >
    {

    public:

      inline Molecular_view(T_VMD_viewer<Dummy>& viewer, const std::pair<CGAL::Point_3<K>, CGAL::Point_3<K> >& p)
      {
    	double x1 = CGAL::to_double(p.first.x());
    	double y1 = CGAL::to_double(p.first.y());
    	double z1 = CGAL::to_double(p.first.z());
    	double y2 = CGAL::to_double(p.second.y());
    	double x2 = CGAL::to_double(p.second.x());
    	double z2 = CGAL::to_double(p.second.z());
    	viewer << "graphics top cylinder {" << x1 << " " << y1 << " " << z1 << "} {" << x2 << " " << y2 << " " << z2 << "} radius " << viewer.get_edge_radius() << "\n";
      }
    };

    //! Views a 3D segment in PyMOL format.
    template <class Dummy, class K>
    class Molecular_view<T_PyMOL_viewer<Dummy>, std::pair<CGAL::Point_3<K>, CGAL::Point_3<K> > >
    {

    public:

      inline Molecular_view(T_PyMOL_viewer<Dummy>& viewer, const std::pair<CGAL::Point_3<K>, CGAL::Point_3<K> >& p)
      {
    	double x1 = CGAL::to_double(p.first.x());
    	double y1 = CGAL::to_double(p.first.y());
    	double z1 = CGAL::to_double(p.first.z());
    	double y2 = CGAL::to_double(p.second.y());
    	double x2 = CGAL::to_double(p.second.x());
    	double z2 = CGAL::to_double(p.second.z());
	viewer << "if cgolist == None:\n";
	viewer << "   cgolist = [BEGIN, LINES, COLOR, " << viewer.get_default_color().template get<0>() << ", " << viewer.get_default_color().template get<1>() << ", " << viewer.get_default_color().template get<2>() << ", VERTEX, " << x1 << ", " << y1 << ", " << z1 << ", VERTEX, " << x2 << ", " << y2 << ", " << z2 << ", END]\n";
	viewer << "else:\n";
	viewer << "   cgolist.extend([BEGIN, LINES, COLOR, " << viewer.get_default_color().template get<0>() << ", " << viewer.get_default_color().template get<1>() << ", " << viewer.get_default_color().template get<2>() << ", VERTEX, " << x1 << ", " << y1 << ", " << z1 << ", VERTEX, " << x2 << ", " << y2 << ", " << z2 << ", END])\n";
      }
    };

    //! Views a 3D triangle in VMD format.
    template <class Dummy, class K>
    class Molecular_view<T_VMD_viewer<Dummy>, CGAL::Triple<CGAL::Point_3<K>, CGAL::Point_3<K>, CGAL::Point_3<K> > >
    {

    public:

      inline Molecular_view(T_VMD_viewer<Dummy>& viewer, const CGAL::Triple<CGAL::Point_3<K>, CGAL::Point_3<K>, CGAL::Point_3<K> >& p)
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
	viewer << "graphics top triangle {" 
	       << x1 << " " << y1 << " " << z1 << "} {" 
	       << x2 << " " << y2 << " " << z2 << "} {" 
	       << x3 << " " << y3 << " " << z3 << "}"  << "\n";
      }
    };

    //! Views a 3D triangle in PyMOL format.
    template <class Dummy, class K>
    class Molecular_view<T_PyMOL_viewer<Dummy>, CGAL::Triple<CGAL::Point_3<K>, CGAL::Point_3<K>, CGAL::Point_3<K> > >
    {

    public:

      inline Molecular_view(T_PyMOL_viewer<Dummy>& viewer, const CGAL::Triple<CGAL::Point_3<K>, CGAL::Point_3<K>, CGAL::Point_3<K> >& p)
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
	viewer << "if cgolist == None:\n";
	viewer << "   cgolist = [BEGIN, TRIANGLES, COLOR, " << viewer.get_default_color().template get<0>() << ", " << viewer.get_default_color().template get<1>() << ", " << viewer.get_default_color().template get<2>() << ", VERTEX, " << x1 << ", " << y1 << ", " << z1 << ", VERTEX, " << x2 << ", " << y2 << ", " << z2 << ", VERTEX, " << x3 << ", " << y3 << ", " << z3 << ", END]\n";
	viewer << "else:\n";
	viewer << "   cgolist.extend([BEGIN, TRIANGLES, COLOR, " << viewer.get_default_color().template get<0>() << ", " << viewer.get_default_color().template get<1>() << ", " << viewer.get_default_color().template get<2>() << ", VERTEX, " << x1 << ", " << y1 << ", " << z1 << ", VERTEX, " << x2 << ", " << y2 << ", " << z2 << ", VERTEX, " << x3 << ", " << y3 << ", " << z3 << ", END])\n";
      }
    };

    //! Views a 3D point in ChimeraX format (a small sphere).
    template <class Dummy, class K>
    class Molecular_view<T_ChimeraX_viewer<Dummy>, CGAL::Point_3<K> >
    {
    public:
      inline Molecular_view(T_ChimeraX_viewer<Dummy>& viewer, const CGAL::Point_3<K>& p)
      {
        viewer.add_sphere(CGAL::to_double(p.x()), CGAL::to_double(p.y()), CGAL::to_double(p.z()), viewer.get_vertex_radius());
      }
    };

    //! Views a 3D segment in ChimeraX format (a cylinder).
    template <class Dummy, class K>
    class Molecular_view<T_ChimeraX_viewer<Dummy>, std::pair<CGAL::Point_3<K>, CGAL::Point_3<K> > >
    {
    public:
      inline Molecular_view(T_ChimeraX_viewer<Dummy>& viewer, const std::pair<CGAL::Point_3<K>, CGAL::Point_3<K> >& p)
      {
        viewer.add_cylinder(CGAL::to_double(p.first.x()), CGAL::to_double(p.first.y()), CGAL::to_double(p.first.z()),
                            CGAL::to_double(p.second.x()), CGAL::to_double(p.second.y()), CGAL::to_double(p.second.z()),
                            viewer.get_edge_radius());
      }
    };

    //! Views a 3D triangle in ChimeraX format.
    template <class Dummy, class K>
    class Molecular_view<T_ChimeraX_viewer<Dummy>, CGAL::Triple<CGAL::Point_3<K>, CGAL::Point_3<K>, CGAL::Point_3<K> > >
    {
    public:
      inline Molecular_view(T_ChimeraX_viewer<Dummy>& viewer, const CGAL::Triple<CGAL::Point_3<K>, CGAL::Point_3<K>, CGAL::Point_3<K> >& p)
      {
        viewer.add_triangle(CGAL::to_double(p.first.x()), CGAL::to_double(p.first.y()), CGAL::to_double(p.first.z()),
                            CGAL::to_double(p.second.x()), CGAL::to_double(p.second.y()), CGAL::to_double(p.second.z()),
                            CGAL::to_double(p.third.x()), CGAL::to_double(p.third.y()), CGAL::to_double(p.third.z()));
      }
    };


  }//end namespace IO

}//end namespace SBL

#endif
