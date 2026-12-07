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
#ifndef _SBL_IO_SPHERE_3_MOLECULAR_VIEW_HPP_
#define _SBL_IO_SPHERE_3_MOLECULAR_VIEW_HPP_

/** \file Sphere_3_molecular_view.hpp
   \brief View a 3D sphere.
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

#ifndef _CGAL_SPHERE_3_H_
#define _CGAL_SPHERE_3_H_
#include <CGAL/Sphere_3.h>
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

    //! Views in VMD format a 3D sphere..
    template <class Dummy, class K>
    class Molecular_view<T_VMD_viewer<Dummy>, CGAL::Sphere_3<K> >
    {

    public:

      inline Molecular_view(T_VMD_viewer<Dummy>& viewer, const CGAL::Sphere_3<K>& S)
      {
	double x = CGAL::to_double(S.center().x());
	double y = CGAL::to_double(S.center().y());
	double z = CGAL::to_double(S.center().z());
	double w = CGAL::sqrt(CGAL::to_double(S.squared_radius()));
	viewer << "graphics top sphere {" << x << " " << y << " " << z << "} radius " << w << " resolution " << viewer.get_vertex_resolution()
	       << "\n";
      }
    };


    //! Views in PyMOL format a 3D sphere..
    template <class Dummy, class K>
    class Molecular_view<T_PyMOL_viewer<Dummy>, CGAL::Sphere_3<K> >
    {

    public:

      inline Molecular_view(T_PyMOL_viewer<Dummy>& viewer, const CGAL::Sphere_3<K>& S)
      {
	double x = CGAL::to_double(S.center().x());
	double y = CGAL::to_double(S.center().y());
	double z = CGAL::to_double(S.center().z());
	double w = CGAL::sqrt(CGAL::to_double(S.squared_radius()));
	// cgolist is initialized to [] by the viewer: always append the colored sphere
	// (spheres were previously only added when cgolist was None, i.e. never).
	viewer << "cgolist.extend([COLOR, " << viewer.get_default_color().template get<0>() << ", " << viewer.get_default_color().template get<1>() << ", " << viewer.get_default_color().template get<2>()
	       << ", SPHERE, " << x << ", " << y << ", " << z << ", " << w << "])\n";
      }
    };
    
    //! Views in ChimeraX format a 3D sphere.
    template <class Dummy, class K>
    class Molecular_view<T_ChimeraX_viewer<Dummy>, CGAL::Sphere_3<K> >
    {
    public:
      inline Molecular_view(T_ChimeraX_viewer<Dummy>& viewer, const CGAL::Sphere_3<K>& S)
      {
        viewer.add_sphere(CGAL::to_double(S.center().x()), CGAL::to_double(S.center().y()), CGAL::to_double(S.center().z()),
                          CGAL::sqrt(CGAL::to_double(S.squared_radius())));
      }
    };


  }//end namespace IO
  
}//end namespace SBL

#endif
