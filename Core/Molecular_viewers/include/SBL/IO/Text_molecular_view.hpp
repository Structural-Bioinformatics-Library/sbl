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
#ifndef _SBL_IO_TEXT_MOLECULAR_VIEW_HPP_
#define _SBL_IO_TEXT_MOLECULAR_VIEW_HPP_

/** \file Text_molecular_view.hpp
   \brief View a text.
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
    template <class Dummy, class K>
    class Molecular_view<T_VMD_viewer<Dummy>, std::pair<std::string, CGAL::Point_3<K> > >
    {

    public:

      inline Molecular_view(T_VMD_viewer<Dummy>& viewer, const std::pair<std::string, CGAL::Point_3<K> >& p)
      {
    	double x = CGAL::to_double(p.second.x());
    	double y = CGAL::to_double(p.second.y());
    	double z = CGAL::to_double(p.second.z());
    	viewer << "draw text {" << x << " " << y << " " << z << "} \"" << p.first << "\"" << "\n";
      }
    };

    template <class Dummy, class K>
    class Molecular_view<T_PyMOL_viewer<Dummy>, std::pair<std::string, CGAL::Point_3<K> > >
    {
    public:
      inline Molecular_view(T_PyMOL_viewer<Dummy>& viewer, const std::pair<std::string, CGAL::Point_3<K> >& p)
      {
        double x = CGAL::to_double(p.second.x());
        double y = CGAL::to_double(p.second.y());
        double z = CGAL::to_double(p.second.z());
        
        // Store label information for post-processing (no CGO markers)
        static unsigned label_count = 0;
        label_count++;
        std::string label_var = "_text_labels_" + std::to_string(label_count);
        
        viewer << label_var << " = ('" << p.first << "', [" << x << ", " << y << ", " << z << "])\n";
        viewer << "if '_all_text_labels' not in globals(): _all_text_labels = []\n";
        viewer << "_all_text_labels.append(" << label_var << ")\n";
      }
    };

    //! Views in ChimeraX format a text label at a 3D position.
    template <class Dummy, class K>
    class Molecular_view<T_ChimeraX_viewer<Dummy>, std::pair<std::string, CGAL::Point_3<K> > >
    {
    public:
      inline Molecular_view(T_ChimeraX_viewer<Dummy>& viewer, const std::pair<std::string, CGAL::Point_3<K> >& p)
      {
        viewer.add_label(p.first, CGAL::to_double(p.second.x()), CGAL::to_double(p.second.y()), CGAL::to_double(p.second.z()));
      }
    };


  }//end namespace IO

}//end namespace SBL

#endif
