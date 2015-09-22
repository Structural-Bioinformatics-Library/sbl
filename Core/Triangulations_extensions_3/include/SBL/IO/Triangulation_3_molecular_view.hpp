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
#ifndef _SBL_GT_IO_TRIANGULATION_3_MOLECULAR_VIEW_HPP_
#define _SBL_GT_IO_TRIANGULATION_3_MOLECULAR_VIEW_HPP_

/** \file Triangulation_3_molecular_view.hpp
   \brief Viewer for simplices of a 3D triangulation in Molecular format.
   \author Frederic Cazals and Tom Dreyfus
   \details 
   <b>Namespace</b>: IO\n

   <b>Dependency level</b>: 2\n

   <b>Dependency list</b>:

   \li SBL/IO/Point_3_molecular_view.hpp
 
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

#ifndef _SBL_IO_POINT_3_MOLECULAR_VIEW_HPP_
#include <SBL/IO/Point_3_molecular_view.hpp>
#endif

namespace SBL
{

  namespace IO
  {

    //! Views in Molecular format the point represented by the input vertex of a 3D triangulation.
    template <class Viewer, class Gt, class Vb>
    class Molecular_view<Viewer, CGAL::Triangulation_vertex_base_3<Gt, Vb> >
    {
    public:
      inline Molecular_view(Viewer& viewer, const CGAL::Triangulation_vertex_base_3<Gt, Vb>& v)
      {
	Molecular_view<Viewer, typename Gt::Point_3>(viewer, v.point());
      }

      template <class InputIterator>
      inline Molecular_view(Viewer& viewer, const std::pair<InputIterator, InputIterator>& range)
      {
	for(InputIterator it = range.first; it != range.second; it++)
	  Molecular_view<Viewer, typename InputIterator::value_type>(viewer, *it);
      }
    };

    //! Views in Molecular format the point represented by the input vertex of a 3D triangulation (when info is attached).
    template <class Viewer, class Info, class Gt, class Vb>
    class Molecular_view<Viewer, CGAL::Triangulation_vertex_base_with_info_3<Info, Gt, Vb> >
    {
    public:
      inline Molecular_view(Viewer& viewer, const CGAL::Triangulation_vertex_base_with_info_3<Info, Gt, Vb>& v)
      {
	Molecular_view<Viewer, Vb>(viewer, v.point());
      }

      template <class InputIterator>
      inline Molecular_view(Viewer& viewer, const std::pair<InputIterator, InputIterator>& range)
      {
	for(InputIterator it = range.first; it != range.second; it++)
	  Molecular_view<Viewer, typename InputIterator::value_type>(viewer, *it);
      }
    };
 
    //! Views in Molecular format the segment represented by the input edge of a 3D triangulation.
    template <class Viewer, class Gt, class Cb, class Allocator, bool Const>
    class Molecular_view<Viewer, CGAL::Triple<CGAL::internal::CC_iterator<CGAL::Compact_container<CGAL::Triangulation_cell_base_3<Gt, Cb>, Allocator>, Const>, int, int> >
    {
    public:
      inline Molecular_view(Viewer& viewer, 
		      const CGAL::Triple<CGAL::internal::CC_iterator<CGAL::Compact_container<CGAL::Triangulation_cell_base_3<Gt, Cb>, Allocator>, Const>, int, int>& e)
      {
	Molecular_view<Viewer, std::pair<typename Gt::Point_3, typename Gt::Point_3> >(viewer, std::make_pair(e.first->vertex(e.second)->point(), e.first->vertex(e.third)->point()));
      }
    };

    //! Views in Molecular format the triangle represented by the input facet of a 3D triangulation.
    template <class Viewer, class Gt, class Cb, class Allocator, bool Const>
    class Molecular_view<Viewer, std::pair<CGAL::internal::CC_iterator<CGAL::Compact_container<CGAL::Triangulation_cell_base_3<Gt, Cb>, Allocator>, Const>, int> >
    {
    public:
      inline Molecular_view(Viewer& viewer, 
		      const std::pair<CGAL::internal::CC_iterator<CGAL::Compact_container<CGAL::Triangulation_cell_base_3<Gt, Cb>, Allocator>, Const>, int>& f)
      {
	Molecular_view<Viewer, CGAL::Triple<typename Gt::Point_3, typename Gt::Point_3, typename Gt::Point_3> >
	  (viewer, CGAL::make_triple(f.first->vertex((f.second + 1) % 4)->point(),
				     f.first->vertex((f.second + 2) % 4)->point(),
				     f.first->vertex((f.second + 3) % 4)->point()));
      }
    };


    //! Views in Molecular format the edges and facets of the input 3D triangulation.
    template <class Viewer, class Gt, class Tds>
    class Molecular_view<Viewer, CGAL::Triangulation_3<Gt, Tds>*>
    {
    public:
      inline Molecular_view(Viewer& viewer, CGAL::Triangulation_3<Gt, Tds>* triangulation)
      {
	for(typename CGAL::Triangulation_3<Gt, Tds>::Finite_edges_iterator it = triangulation->finite_edges_begin();
	    it != triangulation->finite_edges_end(); it++)
	  Molecular_view<Viewer, typename CGAL::Triangulation_3<Gt, Tds>::Edge>(viewer, *it);
	
	for(typename CGAL::Triangulation_3<Gt, Tds>::Finite_facets_iterator it = triangulation->finite_facets_begin();
	    it != triangulation->finite_facets_end(); it++)
	  Molecular_view<Viewer, typename CGAL::Triangulation_3<Gt, Tds>::Facet>(viewer, *it);
      }
    };

  }//end namespace IO

}//end namespace SBL

#endif
