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
#ifndef _SBL_GT_IO_REGULAR_TRIANGULATION_3_VMD_DRAW_HPP_
#define _SBL_GT_IO_REGULAR_TRIANGULATION_3_VMD_DRAW_HPP_

/** \file Regular_triangulation_3_VMD_draw.hpp
   \brief Drawer for simplices of a 3D regular triangulation in VMD format.
   \author Frederic Cazals and Tom Dreyfus
   \details 
   <b>Namespace</b>: IO\n

   <b>Dependency level</b>: 3\n

   <b>Dependency list</b>:

   \li SBL/IO/Triangulation_3_VMD_draw.hpp

   \li SBL/IO/Weighted_point_VMD_draw.hpp

   \li SBL/GT/Delaunay_triangulation_extension_3.hpp
 
   <b>External Dependency list</b> : 

   \li CGAL
*/

#ifndef _CGAL_REGULAR_TRIANGULATION_3_H_
#define _CGAL_REGULAR_TRIANGULATION_3_H_
#include <CGAL/Regular_triangulation_3.h>
#endif

#ifndef _SBL_GT_DELAUNAY_TRIANGULATION_EXTENSION_3_HPP_
#include <SBL/GT/Delaunay_triangulation_extension_3.hpp>
#endif

#ifndef _SBL_IO_TRIANGULATION_3_VMD_DRAW_HPP_
#include <SBL/IO/Triangulation_3_VMD_draw.hpp>
#endif

#ifndef _SBL_IO_WEIGHTED_POINT_VMD_DRAW_HPP_
#include <SBL/IO/Weighted_point_VMD_draw.hpp>
#endif

namespace SBL
{

  namespace IO
  {

    //! Draws in VMD format the segment represented by the input edge of a 3D regular triangulation.
    template <class Drawer, class Gt, class Cb, class Allocator, bool Const>
    class VMD_draw<Drawer, CGAL::Triple<CGAL::internal::CC_iterator<CGAL::Compact_container<CGAL::Regular_triangulation_cell_base_3<Gt, Cb>, Allocator>, Const>, int, int> >
    {
    public:
      inline VMD_draw(Drawer& drawer, 
		      const CGAL::Triple<CGAL::internal::CC_iterator<CGAL::Compact_container<CGAL::Regular_triangulation_cell_base_3<Gt, Cb>, Allocator>, Const>, int, int>& e)
      {
	VMD_draw<Drawer, std::pair<typename Gt::Point_3, typename Gt::Point_3> >(drawer, std::make_pair(e.first->vertex(e.second)->point(), e.first->vertex(e.third)->point()));
      }
    };

    //! Draws in VMD format the triangle represented by the input facet of a 3D triangulation.
    template <class Drawer, class Gt, class Cb, class Allocator, bool Const>
    class VMD_draw<Drawer, std::pair<CGAL::internal::CC_iterator<CGAL::Compact_container<CGAL::Regular_triangulation_cell_base_3<Gt, Cb>, Allocator>, Const>, int> >
    {
    public:
      inline VMD_draw(Drawer& drawer, 
		      const std::pair<CGAL::internal::CC_iterator<CGAL::Compact_container<CGAL::Regular_triangulation_cell_base_3<Gt, Cb>, Allocator>, Const>, int>& f)
      {
	VMD_draw<Drawer, CGAL::Triple<typename Gt::Point_3, typename Gt::Point_3, typename Gt::Point_3> >
	  (drawer, CGAL::make_triple(f.first->vertex((f.second + 1) % 4)->point(),
				     f.first->vertex((f.second + 2) % 4)->point(),
				     f.first->vertex((f.second + 3) % 4)->point()));
      }
    };


    //! Draws in VMD format the edges and facets of the input 3D regular triangulation.
    template <class Drawer, class Gt, class Tds>
    class VMD_draw<Drawer, CGAL::Regular_triangulation_3<Gt, Tds>*>
    {
    public:
      inline VMD_draw(Drawer& drawer, const CGAL::Regular_triangulation_3<Gt, Tds>* triangulation)
      {
	for(typename CGAL::Regular_triangulation_3<Gt, Tds>::Finite_edges_iterator it = triangulation->finite_edges_begin();
	    it != triangulation->finite_edges_end(); it++)
	  VMD_draw<Drawer, typename CGAL::Regular_triangulation_3<Gt, Tds>::Edge>(drawer, *it);
	
	for(typename CGAL::Regular_triangulation_3<Gt, Tds>::Finite_facets_iterator it = triangulation->finite_facets_begin();
	    it != triangulation->finite_facets_end(); it++)
	  VMD_draw<Drawer, typename CGAL::Regular_triangulation_3<Gt, Tds>::Facet>(drawer, *it);
      }
    };

    //! Draws in VMD format the facet dual of the input edge of the input 3D regular triangulation.
    template <class Drawer, class Gt, class Tds>
    class VMD_draw<Drawer, std::pair<const CGAL::Regular_triangulation_3<Gt, Tds>*, typename CGAL::Regular_triangulation_3<Gt, Tds>::Edge> >
    {
    public:
      inline VMD_draw(Drawer& drawer, 
		      const std::pair<const CGAL::Regular_triangulation_3<Gt, Tds>*, typename CGAL::Regular_triangulation_3<Gt, Tds>::Edge>& edge_dual)
      {	
	std::list<typename Gt::Point_3> lpoints;
	bool is_infinite;
	typename SBL::GT::T_Delaunay_triangulation_extension_3<CGAL::Regular_triangulation_3<Gt, Tds> >::Get_dual_of_edge(*edge_dual.first)
	  (edge_dual.second, is_infinite, std::back_inserter(lpoints));

	if(is_infinite)
	  {
	    typename std::list<typename Gt::Point_3>::iterator pos = lpoints.begin();
	    pos++;
	    typename CGAL::Regular_triangulation_3<Gt, Tds>::Cell_circulator it = edge_dual.first->incident_cells(edge_dual.second);
	    it++;
	    typename CGAL::Regular_triangulation_3<Gt, Tds>::Cell_circulator end = edge_dual.first->incident_cells(edge_dual.second);
	    if(it == end)
	      return;

	    do
	      {
		if(!edge_dual.first->is_infinite(it))
		  {
		    it++;
		    pos++;
		    continue;
		  }
	    
		typename CGAL::Regular_triangulation_3<Gt, Tds>::Cell_circulator 
		  cell = it; cell--;
		if(edge_dual.first->is_infinite(cell))
		  std::advance(cell, 2);
	    
		bool is_infinite_f;
		typename SBL::GT::T_Delaunay_triangulation_extension_3<CGAL::Regular_triangulation_3<Gt, Tds> >::Get_dual_of_facet::Dual_type D = 
		  typename SBL::GT::T_Delaunay_triangulation_extension_3<CGAL::Regular_triangulation_3<Gt, Tds> >::Get_dual_of_facet(*edge_dual.first)
		  (typename SBL::GT::T_Delaunay_triangulation_extension_3<CGAL::Regular_triangulation_3<Gt, Tds> >::Facet
		   (cell, cell->index(it)), is_infinite_f);
		assert(is_infinite_f);

		pos = lpoints.insert(pos,
				     typename Gt::Point_3
				     (D.ray.source().x() + D.ray.to_vector().x()*
				      drawer.get_infinite_factor(),
				      D.ray.source().y() + D.ray.to_vector().y()*
				      drawer.get_infinite_factor(),
				      D.ray.source().z() + D.ray.to_vector().z()*
				      drawer.get_infinite_factor()));
	    
		it++;
		pos++;
	      }
	    while(it != end);
	  }//end inserting infinite points

    
	std::vector<typename Gt::Point_3> points(lpoints.begin(), lpoints.end());
	for(unsigned i = 2; i < points.size(); i++)
	  {
	    double x1 = CGAL::to_double(points[0].x());
	    double x2 = CGAL::to_double(points[i-1].x());
	    double x3 = CGAL::to_double(points[i].x());
	    double y1 = CGAL::to_double(points[0].y());
	    double y2 = CGAL::to_double(points[i-1].y());
	    double y3 = CGAL::to_double(points[i].y());
	    double z1 = CGAL::to_double(points[0].z());
	    double z2 = CGAL::to_double(points[i-1].z());
	    double z3 = CGAL::to_double(points[i].z());
	    drawer << "graphics top triangle {" 
		   << x1 << " " << y1 << " " << z1 << "} {" 
		   << x2 << " " << y2 << " " << z2 << "} {" 
		   << x3 << " " << y3 << " " << z3 << "}\n";
	  }
      }
      
      template <class InputIterator>
      inline VMD_draw(Drawer& drawer, const std::pair<InputIterator, InputIterator>& range)
      {	
	for(InputIterator it = range.first; it != range.second; it++)
	  drawer << *it;
      }
    };

    //! Draws in VMD format the edge dual of the input facet of the input 3D regular triangulation.
    template <class Drawer, class Gt, class Tds>
    class VMD_draw<Drawer, std::pair<const CGAL::Regular_triangulation_3<Gt, Tds>*, typename CGAL::Regular_triangulation_3<Gt, Tds>::Facet> >
    {
    public:
      inline VMD_draw(Drawer& drawer, 
		      const std::pair<const CGAL::Regular_triangulation_3<Gt, Tds>*, typename CGAL::Regular_triangulation_3<Gt, Tds>::Facet>& facet_dual)
      {	
	bool is_infinite;
	typename SBL::GT::T_Delaunay_triangulation_extension_3<CGAL::Regular_triangulation_3<Gt, Tds> >::Get_dual_of_facet::Dual_type D = 
	  typename SBL::GT::T_Delaunay_triangulation_extension_3<CGAL::Regular_triangulation_3<Gt, Tds> >::Get_dual_of_facet(*facet_dual.first)
	  (facet_dual.second, is_infinite);
	double x1, y1, z1, x2, y2, z2;

	if(is_infinite)
	  {
	    x1 = CGAL::to_double(D.ray.source().x());
	    y1 = CGAL::to_double(D.ray.source().y());
	    z1 = CGAL::to_double(D.ray.source().z());
	    x2 = CGAL::to_double(D.ray.source().x()) + 
	      CGAL::to_double(D.ray.to_vector().x())*drawer.get_infinite_factor();
	    y2 = CGAL::to_double(D.ray.source().y()) + 
	      CGAL::to_double(D.ray.to_vector().y())*drawer.get_infinite_factor();
	    z2 = CGAL::to_double(D.ray.source().z()) + 
	      CGAL::to_double(D.ray.to_vector().z())*drawer.get_infinite_factor();
	  }
	else
	  {
	    x1 = CGAL::to_double(D.segment.source().x());
	    y1 = CGAL::to_double(D.segment.source().y());
	    z1 = CGAL::to_double(D.segment.source().z());
	    x2 = CGAL::to_double(D.segment.target().x());
	    y2 = CGAL::to_double(D.segment.target().y());
	    z2 = CGAL::to_double(D.segment.target().z());
	      
	  }
	drawer << "graphics top cylinder {" 
	       << x1 << " " << y1 << " " << z1 << "} {" 
	       << x2 << " " << y2 << " " << z2 
	       << "} radius " << drawer.get_edge_radius() << "\n";
      }
      
      template <class InputIterator>
      inline VMD_draw(Drawer& drawer, const std::pair<InputIterator, InputIterator>& range)
      {	
	for(InputIterator it = range.first; it != range.second; it++)
	  drawer << *it;
      }
    };

  }//end namespace IO

}//end namespace SBL

#endif
