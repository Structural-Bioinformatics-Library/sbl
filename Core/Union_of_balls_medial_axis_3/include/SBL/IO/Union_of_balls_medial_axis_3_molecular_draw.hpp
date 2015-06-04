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
#ifndef _SBL_IO_UNION_OF_BALLS_MEDIAL_AXIS_3_MOLECULAR_DRAW_HPP_
#define _SBL_IO_UNION_OF_BALLS_MEDIAL_AXIS_3_MOLECULAR_DRAW_HPP_

/** \file Union_of_balls_medial_axis_3_molecular_draw.hpp
   \brief Molecular draw for the medial-axis of a union of 3D balls
   \author Frederic Cazals and Tom Dreyfus
   \details 
   <b>Namespace</b>: IO\n

   <b>Dependency level</b>: 4\n

   <b>Dependency list</b>:
 
   <b>External Dependency list</b> : 

   \li CGAL
*/

#ifndef _SBL_GT_UNION_OF_BALLS_MEDIAL_AXIS_3_DATA_STRUCTURE_HPP_
#include <SBL/GT/Union_of_balls_medial_axis_3_data_structure.hpp>
#endif

#ifndef _SBL_IO_ALPHA_COMPLEX_3_MOLECULAR_DRAW_HPP_
#include <SBL/IO/Alpha_complex_3_molecular_draw.hpp>
#endif

#ifndef _SBL_IO_SPHERE_3_MOLECULAR_DRAW_HPP_
#include <SBL/IO/Sphere_3_molecular_draw.hpp>
#endif

namespace SBL
{

  namespace IO
  {

    template <class Drawer, class WeightedAlphaComplex3, class NTBoundary, class HalfedgeDSBase>  
    class Molecular_draw<Drawer, SBL::GT::T_Union_of_balls_medial_axis_3_data_structure<WeightedAlphaComplex3, NTBoundary, HalfedgeDSBase>*>
    {

    public:

      typedef typename SBL::GT::T_Union_of_balls_medial_axis_3_data_structure<WeightedAlphaComplex3, NTBoundary, HalfedgeDSBase>::Vertex_handle Vertex_handle;
      typedef typename SBL::GT::T_Union_of_balls_medial_axis_3_data_structure<WeightedAlphaComplex3, NTBoundary, HalfedgeDSBase>::Halfedge_handle Halfedge_handle;
      typedef typename SBL::GT::T_Union_of_balls_medial_axis_3_data_structure<WeightedAlphaComplex3, NTBoundary, HalfedgeDSBase>::Halfedge_iterator Halfedge_iterator;
      typedef typename SBL::GT::T_Union_of_balls_medial_axis_3_data_structure<WeightedAlphaComplex3, NTBoundary, HalfedgeDSBase>::Face_iterator Face_iterator;
      typedef typename WeightedAlphaComplex3::Gt::Bare_point Point_3;

      inline Molecular_draw(Drawer& drawer, SBL::GT::T_Union_of_balls_medial_axis_3_data_structure<WeightedAlphaComplex3, NTBoundary, HalfedgeDSBase>* M)
      {

	//Draw the halfedges:
	for(Halfedge_iterator it = M->halfedges_begin(); it != M->halfedges_end(); it++)
	  {
	    Point_3 p(CGAL::to_double(it->vertex()->get_maximal_sphere().center().x()),
		      CGAL::to_double(it->vertex()->get_maximal_sphere().center().y()),
		      CGAL::to_double(it->vertex()->get_maximal_sphere().center().z()));
	    Point_3 q(CGAL::to_double(it->opposite()->vertex()->get_maximal_sphere().center().x()),
		      CGAL::to_double(it->opposite()->vertex()->get_maximal_sphere().center().y()),
		      CGAL::to_double(it->opposite()->vertex()->get_maximal_sphere().center().z()));
	    Molecular_draw<Drawer, std::pair<Point_3, Point_3> >(drawer, std::make_pair(p, q));
	  }

	//Draw the faces:
	for(Face_iterator it = M->faces_begin(); it != M->faces_end(); it++)
	  this->draw_face(drawer, it->vertices_begin(), it->vertices_end());
	
      }

	//internal

      private:

      template <class InputIterator>
      void draw_face(Drawer& drawer, InputIterator begin, InputIterator end)const
      {
	if(std::distance(begin, end) < 3)
	  return;

	InputIterator it = begin;
	Point_3 p(CGAL::to_double((*it)->get_maximal_sphere().center().x()),
		  CGAL::to_double((*it)->get_maximal_sphere().center().y()),
		  CGAL::to_double((*it)->get_maximal_sphere().center().z()));
	it++;
	InputIterator next = it;
	next++;
	for(; it != end && next != end; it++)
	  {
	    Point_3 q(CGAL::to_double((*it)->get_maximal_sphere().center().x()),
		      CGAL::to_double((*it)->get_maximal_sphere().center().y()),
		      CGAL::to_double((*it)->get_maximal_sphere().center().z()));
	    Point_3 r(CGAL::to_double((*next)->get_maximal_sphere().center().x()),
		      CGAL::to_double((*next)->get_maximal_sphere().center().y()),
		      CGAL::to_double((*next)->get_maximal_sphere().center().z()));
	    Molecular_draw<Drawer, CGAL::Triple<Point_3, Point_3, Point_3> >(drawer, CGAL::make_triple(p, q, r));
	    next++;
	  }
      }

    };

  }//end namespace IO

}//end namespace SBL

#endif
