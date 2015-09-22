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
#ifndef _SBL_IO_UNION_OF_BALLS_BOUNDARY_3_MOLECULAR_VIEW_HPP_
#define _SBL_IO_UNION_OF_BALLS_BOUNDARY_3_MOLECULAR_VIEW_HPP_

/** \file Union_of_balls_boundary_3_molecular_view.hpp
   \brief Enriched boundary of 3D balls  with molecular view.
   \author Frederic Cazals and Tom Dreyfus
   \details 
   <b>Namespace</b>: IO\n

   <b>Dependency level</b>: 4\n

   <b>Dependency list</b>:

   <b>External Dependency list</b> : 

   \li CGAL
*/

#ifndef _SBL_GT_UNION_OF_BALLS_BOUNDARY_3_DATA_STRUCTURE_HPP_
#include <SBL/GT/Union_of_balls_boundary_3_data_structure.hpp>
#endif

#ifndef _SBL_IO_TRIANGULAIOTN_3_MOLECULAR_VIEW_HPP_
#include <SBL/IO/Triangulation_3_molecular_view.hpp>
#endif

#ifndef  _CGAL_EXACT_SPHERICAL_KERNEL_3_H_
#define  _CGAL_EXACT_SPHERICAL_KERNEL_3_H_
#include <CGAL/Exact_spherical_kernel_3.h>
#endif

#ifndef _SBL_GT_SPHERICAL_KERNEL_EXTENSION_3_HPP_
#include <SBL/GT/Spherical_kernel_extension_3.hpp>
#endif


namespace SBL
{

  namespace IO
  {

    template <class Viewer, class WeightedAlphaComplex3, bool IS_CCW, class HalfedgeDSBase>
    class Molecular_view<Viewer, std::pair<const SBL::GT::T_Union_of_balls_boundary_3_data_structure<WeightedAlphaComplex3, IS_CCW, HalfedgeDSBase>*,
					   typename SBL::GT::T_Union_of_balls_boundary_3_data_structure<WeightedAlphaComplex3, IS_CCW, HalfedgeDSBase>::Halfedge_handle> >
    {

    private:

      //! 3D geometric kernel with interval arithmetics.
      typedef CGAL::Simple_cartesian<double>                             K;

#ifndef NDEBUG
      //! Geometric kernel for computations over a 3D sphere with interval arithmetics.
      typedef CGAL::Exact_spherical_kernel_3                             Spherical_kernel;
#else
      typedef CGAL::Simple_cartesian<double>                             KE;

      //! Kernel for algebraic computations over a 3D sphere with interval arithmetics.
      typedef CGAL::Algebraic_kernel_for_spheres_2_3<typename KE::FT>     AK;

      //! Geometric kernel for computations over a 3D sphere with interval arithmetics.
      typedef CGAL::Spherical_kernel_3<KE, AK>               Spherical_kernel;
#endif

      typedef typename Spherical_kernel::Circular_arc_3      Circular_arc_3;

      typedef typename Spherical_kernel::Sphere_3            Sphere_3;
     
      typedef typename Spherical_kernel::Root_of_2           Root_of_2;
     
      typedef typename K::FT                                 FT;

      typedef typename K::Point_3                            Point_3;

      typedef typename K::Vector_3                           Vector_3; 

      typedef SBL::GT::T_Spherical_kernel_extension_3
      <Spherical_kernel>                                     Extension;

      typedef typename Extension::Is_largest_circular_arc_3  Is_largest_circular_arc_3;

    public:

      inline Molecular_view(Viewer& viewer, 
			    const std::pair<const SBL::GT::T_Union_of_balls_boundary_3_data_structure<WeightedAlphaComplex3, IS_CCW, HalfedgeDSBase>*,
			    typename SBL::GT::T_Union_of_balls_boundary_3_data_structure<WeightedAlphaComplex3, IS_CCW, HalfedgeDSBase>::Halfedge_handle>& p)
      {
	if(p.second->is_degenerated())
	  return;

	Circular_arc_3 C = p.first->template get_circular_arc<Spherical_kernel>(p.second);

	Point_3 s(CGAL::to_double(C.source().x()), CGAL::to_double(C.source().y()), CGAL::to_double(C.source().z()));
	Point_3 t(CGAL::to_double(C.target().x()), CGAL::to_double(C.target().y()), CGAL::to_double(C.target().z()));
	Point_3 c(CGAL::to_double(C.center().x()), CGAL::to_double(C.center().y()), CGAL::to_double(C.center().z()));

      //angle between the two vectors defining the circular arc
	FT cosine = (s.x() - c.x())*(t.x() - c.x()) + (s.y() - c.y())*(t.y() - c.y()) + (s.z() - c.z())*(t.z() - c.z());
       	cosine /= CGAL::to_double(C.supporting_circle().squared_radius());
	FT angle = std::acos(CGAL::to_double(cosine));
	if(p.second->is_full_circle() || p.second->is_degenerated_full_circle())
	  angle = 2*CGAL_PI;
	
	CGAL::Sign sign = Is_largest_circular_arc_3()(p.first->template get_circular_arc<Spherical_kernel>(p.second),
						      p.first->template get_supporting_sphere<Spherical_kernel>(p.second->face()),
						      p.first->template get_supporting_sphere<Spherical_kernel>(p.second->opposite()->face()));
	if((sign == CGAL::NEGATIVE) == (angle < CGAL_PI))
	  angle = 2*CGAL_PI - angle;

	if(angle == 0)
	  return;

	//Vector normal to the plane containing the circular arc
	Vector_3 V(CGAL::to_double(C.supporting_plane().a()),
		   CGAL::to_double(C.supporting_plane().b()),
		   CGAL::to_double(C.supporting_plane().c()));
	if(V.squared_length() == 0)
	  return;
	V = V / CGAL::sqrt(V.squared_length());

	FT new_cos = std::cos(CGAL::to_double(angle)/viewer.get_circle_resolution());
	FT new_sin = std::sin(CGAL::to_double(angle)/viewer.get_circle_resolution());
	
	//Rotation matrix on the circular arc
	CGAL::Aff_transformation_3<K> 
	  R(V.x()*V.x() + new_cos*(1 - V.x()*V.x()), 
	    V.x()*V.y()*(1 - new_cos) - V.z()*new_sin,
	    V.x()*V.z()*(1 - new_cos) + V.y()*new_sin,
	    0.,
	    V.x()*V.y()*(1 - new_cos) + V.z()*new_sin,
	    V.y()*V.y() + new_cos*(1 - V.y()*V.y()), 
	    V.y()*V.z()*(1 - new_cos) - V.x()*new_sin,
	    0.,
	    V.x()*V.z()*(1 - new_cos) - V.y()*new_sin,
	    V.y()*V.z()*(1 - new_cos) + V.x()*new_sin,
	    V.z()*V.z() + new_cos*(1 - V.z()*V.z()), 
	    0.);

	//generate n points using the rotation matrix of the circular arc,
	//from the source to the target
	Point_3 source = s;
	Point_3 target = R(source - Vector_3(c.x(), c.y(), c.z())) + Vector_3(c.x(), c.y(), c.z());
	for(unsigned i = 0; i < viewer.get_circle_resolution(); i++)
	  {
	    Molecular_view<Viewer, std::pair<Point_3, Point_3> >(viewer, std::make_pair(source, target));
	    source = target; 
	    target = R(source - Vector_3(c.x(), c.y(), c.z())) + Vector_3(c.x(), c.y(), c.z());
	  }

      }

      template <class InputIterator>
      inline Molecular_view(Viewer& viewer, const std::pair<InputIterator, InputIterator>& range)
      {
	for(InputIterator it = range.first; it != range.second; it++)
	  viewer << *it;
      }

    };


  }//end namespace IO

}//end namespace SBL

#endif
