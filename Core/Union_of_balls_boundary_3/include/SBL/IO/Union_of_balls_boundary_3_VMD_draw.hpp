#ifndef _SBL_IO_UNION_OF_BALLS_BOUNDARY_3_VMD_DRAW_HPP_
#define _SBL_IO_UNION_OF_BALLS_BOUNDARY_3_VMD_DRAW_HPP_

/** \file Union_of_balls_boundary_3_VMD_draw.hpp
   \brief Enriched boundary of 3D balls  with VMD draw.
   \author Frederic Cazals and Tom Dreyfus
   \details 
   <b>Namespace</b>: IO\n

   <b>Dependency level</b>: 4\n

   <b>Dependency list</b>:

   \li SBL/GT/Weighted_alpha_complex_extension_3.hpp
 
   <b>External Dependency list</b> : 

   \li CGAL
*/

#define _SBL_GT_UNION_OF_BALLS_BOUNDARY_3_DATA_STRUCTURE_HPP_
#include <SBL/GT/Union_of_balls_boundary_3_data_structure.hpp>
#endif

namespace SBL
{

  namespace IO
  {

    template <class Drawer, class WeightedAlphaComplex3, bool IS_CCW, class HalfedgeDSBase>
    struct VMD_draw<Drawer, std::pair<const SBL::GT::T_Union_of_balls_boundary_3_data_structure<WeightedAlphaComplex3, IS_CCW, HalfedgeDSBase>*,
				      typename SBL::GT::T_Union_of_balls_boundary_3_data_structure<WeightedAlphaComplex3, IS_CCW, HalfedgeDSBase>::Halfedge_handle> >
    {

      inline VMD_draw(Drawer& drawer, 
		      const std::pair<const SBL::GT::T_Union_of_balls_boundary_3_data_structure<WeightedAlphaComplex3, IS_CCW, HalfedgeDSBase>*,
		      typename SBL::GT::T_Union_of_balls_boundary_3_data_structure<WeightedAlphaComplex3, IS_CCW, HalfedgeDSBase>::Halfedge_handle>& p)
      {
	unsigned resolution = 10;

	Circular_arc_3 C = p.first->template get_circular_arc<Spherical_kernel>(p.second);

	Plane_3 P = C.supporting_plane();
	Point_3 center = C.center();
	Point_3 source = C.source();
	Point_3 target = C.target();
	double r = CGAL::sqrt(C.squared_radius());

	//calculer le vecteur unitaire perpendiculaire a P

	//calculer l'angle entre cs et tc en faisant le dot product


	//calculer la matrice de rotation pour un angle divise pa r la resolution

	//faire la rotation a partir de source pour tracer les angles
	for(unsigned i = 0; i < resolution; i++)
	  {
	  }

      }

      template <class InputIterator>
      inline VMD_draw(Drawer& drawer, const std::pair<InputIterator, InputIterator>& range)
      {
	for(InputIterator it = range.first; it != range.second; it++)
	  draawer << *it;
      }
    };


  }//end namespace IO

}//end namespace SBL

#endif
