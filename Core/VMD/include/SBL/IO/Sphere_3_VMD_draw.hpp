#ifndef _SBL_IO_SPHERE_3_VMD_DRAW_HPP_
#define _SBL_IO_SPHERE_3_VMD_DRAW_HPP_

/** \file Sphere_3_VMD_draw.hpp
   \brief Draw a 3D sphere in VMD format.
   \author Frederic Cazals and Tom Dreyfus
   \details 
   <b>Namespace</b>: IO\n

   <b>Dependency level</b>: 4\n

   <b>Dependency list</b>:

   <b>External Dependency list</b> : 

   \li CGAL
*/

#ifndef _CGAL_SPHERE_3_H_
#define _CGAL_SPHERE_3_H_
#include <CGAL/Sphere_3.h>
#endif

#ifndef _SBL_IO_VMD_DRAW_HPP_
#include <SBL/IO/VMD_draw.hpp>
#endif

namespace SBL
{

  namespace IO
  {

    //! Draws in VMD format a 3D sphere..
    template <class Drawer, class K>
    class VMD_draw<Drawer, CGAL::Sphere_3<K> >
    {

    public:

      inline VMD_draw(Drawer& drawer, const CGAL::Sphere_3<K>& S)
      {
	double x = CGAL::to_double(S.center().x());
	double y = CGAL::to_double(S.center().y());
	double z = CGAL::to_double(S.center().z());
	double w = CGAL::sqrt(CGAL::to_double(S.squared_radius())) + drawer.get_added_radius();
	drawer << "graphics top sphere {" << x << " " << y << " " << z << "} radius " << w << " resolution " << drawer.get_vertex_resolution()
	       << "\n";
      }
      
      template <class InputIterator>
      inline VMD_draw(Drawer& drawer, const std::pair<InputIterator, InputIterator>& range)
      {
	for(InputIterator it = range.first; it != range.second; it++)
	  VMD_draw<Drawer, CGAL::Sphere_3<K> >(drawer, *it);
      }
    };

  }//end namespace IO

}//end namespace SBL

#endif
