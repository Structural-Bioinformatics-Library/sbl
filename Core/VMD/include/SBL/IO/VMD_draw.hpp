#ifndef _SBL_IO_VMD_DRAW_HPP_
#define _SBL_IO_VMD_DRAW_HPP_

#ifndef _STL_IOSTREAM_
#define _STL_IOSTREAM_
#include <iostream>
#endif

namespace SBL
{

  namespace IO
  {

    //If it fails to compile here, this means that you did not
    //implements the VMD_draw method for the input type.
    template <class Drawer, class DrawableObject>
    struct VMD_draw
    {
      inline VMD_draw(Drawer& drawer, DrawableObject object)
      {
	DrawableObject::VMD_draw(drawer, object);
      }

      template <class InputIterator>
      inline VMD_draw(Drawer& drawer, const std::pair<InputIterator, InputIterator>& range)
      {
	DrawableObject::VMD_draw(drawer, range);
      }
    };

  }//end namespace IO

}//end namespace SBL

#endif
