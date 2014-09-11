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
	object.VMD_draw_is_not_implemented_for_this_type();
	assert(false);
      }
    };

  }//end namespace IO

}//end namespace SBL

#endif
