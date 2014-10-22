#ifndef _SBL_IO_VMD_DRAW_HPP_
#define _SBL_IO_VMD_DRAW_HPP_

/** \file VMD_draw.hpp
   \brief Base class for drawing an object in VMD format.
   \author Frederic Cazals and Tom Dreyfus
   \details 
   <b>Namespace</b>: IO\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>:

   <b>External Dependency list</b> : 
*/

#ifndef _STL_IOSTREAM_
#define _STL_IOSTREAM_
#include <iostream>
#endif

namespace SBL
{

  namespace IO
  {

    //! \brief Base class for drawing an object in VMD format
    //! \details There are two ways for instantiating the VMD_draw class for a given object type:
    //!
    //! \li the intrusive method: one can define a VMD_draw static method in the class of the given object,
    //!
    //! \li the non-intrusive method: one can use partial template specialization of the class VMD_draw.
    //!
    //! If it fails to compile here, this probably means that you did not
    //! implement correctly the VMD_draw method or class.
    template <class Drawer, class DrawableObject>
    class VMD_draw
    {

    public:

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
