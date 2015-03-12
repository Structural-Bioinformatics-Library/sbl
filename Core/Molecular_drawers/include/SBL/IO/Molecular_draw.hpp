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
#ifndef _SBL_IO_MOLECULAR_DRAW_HPP_
#define _SBL_IO_MOLECULAR_DRAW_HPP_

/** \file Molecular_draw.hpp
   \brief Base class for drawing an object in one of the available format (VMD, PyMOL).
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

    //! \brief Base class for drawing an object in one of the available format (VMD, PyMOL).
    //! \details There are two ways for instantiating the Molecular_draw class for a given object type:
    //!
    //! \li the intrusive method: one can define a Molecular_draw static method in the class of the given object,
    //!
    //! \li the non-intrusive method: one can use partial template specialization of the class Molecular_draw.
    //!
    //! If it fails to compile here, this probably means that you did not
    //! implement correctly the Molecular_draw method or class.
    template <class Drawer, class DrawableObject>
    class Molecular_draw
    {

    public:

      inline Molecular_draw(Drawer& drawer, DrawableObject object)
      {
	DrawableObject::Molecular_draw(drawer, object);
      }

      template <class InputIterator>
      inline Molecular_draw(Drawer& drawer, const std::pair<InputIterator, InputIterator>& range)
      {
	DrawableObject::Molecular_draw(drawer, range);
      }
    };

    template <class Drawer, class DrawableObject>
    class Molecular_draw<Drawer, DrawableObject*>
    {

    public:

      inline Molecular_draw(Drawer& drawer, DrawableObject* object)
      {
	Molecular_draw<Drawer, DrawableObject>(drawer, *object);
      }

      template <class InputIterator>
      inline Molecular_draw(Drawer& drawer, const std::pair<InputIterator, InputIterator>& range)
      {
	Molecular_draw<Drawer, DrawableObject>(drawer, range);
      }
    };

  }//end namespace IO

}//end namespace SBL

#endif
