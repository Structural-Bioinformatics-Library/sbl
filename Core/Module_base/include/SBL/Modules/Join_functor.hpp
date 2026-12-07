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
#ifndef _SBL_MODULES_JOIN_FUNCTOR_HPP_
#define _SBL_MODULES_JOIN_FUNCTOR_HPP_

/**
   \file Join_functor.hpp

   \brief Declaration of the join functor for further partial te;plate specialization

   \author Frederic Cazals and Tom Dreyfus
 */

#ifndef _BOOST_FUNCTION_HPP_
#define _BOOST_FUNCTION_HPP_
#include<boost/function.hpp>
#endif

namespace SBL
{

  namespace Modules
  {

    template <class Module1, class Module2>
    class T_Join_functor;

      template<typename T> 
      struct T_Join_functor_traits;

      //for function pointers
      template<typename Module1, typename Module2> 
      struct T_Join_functor_traits<void(*)(Module1*, Module2*)>
      {
	typedef typename boost::function2<void, Module1*, Module2*>::first_argument_type  Module_1;
	typedef typename boost::function2<void, Module1*, Module2*>::second_argument_type Module_2;
      };
      
      //for functors
      template<typename Module1, typename Module2> 
      struct T_Join_functor_traits<T_Join_functor<Module1, Module2> >
      {
	typedef Module1*  Module_1;
	typedef Module2*  Module_2;
      };
  
  }//end namespace Modules

}//end namespace SBL

#endif
