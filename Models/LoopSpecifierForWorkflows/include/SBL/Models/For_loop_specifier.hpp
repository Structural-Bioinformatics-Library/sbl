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
#ifndef _SBL_MODELS_FOR_LOOP_SPECIFIER_HPP_
#define _SBL_MODELS_FOR_LOOP_SPECIFIER_HPP_

/** \file For_loop_specifier.hpp
   \brief Model of a loop specifier representing a for loop

   \author Tom Dreyfus
   \details 
   <b>Namespace</b>: None\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :

   \li ESBTL
*/

#ifndef _SBL_MODULES_MODULE_BASED_WORKFLOW_HPP_
#include <SBL/Modules/Module_based_workflow.hpp>
#endif

namespace SBL
{

  namespace Models
  {

    //List of classes
    template <class InputIterator>
    class T_Incrementor_default;
    template <class InputIterator, class GetBeginIterator, class IsContinuing, class Incrementor>
    class T_For_loop_specifier;
    
    template <class InputIterator>
    class T_Incrementor_default
    {

    public:

      void operator()(SBL::Modules::Module_base& module, InputIterator& it)const
      {
	it++;
      }

    };//end class T_Incrementor_default;
    
    /**
       \addLoopSpecifier{LoopSpecifierForWorkflows, T_For_loop_specifier, 
       
       Model of a loop specifier representing a for loop,  

       \tparam ModuleOut Type of the output module 

       \tparam SystemLabelsTraits Traits class defining the syste;'s labels
       } 
    */
    template <class InputIterator, class GetBeginIterator, class IsContinuing, class Incrementor = T_Incrementor_default<InputIterator> >
    class T_For_loop_specifier : public SBL::Modules::Module_based_workflow::Module_loop_specifier
    {
      
      //Attributes
      
    private:

      InputIterator       m_it;

      GetBeginIterator    m_begin;

      IsContinuing        m_is_continuing;

      Incrementor         m_increment;

      unsigned            m_position;

      //Constructor
      
    public:
      
      inline T_For_loop_specifier(const GetBeginIterator& begin = GetBeginIterator(), 
				  const IsContinuing& is_continuing = IsContinuing(),
				  const Incrementor& increment = Incrementor())
	: m_it(),
	  m_begin(begin),
	  m_is_continuing(is_continuing),
	  m_increment(increment),
	  m_position(0)
      {
      }
      
    public:

      inline InputIterator get_iterator(void)const
      {
	return this->m_it;
      }
      
      //Internal methods
      
    private:
      
      inline virtual std::string name(void)const
      {
	std::ostringstream oss; oss << this->m_position;
	return oss.str();
      }
      
      //Condition for starting and staying in the loop
      inline bool is_continuing(SBL::Modules::Module_base& module)const
      {
	return this->m_is_continuing(module, this->m_it);
      }
      
      inline void initialize(SBL::Modules::Module_base& module)
      {
	this->m_begin(module, this->m_it);
	this->m_position = 0;
      }

      inline void increment(SBL::Modules::Module_base& module)
      {  
	this->m_increment(module, this->m_it);
      }

      inline void update_value(void)
      {
	this->m_position++;
      }
  
    };//end struct T_For_loop_specifier

  }//end namespace Models

}//end namespace SBL

#endif
