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
#ifndef _SBL_MODELS_SYSTEM_PRIMITIVE_LABELS_LOOP_SPECIFIER_HPP_
#define _SBL_MODELS_SYSTEM_PRIMITIVE_LABELS_LOOP_SPECIFIER_HPP_

/** \file System_primitive_labels_loop_specifier.hpp
   \brief Model of a loop specifier over specified system's labels.

   \author Tom Dreyfus
   \details 
   <b>Namespace</b>: None\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :

   \li ESBTL
*/

#ifndef _SBL_MODULE_MODULE_BASED_WORKFLOW_HPP_
#include <SBL/Modules/Module_based_workflow.hpp>
#endif

#ifndef _SBL_CSB_HIERARCHICAL_LABELS_FOREST_HPP_
#include <SBL/CSB/Hierarchical_labels_forest.hpp>
#endif


namespace SBL
{

  namespace Models
  {

    //List of classes
    template <class ModuleOut, class SystemLabelsTraits>
    class T_System_primitive_labels_loop_specifier;
    
    /**
       \addLoopSpecifier{LoopSpecifierForWorkflows, T_System_primitive_labels_loop_specifier, 
       
       Model of a loop specifier over specified system's labels,  

       \tparam ModuleOut Type of the output module 

       \tparam SystemLabelsTraits Traits class defining the system's labels
       } 
    */
    template <class ModuleOut, class SystemLabelsTraits>
    class T_System_primitive_labels_loop_specifier : public SBL::Modules::Module_based_workflow::Module_loop_specifier
    {
      
      //Types
      
      typedef typename SystemLabelsTraits::Label  Label;
      
      typedef SBL::CSB::T_Hierarchical_labels_forest<SystemLabelsTraits> System_labels_forest;
      
      typedef typename System_labels_forest::Primitive_labels_iterator Primitive_labels_iterator;
      
      //Attributes
      
    private:

      System_labels_forest* m_forest;
      
      Label                 m_label;
      
      Primitive_labels_iterator  m_label_it;
      
      //Constructor
      
    public:
      
      inline T_System_primitive_labels_loop_specifier(void)
	: m_forest(NULL),
	  m_label(), 
	  m_label_it() 
      {
      }
      
      inline ~T_System_primitive_labels_loop_specifier(void)
      {
	if(this->m_forest != NULL)
	  delete this->m_forest;
      }

    public:

      inline Label get_system_label(void)const
      {
	return this->m_label;
      }
      
      //Internal methods
      
    private:
      
      //Name associated to this step of the loop
      inline std::string name(void)const
      {
	return SystemLabelsTraits::to_string(this->m_label);
      }
      
      //Condition for starting and staying in the loop
      inline bool is_continuing(SBL::Modules::Module_base&)const
      {
	return this->m_forest == NULL || this->m_label_it != this->m_forest->primitive_labels_end();
      }
      
      inline void initialize(SBL::Modules::Module_base&)
      {
	if(this->m_forest == NULL)
	  this->m_forest = new System_labels_forest();
	this->m_label_it = this->m_forest->primitive_labels_begin();
      }

      inline void increment(SBL::Modules::Module_base&)
      {  
	this->m_label_it++;
      }

      inline void update_value(void)
      {
	this->m_label = *this->m_label_it;
      }
  
    };//end struct System_primitive_labels_loop_specifier

  }//end namespace Models

}//end namespace SBL

#endif
