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
#ifndef _SBL_MODELS_LOADED_DATA_INDEX_LOOP_SPECIFIER_HPP_
#define _SBL_MODELS_LOADED_DATA_INDEX_LOOP_SPECIFIER_HPP_

/** \file Loaded_data_index_loop_specifier.hpp
   \brief Model of a loop specifier over specified system's labels.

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
    template <class Loader>
    class T_Loaded_data_index_loop_specifier;
    
    /**
       \addLoopSpecifier{LoopSpecifierForWorkflows, T_Loaded_data_index_loop_specifier, 
       
       Model of a loop specifier over specified system's labels,  

       \tparam ModuleOut Type of the output module 

       \tparam SystemLabelsTraits Traits class defining the syste;'s labels
       } 
    */
    template <class Loader>
    class T_Loaded_data_index_loop_specifier : public SBL::Modules::Module_based_workflow::Loader_loop_specifier
    {
      
      //Attributes
      
    private:

      unsigned            m_index;

      unsigned            m_end_index;

      //Constructor
      
    public:
      
      inline T_Loaded_data_index_loop_specifier(void)
	: m_index(0),
	  m_end_index(0)
      {
      }
      
    public:

      inline unsigned get_index(void)const
      {
	return this->m_index;
      }
      
      //Internal methods
      
    private:
      
      inline virtual std::string name(void)const
      {
	std::ostringstream oss; oss << this->m_index;
	return oss.str();
      }
      
      //Condition for starting and staying in the loop
      inline bool is_continuing(SBL::Modules::Loader_base&)const
      {
	return this->m_end_index == 0 || this->m_index < this->m_end_index;
      }
      
      inline void initialize(SBL::Modules::Loader_base& loader)
      {
	this->m_end_index = ((Loader&)loader).get_number_of_data();
	this->m_index = 0;
      }

      inline void increment(SBL::Modules::Loader_base&)
      {  
	this->m_index++;
      }

      inline void update_value(void)
      {
      }
  
    };//end struct T_Loaded_data_index_loop_specifier

  }//end namespace Models

}//end namespace SBL

#endif
