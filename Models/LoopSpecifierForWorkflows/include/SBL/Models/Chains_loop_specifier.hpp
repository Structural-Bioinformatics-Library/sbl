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
#ifndef _SBL_MODELS_CHAINS_LOOP_SPECIFIER_HPP_
#define _SBL_MODELS_CHAINS_LOOP_SPECIFIER_HPP_

/** \file Chains_loop_specifier.hpp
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

namespace SBL
{

  namespace Models
  {

    //List of classes
    template <class Module>
    class T_Chains_loop_specifier;
    
    /**
       \addLoopSpecifier{LoopSpecifierForWorkflows, T_Chains_loop_specifier, 
       
       Model of a loop specifier over specified system's labels,  

       \tparam ModuleOut Type of the output module 

       \tparam SystemLabelsTraits Traits class defining the syste;'s labels
       } 
    */
    template <class Module>
    class T_Chains_loop_specifier : public SBL::Modules::Module_based_workflow::Module_loop_specifier
    {
      
      //Attributes
      
    private:

      std::set<char>                 m_chains;

      char                           m_chain;

      std::set<char>::const_iterator m_it;

      //Constructor
      
    public:
      
      inline T_Chains_loop_specifier(void)
	: m_chains(),
	  m_it(this->m_chains.end()),
	  m_chain(' ')
      {
      }
      
    public:

      inline char get_chain(void)const
      {
	return *this->m_it;
      }
      
      //Internal methods
      
    private:
      
      //Name associated to this step of the loop
      inline std::string name(void)const
      {
	std::ostringstream oss; oss << this->m_chain;
	return oss.str();
      }
      
      //Condition for starting and staying in the loop
      inline bool is_continuing(SBL::Modules::Module_base&)const
      {
	return this->m_it != this->m_chains.end();
      }
      
      template <class InputIterator, class OutputIterator>
      inline OutputIterator initialize(InputIterator begin, InputIterator end, OutputIterator out)
      {
	for(InputIterator it = begin; it != end; it++)
	  *out = (*it).chain_identifier();
	return out;
      }
      
      inline void initialize(SBL::Modules::Module_base& module_in)
      {
	Module& module = (Module&)module_in;
	this->initialize(module.chains_begin(), module.chains_end(),
			 std::inserter(this->m_chains, this->m_chains.begin()));
	this->m_it = this->m_chains.begin();
	this->m_chain = *this->m_it;
      }

      inline void increment(SBL::Modules::Module_base&)
      { 
	this->m_chain = *this->m_it;
	this->m_it++;
      }

      inline void update_value(void)
      {
      }
  
    };//end struct T_Chains_loop_specifier

  }//end namespace Models

}//end namespace SBL

#endif
