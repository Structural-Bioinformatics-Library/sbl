#ifndef _SBL_MODELS_INDEX_LOOP_SPECIFIER_HPP_
#define _SBL_MODELS_INDEX_LOOP_SPECIFIER_HPP_

/** \file Index_loop_specifier.hpp
   \brief Model of a loop specifier over indices in a range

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
    template <class Module>
    class T_Index_loop_specifier;
    
    /**
       \addLoopSpecifier{LoopSpecifierForWorkflows, T_Index_loop_specifier, 
       
       Model of a loop specifier over specified system's labels,  

       \tparam ModuleOut Type of the output module 

       \tparam SystemLabelsTraits Traits class defining the syste;'s labels
       } 
    */
    template <class Module>
    class T_Index_loop_specifier : public SBL::Modules::Module_based_workflow::Module_loop_specifier
    {
      
      //Attributes
      
    private:

      unsigned            m_index;

      unsigned            m_end_index;

      //Constructor
      
    public:
      
      inline T_Index_loop_specifier(void)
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
      inline bool is_continuing(SBL::Modules::Module_base&)const
      {
	return this->m_end_index == 0 || this->m_index < this->m_end_index;
      }
      
      inline void initialize(SBL::Modules::Module_base& module)
      {
	this->m_end_index = ((Module&)module).get_end_index();
	this->m_index = 0;
      }

      inline void increment(SBL::Modules::Module_base&)
      {  
	this->m_index++;
      }

      inline void update_value(void)
      {
      }
  
    };//end struct T_Index_loop_specifier

  }//end namespace Models

}//end namespace SBL

#endif
