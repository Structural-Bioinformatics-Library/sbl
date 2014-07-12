#ifndef _SBL_MODELS_BICOLOR_INTERFACE_LABELS_LOOP_SPECIFIER_HPP_
#define _SBL_MODELS_BICOLOR_INTERFACE_LABELS_LOOP_SPECIFIER_HPP_

/** \file Bicolor_interface_labels_loop_specifier.hpp
   \brief Model of a loop specifier over the pairs of partner's labels specifying a bicolor interface.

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
    template <class ModuleOut, class PartnerLabelsTraits>
    class T_Bicolor_interface_labels_loop_specifier;
    
    /**
       \addPackageComponent{LoopSpecifierForWorkflows, T_Bicolor_interface_labels_loop_specifier, 
       
       Model of a loop specifier over specified partner's labels,  

       \tparam ModuleOut Type of the output module 

       \tparam PartnerLabelsTraits Traits class defining the syste;'s labels
       } 
    */
    template <class ModuleOut, class PartnerLabelsTraits>
    class T_Bicolor_interface_labels_loop_specifier : public SBL::Modules::Module_based_workflow::Module_loop_specifier
    {
      
      //Types
      
      typedef typename PartnerLabelsTraits::Label  Label;
      
      typedef SBL::CSB::T_Hierarchical_labels_forest<PartnerLabelsTraits> Partner_labels_forest;
      
      typedef typename Partner_labels_forest::Root_labels_iterator Root_labels_iterator;
      
      //Attributes
      
    private:
      
      Label                 m_label_1;
      
      Label                 m_label_2;

#pragma message("the forest should be initialized at the first called: it will not work with the loaded label traits otherwise")
      
      //TODO: pointer here, since the loaded labels are not constructed at the compile time, it will be empty
      Partner_labels_forest m_forest;
      
      Root_labels_iterator  m_label_it;
      
      Root_labels_iterator  m_label_jt;
      
      //Constructor
      
    public:
      
      inline T_Bicolor_interface_labels_loop_specifier(void)
	: m_label_1(), 
	  m_label_2(), 
	  m_label_it(), 
	  m_label_jt() 
      {
      }

    public:

      inline Label get_first_partner_label(void)const
      {
	return this->m_label_1;
      }

      inline Label get_second_partner_label(void)const
      {
	return this->m_label_2;
      }
      
      //Internal methods
      
    private:
      
      //Name associated to this step of the loop
      inline std::string name(void)const
      {
	return PartnerLabelsTraits::to_string(this->m_label_1) + PartnerLabelsTraits::to_string(this->m_label_2);
      }
      
      //Condition for starting and staying in the loop
      inline bool is_continuing(SBL::Modules::Module_base&)const
      {
	return this->m_label_it != this->m_forest.root_labels_end();
      }
      
      inline void initialize(SBL::Modules::Module_base&)
      {
	this->m_label_it = this->m_forest.root_labels_begin();
	this->m_label_jt = this->m_forest.root_labels_begin();
	this->m_label_jt++;
      }

      inline void increment(SBL::Modules::Module_base&)
      {  
	if(this->m_label_jt != this->m_forest.root_labels_end())
	  this->m_label_jt++;
	if(this->m_label_jt != this->m_forest.root_labels_end() && this->m_label_it == this->m_label_jt)
	  this->m_label_jt++;

	if(this->m_label_jt == this->m_forest.root_labels_end())
	  {
	    this->m_label_it++;
	    this->m_label_jt = this->m_forest.root_labels_begin();
	  }
      }

      inline void update_value(void)
      {
	this->m_label_1 = *this->m_label_it;
	this->m_label_2 = *this->m_label_jt;
      }
  
    };//end struct Bicolor_interface_labels_loop_specifier

  }//end namespace Models

}//end namespace SBL

#endif
