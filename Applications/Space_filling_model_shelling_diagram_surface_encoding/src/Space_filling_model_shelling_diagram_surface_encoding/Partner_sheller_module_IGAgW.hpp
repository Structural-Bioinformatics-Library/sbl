#ifndef _PARTNER_SHELLER_MODULE_IGAGW_HPP_
#define _PARTNER_SHELLER_MODULE_IGAGW_HPP_

/**
   \file Partner_sheller_module_IGAgW.hpp

   \brief Traits class defining the types for encoding the shelling diagram of the binding patches at the interface between Ig and Ag  with hierarchical decomposition of the Ig.

   \author Tom Dreyfus

*/

//Biological models

#ifndef _SBL_MODELS_EXTRA_LABEL_TRAITS_HPP_
#include <SBL/Models/Extra_label_traits.hpp>
#endif

#ifndef _SBL_MODELS_PARTICLE_WITH_SYSTEM_LABEL_TRAITS_HPP_
#include <SBL/Models/Particle_with_system_label_traits.hpp>
#endif

#ifndef _SBL_MODELS_PDB_FILE_LOADER_HPP_
#include <SBL/Models/PDB_file_loader.hpp>
#endif

#ifndef _SBL_MODELS_PRIMITIVE_LABELS_LOADER_HPP_
#include <SBL/Models/Primitive_labels_loader.hpp>
#endif

//Requirements for modules

#ifndef _SBL_CSB_ALPHA_COMPLEX8OF_MOLECULAR_MODEL_HPP_
#include <SBL/CSB/Alpha_complex_of_molecular_model.hpp>
#endif

#ifndef _SBL_CSB_MOLECULAR_MODEL_CLASSIFIER_FOR_ALPHA_COMPLEX_HPP_
#include <SBL/CSB/Molecular_model_classifier_for_alpha_complex.hpp>
#endif

#ifndef _SBL_CSB_MOLECULAR_STRUCTURE_CLASSIFIER_HPP_
#include <SBL/CSB/Molecular_structure_classifier.hpp>
#endif

#ifndef _BOOST_ITERATOR_INDIRECT_ITERATOR_HPP_
#define _BOOST_ITERATOR_INDIRECT_ITERATOR_HPP_
#include <boost/iterator/indirect_iterator.hpp>
#endif

//Modules

#ifndef _SBL_MODULES_ALPHA_COMPLEX_OF_MOLECULAR_MODEL_MODULE_HPP_
#include <SBL/Modules/Alpha_complex_of_molecular_model_module.hpp>
#endif

#ifndef _SBL_MODULES_MOLECULAR_STRUCTURE_CLASSIFIER_MODULE_HPP_
#include <SBL/Modules/Molecular_structure_classifier_module.hpp>
#endif

#ifndef _SBL_MODULES_UNION_OF_BALLS_BOUNDARY_3_MODULE_HPP_
#include <SBL/Modules/Union_of_balls_boundary_3_module.hpp>
#endif

#ifndef _SBL_MODULES_UNION_OF_BALLS_BOUNDARY_PATCH_SHELLING_3_MODULE_HPP_
#include <SBL/Modules/Union_of_balls_boundary_patch_shelling_3_module.hpp>
#endif

namespace SBL
{

  namespace Modules
  {
    template <class ModuleInput, class ModuleTraits>
    struct T_Partner_sheller_module_IGAgW : Module_base
    {

      //Types

    public:
      typedef T_Partner_sheller_module_IGAgW<ModuleInput, ModuleTraits>                                     Self;

      typedef Module_base                                                                             Base;

      typedef typename ModuleTraits::Alpha_complex                                                    Alpha_complex;

      typedef typename ModuleTraits::Union_of_balls_boundary_3                                        Boundary;

      typedef typename ModuleTraits::Molecular_structure_classifier                                   Structure_classifier;

      typedef typename Structure_classifier::Partner_labels_traits                           Partner_labels_traits;

      typedef typename Structure_classifier::Mediator_labels_traits                          Mediator_labels_traits;

      typedef typename ModuleTraits::Is_in_patch                                                      Is_in_patch;

      struct Boundary_input;

      struct Sheller_input;

      typedef struct Sheller_input                                                           Sheller_input;

      typedef T_Alpha_complex_of_molecular_model_module<ModuleInput, ModuleTraits>           Alpha_complex_module;

      typedef T_Union_of_balls_boundary_3_module<Boundary_input, ModuleTraits>               Boundary_module;
      
      typedef T_Union_of_balls_boundary_patch_shelling_3_module<Sheller_input, ModuleTraits> Sheller_module;

      //! \name Attributes
      //! @{

    private:

      Alpha_complex_module m_alpha_complex_module;

      Boundary_module      m_boundary_module;

      Sheller_module       m_sheller_module;
      
      Sheller_input        m_sheller_input;

      typename Partner_labels_traits::Label m_label_1;

      typename Partner_labels_traits::Label m_label_2;

      //! @}
      //! \name Constructors
      //! @{
    
    public:

  
      //! Constructs the module.
      inline T_Partner_sheller_module_IGAgW(void);
  
      //! Constructs the module.
      inline T_Partner_sheller_module_IGAgW(const Self& other);

      //! @}
      //! \name Requirements
      //! @{
    
    public:

      inline std::string get_output_prefix(void)const;

      Sheller_module& get_sheller_module(void);

      Boundary_module& get_boundary_module(void);

      Sheller_input& get_sheller_input(void);

      inline void run(Module_input& input, bool verbose, std::ostream& out);

      //! Report high-level statistics on the built alpha-complex.
      inline void statistics(std::ostream& out);

      //! Report the alpha-complex in an output file.
      inline void report(const std::string& prefix);

      //! @}
    
    private:    

    };//end class T_Partner_sheller_module_IGAgW
  
    //Implementation

    template <class ModuleInput, class ModuleTraits>
    struct T_Partner_sheller_module_IGAgW<ModuleInput, ModuleTraits>::Boundary_input : public Module_input
    {
      Alpha_complex*                        m_alpha_complex;
      inline Boundary_input(Alpha_complex& alpha_complex) : m_alpha_complex(&alpha_complex) {}
      Alpha_complex& get_alpha_complex(void) {return *this->m_alpha_complex;}
	
    };//end struct Boundary_input
    
    template <class ModuleInput, class ModuleTraits>
    struct T_Partner_sheller_module_IGAgW<ModuleInput, ModuleTraits>::Sheller_input : public Module_input
    {
      Boundary*                        m_boundary;
      Is_in_patch                      m_is_in_patch;

      inline Sheller_input(void):m_boundary() , m_is_in_patch(){}
      inline Sheller_input(Boundary& boundary, Structure_classifier& classifier, 
			   typename Partner_labels_traits::Label label_1, typename Partner_labels_traits::Label label_2) :
	m_boundary(&boundary) , m_is_in_patch(&classifier, label_1, label_2){}
      Boundary& get_boundary(void) {return *this->m_boundary;}
      Is_in_patch& get_is_in_patch(void) {return this->m_is_in_patch;}
    };//end struct Sheller_input

    template <class ModuleInput, class ModuleTraits>
    T_Partner_sheller_module_IGAgW<ModuleInput, ModuleTraits>::
    T_Partner_sheller_module_IGAgW(void)
      : Base("Partner Sheller Module")
    {
      Base::get_options()->
	add(*this->m_sheller_module.get_options());
    }

    template <class ModuleInput, class ModuleTraits>
    T_Partner_sheller_module_IGAgW<ModuleInput, ModuleTraits>::
    T_Partner_sheller_module_IGAgW(const Self& other)
      : Base(),
	m_alpha_complex_module(other.m_alpha_complex_module),
	m_boundary_module(other.m_boundary_module),
	m_sheller_module(other.m_sheller_module)
    {
    }

    template <class ModuleInput, class ModuleTraits>
    std::string
    T_Partner_sheller_module_IGAgW<ModuleInput, ModuleTraits>::
    get_output_prefix(void)const
    {
      if(Base::get_options() == NULL)
	return "";
      else
	return this->m_boundary_module.get_output_prefix() + this->m_sheller_module.get_output_prefix();
    }
    
    template <class ModuleInput, class ModuleTraits>
    typename T_Partner_sheller_module_IGAgW<ModuleInput, ModuleTraits>::Sheller_module& 
    T_Partner_sheller_module_IGAgW<ModuleInput, ModuleTraits>::get_sheller_module(void)
    {
      return this->m_sheller_module;
    }

    template <class ModuleInput, class ModuleTraits>
    typename T_Partner_sheller_module_IGAgW<ModuleInput, ModuleTraits>::Boundary_module&
    T_Partner_sheller_module_IGAgW<ModuleInput, ModuleTraits>::get_boundary_module(void){
      return this->m_boundary_module;
    }

    template <class ModuleInput, class ModuleTraits>
    typename T_Partner_sheller_module_IGAgW<ModuleInput, ModuleTraits>::Sheller_input& 
    T_Partner_sheller_module_IGAgW<ModuleInput, ModuleTraits>::get_sheller_input(void){
      return this->m_sheller_input;
    }

    template <class ModuleInput, class ModuleTraits>
    void
    T_Partner_sheller_module_IGAgW<ModuleInput, ModuleTraits>::
    run(Module_input& input, bool verbose, std::ostream& out)
    {
      ModuleInput& this_input = (ModuleInput&)input;

      this->m_label_1 = this_input.get_first_partner_label();
      this->m_label_2 = this_input.get_second_partner_label();

      if(verbose)
	out << "Building the Alpha Complex of Partner "  << Partner_labels_traits::to_string(this->m_label_1) << std::endl;
      this->m_alpha_complex_module.run(this_input, verbose, out);

      Boundary_input boundary_input(this->m_alpha_complex_module.get_alpha_complex());
      if(verbose)
	out << "Building the Boundary of Partner "  << Partner_labels_traits::to_string(this->m_label_1) << std::endl;
      this->m_boundary_module.run(boundary_input, verbose, out);
      
      // Sheller_input sheller_input(this->m_boundary_module.get_boundary(), this_input.get_structure_classifier(), 
      //			  this->m_label_1, this->m_label_2);

      // Warning: shallow copy of the pointer to Boundary in struct Sheller_input!
      this->m_sheller_input = Sheller_input(this->m_boundary_module.get_boundary(), this_input.get_structure_classifier(), 
				  this->m_label_1, this->m_label_2);

      if(verbose)
	out << "Building the Shelling Diagram of Binding Patch of "  << Partner_labels_traits::to_string(this->m_label_1) 
	    << " with "  << Partner_labels_traits::to_string(this->m_label_2) << std::endl;
      // this->m_sheller_module.run(sheller_input, verbose, out);
      this->m_sheller_module.run(this->m_sheller_input, verbose, out);
    }

    template <class ModuleInput, class ModuleTraits>
    void
    T_Partner_sheller_module_IGAgW<ModuleInput, ModuleTraits>::
    statistics(std::ostream& out)
    {
      out << "Alpha Complex of Partner "  << Partner_labels_traits::to_string(this->m_label_1) << " Statistics"<< std::endl;
      this->m_alpha_complex_module.statistics(out);
      out << "Boundary of Partner "  << Partner_labels_traits::to_string(this->m_label_1) << " Statistics"<< std::endl;
      this->m_boundary_module.statistics(out);
      out << " Shelling Diagram of Binding Patch of "  << Partner_labels_traits::to_string(this->m_label_1) 
	  << " with "  << Partner_labels_traits::to_string(this->m_label_2) << " Statistics" << std::endl;
      this->m_sheller_module.statistics(out);
    }

    template <class ModuleInput, class ModuleTraits>
    void
    T_Partner_sheller_module_IGAgW<ModuleInput, ModuleTraits>::
    report(const std::string& prefix)
    {
      this->m_sheller_module.report(prefix + "_" + Partner_labels_traits::to_string(this->m_label_1) + 
      				    "_" + Partner_labels_traits::to_string(this->m_label_2) + "_");
    }

  }
}

#endif
