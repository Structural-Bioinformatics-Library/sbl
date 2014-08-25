#ifndef _SPACE_FILLING_MODEL_SHELLING_DIAGRAM_COMPARISON_WORKFLOW_HPP_
#define _SPACE_FILLING_MODEL_SHELLING_DIAGRAM_COMPARISON_WORKFLOW_HPP_

/**
   \file Space_filling_model_shelling_diagram_comparison_workflow.hpp

   \brief Workflow for running the construction of the atom shelling trees of the binding patches of two partners forming a complex.

   \author Tom Dreyfus

*/


#define VERSION "0.1047-3.6-Ic-107"

#ifndef _SBL_MODULES_MODULE_BASED_WORKFLOW_HPP_
#include <SBL/Modules/Module_based_workflow.hpp>
#endif

//Modules

#ifndef _SBL_MODULES_SPACE_FILLING_MODEL_SHELLING_DIAGRAM_COMPARISON_MODULE_HPP_
#include "Space_filling_model_shelling_diagram_comparison_module.hpp"
#endif

//List of classes
template <class Traits> 
class T_Space_filling_model_shelling_diagram_comparison_workflow;


/**
   \addPackageComponent{Space_filling_model_shelling_diagram_comparison, T_Space_filling_model_shelling_diagram_comparison_workflow,
   Workflow for running the construction of the atom shelling trees of the binding patches of two input partners,

   \details The class is designed such that all the defined
   operations are independent from the particle model (atom or
   pseudo-atom)\, allowing to construct the binding patches of two
   partners in a molecular structure made of atoms or pseudo-atoms.

   \tparam SpaceFillingModelShellingDiagramSurfaceEncodingTraits
   Traits class defining the main data structures and algorithms used
   in the application (see
   T_Space_filling_model_shelling_diagram_comparison_traits).
   } 
*/
template <class Traits>
class T_Space_filling_model_shelling_diagram_comparison_workflow : public SBL::Modules::Module_based_workflow
{
public:

  //All workflows should inherit from this base.
  typedef typename SBL::Modules::Module_based_workflow                            Base;

  typedef SBL::Modules::T_Space_filling_model_shelling_diagram_comparison_module<Traits>          Comparison_module;

private:

  typename Traits::File_loader m_loader;
  
public:

  static void set_atom_shelling_forests(SBL::Modules::Loader_base& loader, SBL::Modules::Module_base& module)
  {
    ((Comparison_module&)module).get_source_atom_shelling_forest() = &((typename Traits::File_loader&)loader).get_data(0);
    ((Comparison_module&)module).get_target_atom_shelling_forest() = &((typename Traits::File_loader&)loader).get_data(1);
  }
  
  //Initializes the workflow by adding the file loader and the  module
  inline T_Space_filling_model_shelling_diagram_comparison_workflow(const std::string& application_name, const std::string& helper): 
    Base(application_name),
    m_loader("ball_shelling_forest", "Atom Shelling Forest Loader", "shelling-forest")
  {
    Base::add_helper("Consider a binding patch i.e. the atoms of a complex directly in contact with a partner.\n");
    Base::add_helper("Space_filling_model_shelling_diagram_comparison is an application comparing two binding patches,\n");
    Base::add_helper("using their representation as shelling forests.\n");
    Base::add_helper(helper);
  }
  
  inline void init(void)
  {
    typename Base::Vertex forests_loader = Base::register_loader(this->m_loader, "Atom Shelling Forests Loader");

    typename Base::Vertex comparator = Base::register_module<Comparison_module>("Shelling Forests Comparison");
    Base::make_loader_flow(forests_loader, comparator, &set_atom_shelling_forests, "shelling forests");
    Base::set_end_module(comparator);
  }

};//end struct Workflow

#endif
