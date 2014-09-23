#include <iostream>

//Load a PDB file
#include <SBL/Models/PDB_file_loader.hpp>
//Particles definition: a simple atom
#include <SBL/Models/Default_atom_traits.hpp>
//Make one label per chain
#include <SBL/Models/Chain_label_traits.hpp>
//Adding Labels
#include <SBL/Models/Particle_with_system_label_traits.hpp>
#include <SBL/Models/Primitive_labels_loader.hpp>
//Alpha-complex
#include <SBL/CSB/Alpha_complex_of_molecular_model.hpp>
//Structure classifier
#include <SBL/CSB/Molecular_structure_classifier.hpp>

//Modules
#include <SBL/Modules/Alpha_complex_of_molecular_model_module.hpp>
#include <SBL/Modules/Molecular_structure_classifier_module.hpp>
#include <SBL/Modules/Buried_surface_area_with_labels_module.hpp>
#include <SBL/Modules/Module_based_workflow.hpp>

//Traits and Modules
struct Traits
{
  typedef SBL::Models::Default_atom_with_epick_traits                             Particle_traits_base;
  typedef SBL::Models::T_Particle_with_system_label_traits
  <Particle_traits_base, SBL::Models::Chain_label_traits, 
   SBL::Models::No_label_traits, SBL::Models::Extra_label_traits>                 Particle_traits;

  typedef SBL::Models::T_PDB_file_loader<Particle_traits::Molecular_system>       File_loader;
  typedef SBL::Models::T_Primitive_labels_loader
  <SBL::Models::Chain_label_traits, SBL::Models::No_label_traits, 
   SBL::Models::Extra_label_traits>                                               Labels_loader;

  typedef SBL::CSB::T_Alpha_complex_of_molecular_model<Particle_traits>           Alpha_complex;
  typedef std::vector<Particle_traits::Particle_base>                             Particles_container;

  typedef SBL::CSB::T_Molecular_model_classifier_for_alpha_complex<Alpha_complex> Molecular_model_classifier;

  typedef SBL::CSB::T_Molecular_structure_classifier<Particle_traits,
						     Molecular_model_classifier>  Molecular_structure_classifier;
};

typedef SBL::Modules::T_Alpha_complex_of_molecular_model_module<Traits>           Alpha_complex_module;
typedef SBL::Modules::T_Molecular_structure_classifier_module<Traits>             Structure_classifier_module;
typedef SBL::Modules::T_Buried_surface_area_with_labels_module<Traits>            BSA_module;

//Joints
void set_particles_and_radius(SBL::Modules::Loader_base& loader, SBL::Modules::Module_base& module)
{
  Traits::File_loader& file_loader = (Traits::File_loader&)loader;
  Alpha_complex_module& alpha_complex_module = (Alpha_complex_module&)module;
  
  std::copy(file_loader.get_data().get_model(file_loader.get_model_number()).atoms_begin(),
	    file_loader.get_data().get_model(file_loader.get_model_number()).atoms_end(),
	    std::back_inserter(alpha_complex_module.get_particles()));
  
  alpha_complex_module.get_triangulation().set_added_radius(file_loader.get_radius_of_water_probe());    
}

void set_alpha_complex_for_structure_classifier(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
{
  Alpha_complex_module& alpha_complex_module = (Alpha_complex_module&)module_in;
  Structure_classifier_module& classifier_module = (Structure_classifier_module&)module_out;

  classifier_module.get_molecular_model() = &alpha_complex_module.get_alpha_complex();
}

void set_labels_classifiers(SBL::Modules::Loader_base& loader, SBL::Modules::Module_base& module)
{
  Traits::Labels_loader& labels_loader = (Traits::Labels_loader&)loader;
  Structure_classifier_module& structure_classifier_module = (Structure_classifier_module&)module;

  structure_classifier_module.get_partner_classifier() = &labels_loader.get_partner_classifier();
  structure_classifier_module.get_mediator_classifier() = &labels_loader.get_mediator_classifier();
  structure_classifier_module.get_extra_classifier() = &labels_loader.get_extra_classifier();
}

void set_alpha_complex_for_bsa(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
{
  Structure_classifier_module& structure_classifier_module = (Structure_classifier_module&)module_in;
  BSA_module& bsa_module = (BSA_module&)module_out;

  bsa_module.get_alpha_complex() = &structure_classifier_module.get_classifier().get_model_classifier().get_geometric_model();
}

int main(int argc, char *argv[]){

  SBL::Modules::Module_based_workflow workflow;
  SBL::Modules::Module_based_workflow::Vertex file_loader = workflow.register_loader<Traits::File_loader>("File Loader");
  SBL::Modules::Module_based_workflow::Vertex labels_loader = workflow.register_loader<Traits::Labels_loader>("Labels Loader");

  SBL::Modules::Module_based_workflow::Vertex alpha_complex_module = workflow.register_module<Alpha_complex_module>("Alpha Complex");
  workflow.make_loader_flow(file_loader, alpha_complex_module, &set_particles_and_radius, "particles and radius");

  SBL::Modules::Module_based_workflow::Vertex structure_classifier_module = workflow.register_module<Structure_classifier_module>("Structure Classifier");
  workflow.make_module_flow(alpha_complex_module, structure_classifier_module, &set_alpha_complex_for_structure_classifier, "alpha-complex");
  workflow.make_loader_flow(labels_loader, structure_classifier_module, &set_labels_classifiers, "labels' classifiers");

  SBL::Modules::Module_based_workflow::Vertex bsa_module = workflow.register_module<BSA_module>("BSA");
  workflow.make_module_flow(structure_classifier_module, bsa_module, &set_alpha_complex_for_bsa, "alpha-complex");
  
  workflow.set_end_module(bsa_module);
  
  workflow.parse_command_line(argc, argv);
  workflow.start();

  return 0;
}

