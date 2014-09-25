#include <iostream>

//Representation of the atoms, with attached system's label
#include <SBL/Models/Default_atom_traits.hpp>
#include <SBL/Models/Particle_with_system_label_traits.hpp>

//There are two partners (A and B), one mediator (water) and no extra
//label.
#include <SBL/Models/AB_label_traits.hpp>
#include <SBL/Models/Water_label_traits.hpp>
#include <SBL/Models/No_label_traits.hpp>

//Load a PDB file
#include <SBL/Models/PDB_file_loader.hpp>
//Load the labels
#include <SBL/Models/Primitive_labels_loader.hpp>

#include <SBL/CSB/Molecular_structure_classifier.hpp>
#include <SBL/CSB/Molecular_interfaces_builder.hpp>

//Modules
#include <SBL/Modules/Alpha_complex_of_molecular_model_module.hpp>
#include <SBL/Modules/Molecular_structure_classifier_module.hpp>
#include <SBL/Modules/Molecular_interfaces_module.hpp>
#include <SBL/Modules/Module_based_workflow.hpp>

//Traits and Modules
struct Traits
{
  typedef SBL::Models::AB_label_traits                                            Partner_label_traits;
  typedef SBL::Models::Water_label_traits                                         Mediator_label_traits;
  typedef SBL::Models::No_label_traits                                            Extra_label_traits;
  typedef SBL::Models::T_Primitive_labels_loader<Partner_label_traits, 
						 Mediator_label_traits,
						 Extra_label_traits>              Labels_loader;

  typedef SBL::Models::Default_atom_with_epick_traits                             Particle_traits_base;
  typedef SBL::Models::T_Particle_with_system_label_traits<Particle_traits_base,
							   Partner_label_traits,
							   Mediator_label_traits,
							   Extra_label_traits>    Particle_traits;

  typedef SBL::Models::T_PDB_file_loader<Particle_traits::Molecular_system>       File_loader;
  typedef SBL::CSB::T_Alpha_complex_of_molecular_model<Particle_traits>           Alpha_complex;
  typedef std::vector<Particle_traits::Particle_base>                             Particles_container;

  typedef SBL::CSB::T_Molecular_model_classifier_for_alpha_complex<Alpha_complex> Molecular_model_classifier;

  typedef SBL::CSB::T_Molecular_structure_classifier<Particle_traits,
						     Molecular_model_classifier>  Molecular_structure_classifier;
  typedef SBL::CSB::T_Molecular_interfaces_builder<Particle_traits, 
						   Molecular_model_classifier>     Molecular_interfaces_builder;
};
typedef SBL::Modules::T_Alpha_complex_of_molecular_model_module<Traits> Alpha_complex_module;
typedef SBL::Modules::T_Molecular_structure_classifier_module<Traits>   Structure_classifier_module;
typedef SBL::Modules::T_Molecular_interfaces_module<Traits>             Interfaces_module;

//Joints
void set_particles_for_acomplex(SBL::Modules::Loader_base& loader, SBL::Modules::Module_base& module)
{
  Traits::File_loader& file_loader = (Traits::File_loader&)loader;
  Alpha_complex_module& ac_module = (Alpha_complex_module&)module;

  assert(file_loader.get_data().has_model(file_loader.get_model_number()));
  
  std::copy(file_loader.get_data().get_model(file_loader.get_model_number()).atoms_begin(),
	    file_loader.get_data().get_model(file_loader.get_model_number()).atoms_end(),
	    std::back_inserter(ac_module.get_particles()));
  
  ac_module.get_triangulation().set_added_radius(file_loader.get_radius_of_water_probe());    
}

void set_geometric_model_for_structure_classifier(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
{
  Alpha_complex_module& ac_module = (Alpha_complex_module&)module_in;
  Structure_classifier_module& classifier_module = (Structure_classifier_module&)module_out;

  classifier_module.get_molecular_model() = &ac_module.get_alpha_complex();
}

void set_label_classifiers_for_structure_classifier(SBL::Modules::Loader_base& loader, SBL::Modules::Module_base& module)
{
  Traits::Labels_loader& labels_loader = (Traits::Labels_loader&)loader;
  Structure_classifier_module& classifier_module = (Structure_classifier_module&)module;

  classifier_module.get_partner_classifier() = &labels_loader.get_partner_classifier();
  classifier_module.get_mediator_classifier() = &labels_loader.get_mediator_classifier();
  classifier_module.get_extra_classifier() = &labels_loader.get_extra_classifier();
}

void set_classifier_for_interfaces(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
{
  Structure_classifier_module& classifier_module = (Structure_classifier_module&)module_in;
  Interfaces_module& interfaces_module = (Interfaces_module&)module_out;

  interfaces_module.get_structure_classifier() = &classifier_module.get_classifier();
}


int main(int argc, char *argv[])
{
  SBL::Modules::Module_based_workflow workflow;

  SBL::Modules::Module_based_workflow::Vertex pdb_loader = workflow.register_loader<Traits::File_loader>("PDB File Loader");
  SBL::Modules::Module_based_workflow::Vertex labels_loader = workflow.register_loader<Traits::Labels_loader>("Labels Loader");

  SBL::Modules::Module_based_workflow::Vertex acomplex = workflow.register_module<Alpha_complex_module>("Alpha Complex");
  workflow.make_loader_flow(pdb_loader, acomplex, &set_particles_for_acomplex, "particles and water probe radius");

  SBL::Modules::Module_based_workflow::Vertex sclassifier = workflow.register_module<Structure_classifier_module>("Structure Classifier");
  workflow.make_loader_flow(labels_loader, sclassifier, &set_label_classifiers_for_structure_classifier, "labels classifier");
  workflow.make_module_flow(acomplex, sclassifier, &set_geometric_model_for_structure_classifier, "molecular model");

  SBL::Modules::Module_based_workflow::Vertex interfaces = workflow.register_module<Interfaces_module>("Molecular Interfaces Builder");
  workflow.make_module_flow(sclassifier, interfaces, &set_classifier_for_interfaces, "classifier");

  workflow.set_end_module(interfaces);

  workflow.parse_command_line(argc, argv);
  workflow.start();
}
