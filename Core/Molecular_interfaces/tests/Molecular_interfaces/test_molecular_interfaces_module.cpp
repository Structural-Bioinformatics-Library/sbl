#include <iostream>

//Representation of the atoms, with attached system's label
#include <SBL/Models/Default_annotated_atom_traits.hpp>
#include <SBL/Models/Particle_with_system_label_traits.hpp>

//There are two partners (A and B), one mediator (water) and no extra
//label.
#include <SBL/Models/AB_label_traits.hpp>
#include <SBL/Models/Water_label_traits.hpp>
#include <SBL/Models/No_label_traits.hpp>

//Load a PDB file
#include <SBL/Models/PDB_file_loader.hpp>

//Annotations as radius
#include <SBL/Models/Particle_annotator_collector.hpp>
#include <SBL/Models/Radius_annotator_for_particles_with_annotated_name.hpp>
#include <SBL/Models/Name_annotator_for_atoms.hpp>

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
class Traits
{
public:
  typedef SBL::Models::AB_label_traits                                            Partner_label_traits;
  typedef SBL::Models::Water_label_traits                                         Mediator_label_traits;
  typedef SBL::Models::No_label_traits                                            Extra_label_traits;
  typedef SBL::Models::T_Primitive_labels_loader<Partner_label_traits, 
						 Mediator_label_traits,
						 Extra_label_traits>              Labels_loader;

  typedef SBL::Models::Default_annotated_atom_with_epick_traits                   Particle_traits_base;
  typedef SBL::Models::T_Particle_with_system_label_traits<Particle_traits_base,
							   Partner_label_traits,
							   Mediator_label_traits,
							   Extra_label_traits>    Particle_traits;

  typedef SBL::Models::T_Name_annotator_for_atoms<>                                              Name_annotator;
  typedef SBL::Models::T_Radius_annotator_for_particles_with_annotated_name<Particle_traits::FT> Radius_annotator;
  typedef SBL::Models::T_Particle_annotator_collector<Name_annotator, Radius_annotator>          Annotations_loader;

  typedef SBL::Models::T_PDB_file_loader<Particle_traits::Molecular_system>       File_loader;
  typedef SBL::CSB::T_Alpha_complex_of_molecular_model<Particle_traits>           Alpha_complex;
  typedef std::vector<Particle_traits::Particle_base>                             Particles_container;

  typedef SBL::CSB::T_Molecular_model_classifier_for_alpha_complex<Alpha_complex> Molecular_model_classifier;

  typedef SBL::CSB::T_Molecular_structure_classifier<Particle_traits,
						     Molecular_model_classifier>  Molecular_structure_classifier;
  typedef SBL::CSB::T_Molecular_interfaces_builder<Particle_traits, 
						   Molecular_model_classifier>     Molecular_interfaces_builder;
};
typedef SBL::Modules::T_Module_conjunction<Traits::File_loader, Traits::Annotations_loader>     Molecule_and_annotations_module;
typedef SBL::Modules::T_Alpha_complex_of_molecular_model_module<Traits> Alpha_complex_module;
typedef SBL::Modules::T_Module_conjunction<Alpha_complex_module, Traits::Labels_loader>         Alpha_complex_and_labels_module;
typedef SBL::Modules::T_Molecular_structure_classifier_module<Traits>   Structure_classifier_module;
typedef SBL::Modules::T_Molecular_interfaces_module<Traits>             Interfaces_module;

//Joints
void set_annotated_particles(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
{
  Molecule_and_annotations_module& and_module = (Molecule_and_annotations_module&)module_in;
  Alpha_complex_module& alpha_complex_module = (Alpha_complex_module&)module_out;
  
  std::copy(and_module.get_conjunction_1()->get_data().get_model(and_module.get_conjunction_1()->get_model_number()).atoms_begin(),
	    and_module.get_conjunction_1()->get_data().get_model(and_module.get_conjunction_1()->get_model_number()).atoms_end(),
	    std::back_inserter(alpha_complex_module.get_particles()));
  
  alpha_complex_module.get_triangulation().set_added_radius(and_module.get_conjunction_1()->get_radius_of_water_probe());    

  for(unsigned i = 0; i < alpha_complex_module.get_particles().size(); i++)
    (*and_module.get_conjunction_2())(alpha_complex_module.get_particles()[i]);
}

void set_alpha_complex_and_labels_for_structure_classifier(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
{
  Alpha_complex_and_labels_module& and_module = (Alpha_complex_and_labels_module&)module_in;
  Structure_classifier_module& structure_classifier_module = (Structure_classifier_module&)module_out;

  structure_classifier_module.get_molecular_model() = &and_module.get_conjunction_1()->get_alpha_complex();
  structure_classifier_module.get_partner_classifier() = &and_module.get_conjunction_2()->get_partner_classifier();
  structure_classifier_module.get_mediator_classifier() = &and_module.get_conjunction_2()->get_mediator_classifier();
  structure_classifier_module.get_extra_classifier() = &and_module.get_conjunction_2()->get_extra_classifier();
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
  SBL::Modules::Module_based_workflow::Vertex file_loader = workflow.register_loader<Traits::File_loader>("File Loader");
  SBL::Modules::Module_based_workflow::Vertex annotations_loader = workflow.register_loader<Traits::Annotations_loader>("Annotations Loader");
  SBL::Modules::Module_based_workflow::Vertex file_and_annotations = workflow.make_conjunction<Traits::File_loader, Traits::Annotations_loader>(file_loader, annotations_loader);

  SBL::Modules::Module_based_workflow::Vertex alpha_complex_module = workflow.register_module<Alpha_complex_module>("Alpha Complex");
  workflow.make_module_flow(file_and_annotations, alpha_complex_module, &set_annotated_particles, "annotated particles");

  SBL::Modules::Module_based_workflow::Vertex labels_loader = workflow.register_loader<Traits::Labels_loader>("Labels Loader");

  SBL::Modules::Module_based_workflow::Vertex alpha_complex_and_labels = workflow.make_conjunction<Alpha_complex_module, Traits::Labels_loader>(alpha_complex_module, labels_loader);

  SBL::Modules::Module_based_workflow::Vertex sclassifier = workflow.register_module<Structure_classifier_module>("Structure Classifier");
  workflow.make_module_flow(alpha_complex_and_labels, sclassifier, &set_alpha_complex_and_labels_for_structure_classifier, "alpha-complex and labels");

  SBL::Modules::Module_based_workflow::Vertex interfaces = workflow.register_module<Interfaces_module>("Molecular Interfaces Builder");
  workflow.make_module_flow(sclassifier, interfaces, &set_classifier_for_interfaces, "classifier");

  workflow.set_end_module(interfaces);

  workflow.parse_command_line(argc, argv);
  workflow.start();
}
