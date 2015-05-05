#include <iostream>

//Representation of the atoms, with attached system's label
#include <SBL/Models/Atom_with_flat_info_and_annotations_traits.hpp>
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
#include <SBL/IO/Primitive_labels_loader.hpp>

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
  typedef SBL::IO::T_Primitive_labels_loader<Partner_label_traits, 
						 Mediator_label_traits,
						 Extra_label_traits>              Labels_loader;

  typedef SBL::Models::Atom_with_flat_info_and_annotations_traits_epick                   Particle_traits_base;
  typedef SBL::Models::T_Particle_with_system_label_traits<Particle_traits_base,
							   Partner_label_traits,
							   Mediator_label_traits,
							   Extra_label_traits>    Particle_traits;

  typedef SBL::Models::T_Name_annotator_for_atoms<>                                              Name_annotator;
  typedef SBL::Models::T_Radius_annotator_for_particles_with_annotated_name<Particle_traits::FT> Radius_annotator;
  typedef SBL::Models::T_Particle_annotator_collector<Name_annotator, Radius_annotator>          Annotations_loader;

  typedef SBL::Models::T_PDB_file_loader<Particle_traits::Molecular_system>       Molecular_geometry_loader;
  typedef SBL::CSB::T_Alpha_complex_of_molecular_model<Particle_traits>           Alpha_complex;
  typedef std::vector<Particle_traits::Particle_type>                             Particles_container;

  typedef SBL::CSB::T_Molecular_geometric_model_classifier_for_alpha_complex<Alpha_complex> Molecular_geometric_model_classifier;

  typedef SBL::CSB::T_Molecular_structure_classifier<Particle_traits,
						     Molecular_geometric_model_classifier>  Molecular_structure_classifier;
  typedef SBL::CSB::T_Molecular_interfaces_builder<Particle_traits, 
						   Molecular_geometric_model_classifier>     Molecular_interfaces_builder;
};
typedef SBL::Modules::T_Alpha_complex_of_molecular_model_module<Traits> Alpha_complex_module;
typedef SBL::Modules::T_Molecular_structure_classifier_module<Traits>   Structure_classifier_module;
typedef SBL::Modules::T_Molecular_interfaces_module<Traits>             Interfaces_module;

//Joints
void set_alpha_complex_for_structure_classifier(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
{
  Alpha_complex_module& acomplex_module = (Alpha_complex_module&)module_in;
  Structure_classifier_module& structure_classifier_module = (Structure_classifier_module&)module_out;

  structure_classifier_module.get_molecular_model() = &acomplex_module.get_alpha_complex();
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
  Traits::Annotations_loader* annotator = workflow.register_loader<Traits::Annotations_loader>("Annotations Loader");
  Traits::Molecular_geometry_loader* molecule_loader = workflow.register_loader<Traits::Molecular_geometry_loader>("Molecule File Loader");
  Traits::Labels_loader* labels_loader = workflow.register_loader<Traits::Labels_loader>("Labels Loader");

  SBL::Modules::Module_based_workflow::Vertex alpha_complex_vertex = workflow.register_module<Alpha_complex_module>("Alpha Complex");
  workflow.set_start_module(alpha_complex_vertex);

  SBL::Modules::Module_based_workflow::Vertex structure_classifier_vertex = workflow.register_module<Structure_classifier_module>("Structure Classifier");
  workflow.make_module_flow(alpha_complex_vertex, structure_classifier_vertex, &set_alpha_complex_for_structure_classifier, "alpha-complex and labels");

  SBL::Modules::Module_based_workflow::Vertex interfaces = workflow.register_module<Interfaces_module>("Molecular Interfaces Builder");
  workflow.make_module_flow(structure_classifier_vertex, interfaces, &set_classifier_for_interfaces, "classifier");

  workflow.set_end_module(interfaces);

  workflow.parse_command_line(argc, argv);
  workflow.load();

  Alpha_complex_module& alpha_complex_module = (Alpha_complex_module&)workflow.get_module(alpha_complex_vertex);
  alpha_complex_module.get_particles() = new Alpha_complex_module::Particles_container();
  std::copy(molecule_loader->get_geometric_model().get_model(molecule_loader->get_model_number()).atoms_begin(),
	    molecule_loader->get_geometric_model().get_model(molecule_loader->get_model_number()).atoms_end(),
	    std::back_inserter(*alpha_complex_module.get_particles()));
  for(unsigned i = 0; i < alpha_complex_module.get_particles()->size(); i++)
    (*annotator)((*alpha_complex_module.get_particles())[i]); 

  Structure_classifier_module& classifier_module = (Structure_classifier_module&)workflow.get_module(structure_classifier_vertex);
  classifier_module.get_partner_classifier()  = &labels_loader->get_partner_classifier();
  classifier_module.get_mediator_classifier() = &labels_loader->get_mediator_classifier();
  classifier_module.get_extra_classifier()    = &labels_loader->get_extra_classifier();

  workflow.start();
}
