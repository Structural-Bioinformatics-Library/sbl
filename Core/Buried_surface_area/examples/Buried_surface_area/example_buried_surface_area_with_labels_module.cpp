#include <iostream>

//Load a PDB file
#include <SBL/Models/PDB_file_loader.hpp>
//Particles definition: a simple atom
#include <SBL/Models/Atom_with_flat_info_and_annotations_traits.hpp>
//Make one label per chain
#include <SBL/Models/Chain_label_traits.hpp>
//Adding Labels
#include <SBL/Models/Particle_with_system_label_traits.hpp>

//Annotations as radius
#include <SBL/Models/Particle_annotator_collector.hpp>
#include <SBL/Models/Radius_annotator_for_particles_with_annotated_name.hpp>
#include <SBL/Models/Name_annotator_for_atoms.hpp>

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
class Traits
{
public:
  typedef SBL::Models::Atom_with_flat_info_and_annotations_traits_epick                   Particle_traits_base;
  typedef SBL::Models::T_Particle_with_system_label_traits
  <Particle_traits_base, SBL::Models::Chain_label_traits, 
   SBL::Models::No_label_traits, SBL::Models::Extra_label_traits>                 Particle_traits;

  typedef SBL::Models::T_Name_annotator_for_atoms<>                                              Name_annotator;
  typedef SBL::Models::T_Radius_annotator_for_particles_with_annotated_name<Particle_traits::FT> Radius_annotator;
  typedef SBL::Models::T_Particle_annotator_collector<Name_annotator, Radius_annotator>          Annotations_loader;

  typedef SBL::Models::T_PDB_file_loader<Particle_traits::Molecular_system>       Molecular_geometry_loader;
  typedef SBL::Models::T_Primitive_labels_loader
  <SBL::Models::Chain_label_traits, SBL::Models::No_label_traits, 
   SBL::Models::Extra_label_traits>                                               Labels_loader;

  typedef SBL::CSB::T_Alpha_complex_of_molecular_model<Particle_traits>           Alpha_complex;
  typedef std::vector<Particle_traits::Particle_type>                             Particles_container;

  typedef SBL::CSB::T_Molecular_geometric_model_classifier_for_alpha_complex<Alpha_complex> Molecular_geometric_model_classifier;

  typedef SBL::CSB::T_Molecular_structure_classifier<Particle_traits,
						     Molecular_geometric_model_classifier>  Molecular_structure_classifier;
};

typedef SBL::Modules::T_Alpha_complex_of_molecular_model_module<Traits>           Alpha_complex_module;
typedef SBL::Modules::T_Molecular_structure_classifier_module<Traits>             Structure_classifier_module;
typedef SBL::Modules::T_Buried_surface_area_with_labels_module<Traits>            BSA_module;


void set_alpha_complex_for_structure_classifier(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
{
  Alpha_complex_module& acomplex = (Alpha_complex_module&)module_in;
  Structure_classifier_module& classifier_module = (Structure_classifier_module&)module_out;

  classifier_module.get_molecular_model() = &acomplex.get_alpha_complex();
}

void set_alpha_complex_for_bsa(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
{
  Structure_classifier_module& structure_classifier_module = (Structure_classifier_module&)module_in;
  BSA_module& bsa_module = (BSA_module&)module_out;

  bsa_module.get_alpha_complex() = &structure_classifier_module.get_classifier().get_model_classifier().get_geometric_model();
}

int main(int argc, char *argv[]){

  SBL::Modules::Module_based_workflow workflow;
  Traits::Annotations_loader* annotator = workflow.register_loader<Traits::Annotations_loader>("Annotations Loader");
  Traits::Molecular_geometry_loader* molecule_loader = workflow.register_loader<Traits::Molecular_geometry_loader>("Molecule File Loader");
  Traits::Labels_loader* labels_loader = workflow.register_loader<Traits::Labels_loader>("Labels Loader");

  SBL::Modules::Module_based_workflow::Vertex alpha_complex_vertex = workflow.register_module<Alpha_complex_module>("Alpha Complex");
  workflow.set_start_module(alpha_complex_vertex);

  SBL::Modules::Module_based_workflow::Vertex structure_classifier_vertex = workflow.register_module<Structure_classifier_module>("Structure Classifier");
  workflow.make_module_flow(alpha_complex_vertex, structure_classifier_vertex, &set_alpha_complex_for_structure_classifier, "alpha-complex and labels");

  SBL::Modules::Module_based_workflow::Vertex bsa_module = workflow.register_module<BSA_module>("BSA");
  workflow.make_module_flow(structure_classifier_vertex, bsa_module, &set_alpha_complex_for_bsa, "alpha-complex");
  
  workflow.set_end_module(bsa_module);
  
  workflow.parse_command_line(argc, argv);
  workflow.load();

  Alpha_complex_module& alpha_complex_module = (Alpha_complex_module&)workflow.get_module(alpha_complex_vertex);
  alpha_complex_module.get_particles() = new Alpha_complex_module::Particles_container();
  std::copy(molecule_loader->get_data().get_model(molecule_loader->get_model_number()).atoms_begin(),
	    molecule_loader->get_data().get_model(molecule_loader->get_model_number()).atoms_end(),
	    std::back_inserter(*alpha_complex_module.get_particles()));
  for(unsigned i = 0; i < alpha_complex_module.get_particles()->size(); i++)
    (*annotator)((*alpha_complex_module.get_particles())[i]); 

  Structure_classifier_module& classifier_module = (Structure_classifier_module&)workflow.get_module(structure_classifier_vertex);
  classifier_module.get_partner_classifier()  = &labels_loader->get_partner_classifier();
  classifier_module.get_mediator_classifier() = &labels_loader->get_mediator_classifier();
  classifier_module.get_extra_classifier()    = &labels_loader->get_extra_classifier();

  workflow.start();

  return 0;
}

