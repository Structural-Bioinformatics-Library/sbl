#include <SBL/Models/Atom_with_flat_info_and_annotations_traits.hpp>
#include <SBL/Models/Chain_label_traits.hpp>
#include <SBL/Models/Particle_with_system_label_traits.hpp>
#include <SBL/Models/PDB_file_loader.hpp>
#include <SBL/CSB/Buried_surface_area.hpp>
#include <SBL/CSB/Molecular_geometric_model_classifier_for_alpha_complex.hpp>
#include <SBL/CSB/Molecular_structure_classifier.hpp>
#include <iostream>

//Modules
#include <SBL/Modules/Alpha_complex_of_molecular_model_module.hpp>
#include <SBL/Modules/Molecular_structure_classifier_module.hpp>
#include <SBL/Modules/Buried_surface_area_with_labels_module.hpp>



typedef SBL::Models::T_Atom_with_flat_info_and_annotations_traits<>                       Particle_traits_base;
typedef SBL::Models::T_Particle_with_system_label_traits<Particle_traits_base, 
							 SBL::Models::Chain_label_traits,
							 SBL::Models::No_label_traits,
							 SBL::Models::Extra_label_traits> Particle_traits;
typedef SBL::Models::T_PDB_file_loader<Particle_traits::Molecular_system>                 Molecular_geometry_loader;
typedef Particle_traits::Annotator_default                                                Particle_annotator;

//Module Traits
class Module_traits
{
public:

  typedef SBL::CSB::T_Buried_surface_area_with_labels<Particle_traits>                      Buried_surface_area;
  
  typedef Buried_surface_area::Alpha_complex                                                Alpha_complex;
  typedef std::vector<Particle_traits::Particle_type>                                       Particles_container;

  typedef SBL::CSB::T_Molecular_geometric_model_classifier_for_alpha_complex<Alpha_complex> Molecular_geometric_model_classifier;
  typedef SBL::CSB::T_Molecular_structure_classifier<Particle_traits,
						     Molecular_geometric_model_classifier>  Molecular_structure_classifier;
};

//Used modules
typedef SBL::Modules::T_Alpha_complex_of_molecular_model_module<Module_traits>               Alpha_complex_module;
typedef SBL::Modules::T_Molecular_structure_classifier_module<Module_traits>                 Molecular_structure_classifier_module;
typedef SBL::Modules::T_Buried_surface_area_with_labels_module<Module_traits>                BSA_module;

int main(int argc, char *argv[]){
  if(argc < 2)
      return -1;
  
  //Loads a PDB file.
  Molecular_geometry_loader loader;
  loader.add_input_file_name(argv[1]);
  loader.load(true, std::cout);

  //Annotates the loaded atoms (default radii + 1.4 A from SAS model).
  Particle_annotator annotator;
  annotator.load(true, std::cout);
  Module_traits::Particles_container atoms;
  for(Particle_traits::Molecular_system::Model::Atoms_iterator it = loader.get_geometric_model().get_model(loader.get_model_number()).atoms_begin();
      it != loader.get_geometric_model().get_model(loader.get_model_number()).atoms_end(); it++)
    for(unsigned i = 0; i < atoms.size(); i++)
    annotator(atoms[i]);

  //initialize and run the alpha-complex module with the loaded atoms
  Alpha_complex_module alpha_complex_module;
  alpha_complex_module.get_particles() = &atoms;
  alpha_complex_module.run(true, std::cout);
  alpha_complex_module.statistics(std::cout);

  //initialize and run the structure classifier module with the alpha-complex
  Molecular_structure_classifier_module classifier_module;
  classifier_module.get_molecular_model() = &alpha_complex_module.get_alpha_complex();
  classifier_module.run(true, std::cout);
  classifier_module.statistics(std::cout);

  //initialize and run the BSA module with the labelled alpha-complex
  BSA_module bsa_module;
  bsa_module.get_alpha_complex() = &alpha_complex_module.get_alpha_complex();
  bsa_module.run(true, std::cout);
  bsa_module.statistics(std::cout);

  return 0;
}

