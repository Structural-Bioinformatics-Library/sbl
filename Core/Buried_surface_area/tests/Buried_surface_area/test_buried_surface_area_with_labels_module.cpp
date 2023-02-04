#include <SBL/Models/Atom_with_flat_info_and_annotations_traits.hpp>
#include <SBL/Models/Chain_label_traits.hpp>
#include <SBL/Models/Particle_with_system_label_traits.hpp>
#include <SBL/Models/PDB_file_loader.hpp>
#include <SBL/CSB/Buried_surface_area.hpp>
#include <iostream>

#include <SBL/CSB/Buried_surface_area_particle_visitor.hpp>

//Module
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
  typedef SBL::CSB::T_Alpha_complex_of_molecular_model<Particle_traits>                     Alpha_complex;
  typedef SBL::CSB::T_BSA_record_atomic<SBL::Models::Chain_label_traits,
      Particle_traits_base::Particle_type>                                                  Particle_BSA_record;
};

//Module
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
  std::vector<Particle_traits::Particle_type> atoms(loader.get_geometric_model().atoms_begin(),
						    loader.get_geometric_model().atoms_end());
  for(unsigned i = 0; i < atoms.size(); i++)
    annotator(atoms[i]);

  //Builds the alpha-complex of the loaded atoms.
  Module_traits::Alpha_complex::Triangulation T(atoms.begin(), atoms.end());
  Module_traits::Alpha_complex A(T);

  //Attribute a label to all particles.
  SBL::Models::Chain_label_traits::Primitive_label_classifier chain_label_classifier;
  SBL::Models::No_label_traits::Primitive_label_classifier    no_label_classifier;
  SBL::Models::Extra_label_traits::Primitive_label_classifier extra_label_classifier;
  for(Module_traits::Alpha_complex::Finite_vertices_iterator it = A.finite_vertices_begin(); it != A.finite_vertices_end(); it++)
    it->get_particle().set_system_label(chain_label_classifier, no_label_classifier, extra_label_classifier);

  //initialize and run the BSA module with the labelled alpha-complex
  BSA_module bsa_module;
  bsa_module.get_alpha_complex() = &A;
  bsa_module.run(true, std::cout);
  bsa_module.statistics(std::cout);

  return 0;
}

