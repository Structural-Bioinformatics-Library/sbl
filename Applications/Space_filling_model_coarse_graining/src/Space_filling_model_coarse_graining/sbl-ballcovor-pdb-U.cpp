//! \sbl_add_executable_to_Applications{sbl-ballcovor-pdb-U.exe, Coarse grain model of a molecule from an input PDB file (Uniform version), Space_filling_model_coarse_graining}

#include <SBL/Models/Default_annotated_atom_traits.hpp>
#include <SBL/CSB/Alpha_complex_of_molecular_model.hpp>

#include <SBL/Models/PDB_file_loader.hpp>
#include <SBL/Models/Particle_annotator_collector.hpp>
#include <SBL/Models/Radius_annotator_for_particles_with_annotated_name.hpp>
#include <SBL/Models/Name_annotator_for_atoms.hpp>

#include "Space_filling_model_coarse_graining_traits.hpp"
#include "Space_filling_model_coarse_graining_workflow.hpp"

//Alpha complex definition
typedef SBL::Models::Default_annotated_atom_with_epick_traits      Particle_traits;
typedef SBL::CSB::T_Alpha_complex_of_molecular_model
<Particle_traits>                                        Alpha_complex;

//File loader definition
typedef Particle_traits::Molecular_system                Molecular_system;
typedef SBL::Models::T_PDB_file_loader<Molecular_system> File_loader;

typedef SBL::Models::T_Name_annotator_for_atoms<>                         Name_annotator;
typedef SBL::Models::T_Radius_annotator_for_particles_with_annotated_name
<Particle_traits::FT>                                                     Radius_annotator;
typedef SBL::Models::T_Particle_annotator_collector
<Name_annotator, Radius_annotator>                                        Annotations_loader;

//Set the input of the alpha-complex
struct Alpha_complex_input_builder
{
  template <class AlphaComplexModule>
  inline void operator()(File_loader& file_loader, unsigned i, AlphaComplexModule& module)
  {
    assert(file_loader.get_data(i).has_model(file_loader.get_model_number()));
    typename Particle_traits::Default_atoms_builder()(file_loader.get_data(i).get_model(file_loader.get_model_number()),
						      std::back_inserter(module.get_particles()));
    module.get_triangulation().set_added_radius(file_loader.get_radius_of_water_probe());  
  }
};//end struct Alpha_complex_input_builder

typedef T_Space_filling_model_coarse_graining_traits<File_loader,
						     Annotations_loader,
						     Particle_traits::Particle_base,
						     Alpha_complex, Alpha_complex_input_builder>  Traits;
typedef T_Space_filling_model_coarse_graining_workflow<Traits, boost::archive::xml_oarchive>                   Workflow;

int main(int argc, char *argv[])
{
  std::string specific_help = "";
  Workflow workflow("sbl-ballcovor-pdb-U", specific_help, "no loop");
  workflow.start(argc, argv);

  return 0;
}
