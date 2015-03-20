//! \addExecutableToApplications{sbl-vorlume-pdb-whole-ouput.exe, Computes the volume of a molecular complex from a PDB file, Space_filling_model_surface_volume}

#include <SBL/Models/PDB_file_loader.hpp>
#include <SBL/Models/Default_annotated_atom_traits.hpp>

#include <SBL/CSB/Alpha_complex_of_molecular_model.hpp>
#include <SBL/IO/Alpha_complex_of_molecular_model_molecular_draw.hpp>

#include "Space_filling_model_surface_volume_traits.hpp"
#include "Space_filling_model_surface_volume_workflow.hpp"

typedef SBL::Models::Default_annotated_atom_with_epick_traits                 Particle_traits;
typedef SBL::Models::T_PDB_file_loader<Particle_traits::Molecular_system>     File_loader;
typedef SBL::CSB::T_Alpha_complex_of_molecular_model<Particle_traits>         Alpha_complex;
typedef Particle_traits:: Annotator_default                                   Annotations_loader;

struct Alpha_complex_input_builder 
{
  template <class AlphaComplexModule>
  void operator()(File_loader& loader, AlphaComplexModule& module)
  {
    assert(loader.get_data().has_model(loader.get_model_number()));
    Particle_traits::Default_atoms_builder()(loader.get_data().get_model(loader.get_model_number()), 
					     std::back_inserter(*module.get_particles()));
  }

};

typedef T_Space_filling_model_surface_volume_traits<File_loader, Annotations_loader, 
						    Particle_traits::Particle_type, 
						    Alpha_complex, Alpha_complex_input_builder>  Traits;
// All particle information are output
typedef T_Space_filling_model_surface_volume_workflow<Traits, boost::archive::xml_oarchive >    Workflow;

int main(int argc, char *argv[])
{    
  Workflow workflow("sbl-vorlume-pdb-whole-output", "This executable takes as input a PDB file.");
  workflow.start(argc, argv);

  return 0;
}
