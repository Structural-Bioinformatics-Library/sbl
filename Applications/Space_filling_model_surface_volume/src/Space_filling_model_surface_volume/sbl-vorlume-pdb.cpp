//! \sbl_add_executable_to_Applications{sbl-vorlume-pdb.exe, Computes the volume of a molecular complex from a PDB file, Space_filling_model_surface_volume}

#include <SBL/Models/Generic_annotator.hpp>
#include <SBL/Models/Default_annotated_atom_traits.hpp>
#include <SBL/Models/PDB_file_loader.hpp>
#include <SBL/CSB/Alpha_complex_of_molecular_model.hpp>
#include <SBL/IO/Alpha_complex_of_molecular_model_molecular_draw.hpp>

#include "Space_filling_model_surface_volume_traits.hpp"
#include "Space_filling_model_surface_volume_workflow.hpp"

typedef SBL::Models::Default_annotated_atom_with_epick_traits             Particle_traits;
typedef SBL::Models::T_PDB_file_loader<Particle_traits::Molecular_system> File_loader;

typedef Particle_traits::Annotator_default                                Annotations_loader;

typedef SBL::CSB::T_Alpha_complex_of_molecular_model<Particle_traits>     Alpha_complex;


//Set the input of the alpha-complex
struct Alpha_complex_input_builder
{
  template <class AlphaComplexModule>
  inline void operator()(File_loader& file_loader, AlphaComplexModule& module)
  {
    assert(file_loader.get_data(i).has_model(file_loader.get_model_number()));
    typename Particle_traits::Default_atoms_builder()(file_loader.get_data(i).get_model(file_loader.get_model_number()),
						      std::back_inserter(*module.get_particles()));
  }
};//end struct Alpha_complex_input_builder

typedef T_Space_filling_model_surface_volume_traits<File_loader, Annotations_loader, 
						    Particle_traits::Particle_type, 
						    Alpha_complex, Alpha_complex_input_builder>  Traits;
//hierarchical used for skipping useless info on particles in the xml file
typedef T_Space_filling_model_surface_volume_workflow
<Traits, SBL::IO::T_Hierarchical_serialization_xml_oarchive<Alpha_complex::Vertex> >             Workflow;

int main(int argc, char *argv[])
{
  Workflow workflow("sbl-vorlume-pdb", "This executable takes as input a PDB file.");
  workflow.start(argc, argv);

  return 0;
}

