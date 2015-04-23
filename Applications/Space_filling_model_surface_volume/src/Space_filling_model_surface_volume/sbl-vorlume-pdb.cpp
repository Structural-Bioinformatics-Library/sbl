//! \sbl_add_executable_to_Applications{sbl-vorlume-pdb.exe, Computes the volume of a molecular complex from a PDB file, Space_filling_model_surface_volume}

#include <SBL/Models/Default_annotated_atom_traits.hpp>
#include <SBL/Models/PDB_file_loader.hpp>

typedef SBL::Models::Default_annotated_atom_with_epick_traits             Particle_traits;
typedef SBL::Models::T_PDB_file_loader<Particle_traits::Molecular_system> Molecular_geometric_model_loader;
typedef Particle_traits::Annotator_default                                Particle_annotator;

struct Particles_builder
{
  template <class OutputIterator>
  OutputIterator operator()(Molecular_geometric_model_loader& loader, OutputIterator out)const
  {
    assert(loader.get_data(i).has_model(loader.get_model_number()));
    typename Particle_traits::Default_atoms_builder()(loader.get_data().get_model(loader.get_model_number()), out);
  }
};//end struct Particles_builder

#include "Space_filling_model_surface_volume_traits.hpp"
#include "Space_filling_model_surface_volume_workflow.hpp"

typedef T_Space_filling_model_surface_volume_traits<Particle_traits, Molecular_geometric_model_loader,
						    Particle_annotator, Particles_builder>  Traits;
//hierarchical used for skipping useless info on particles in the xml file
//typedef T_Space_filling_model_surface_volume_workflow<Traits>                             Workflow;
typedef T_Space_filling_model_surface_volume_workflow
<Traits, SBL::IO::T_Hierarchical_serialization_xml_oarchive<Traits::Alpha_complex::Vertex> > Workflow;

int main(int argc, char *argv[])
{
  Workflow workflow("sbl-vorlume-pdb", "This executable takes as input a PDB file.");
  workflow.start(argc, argv);

  return 0;
}

