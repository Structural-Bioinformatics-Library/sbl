//! \addExecutableToApplications{sbl-vorlume-pdb.exe, Computes the volume of a molecular complex from a PDB file, Space_filling_model_surface_volume}

#include <SBL/Models/Default_atom_traits.hpp>

#include "Space_filling_model_surface_volume_traits.hpp"
#include "Space_filling_model_surface_volume_workflow.hpp"

typedef SBL::Models::Default_atom_with_epick_traits Particle_traits;
typedef Particle_traits::Default_atoms_builder      Particles_builder;

typedef T_Space_filling_model_surface_volume_traits_for_particles<Particle_traits, Particles_builder>  Traits;
//hierarchical used for skipping useless info on particles in the xml file
typedef T_Space_filling_model_surface_volume_workflow
<Traits, SBL::IO::T_Hierarchical_serialization_xml_oarchive<typename Traits::Alpha_complex::Vertex> >  Workflow;

int main(int argc, char *argv[])
{
  Workflow workflow("sbl-vorlume-pdb", "This executable takes as input a PDB file.");
  workflow.init();
  workflow.parse_command_line(argc, argv);
  workflow.start();

  return 0;
}

