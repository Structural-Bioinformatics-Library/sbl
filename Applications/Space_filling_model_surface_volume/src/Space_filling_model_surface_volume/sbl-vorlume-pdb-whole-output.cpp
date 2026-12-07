//! \addExecutableToApplications{sbl-vorlume-pdb-whole-ouput.exe, Computes the volume of a molecular complex from a PDB file, Space_filling_model_surface_volume}

#include <SBL/Models/Atom_with_flat_info_and_annotations_traits.hpp>
#include <SBL/IO/Unified_molecular_system_loader.hpp>
#include "Space_filling_model_surface_volume_traits.hpp"
#include "Space_filling_model_surface_volume_workflow.hpp"

#include <boost/archive/xml_oarchive.hpp>

typedef SBL::Models::T_Atom_with_flat_info_and_annotations_traits<>           Particle_traits;
typedef Particle_traits::Annotator_default                                    Particle_annotator;

typedef SBL::IO::T_Unified_molecular_system_loader<Particle_traits::Molecular_system>           Molecular_geometry_loader;

typedef std::vector<Particle_traits::Particle_type>                        Particles_container;

class Particles_builder
{
public:
  template <class OutputIterator>
  OutputIterator operator()(Molecular_geometry_loader& loader, OutputIterator out)const
  {
    return typename Particle_traits::Atom_with_flat_infos_builder()(loader.get_molecular_systems()[0]->get_model(1), out);
  }
};

typedef T_Space_filling_model_surface_volume_traits<Particle_traits, Molecular_geometry_loader, 
						    Particle_annotator,  Particles_container,
						    Particles_builder>                         Traits;
// All particle information are output
typedef T_Space_filling_model_surface_volume_workflow<Traits, boost::archive::xml_oarchive >    Workflow;

int main(int argc, char *argv[])
{    
  Workflow workflow("sbl-vorlume-pdb-whole-output", "This executable takes as input a PDB file.");
  workflow.start(argc, argv);

  return 0;
}
