//! \addExecutableToApplications{sbl-vorlume-pdb-whole-ouput.exe, Computes the volume of a molecular complex from a PDB file, Space_filling_model_surface_volume}

#include <SBL/Models/Atom_with_flat_info_and_annotations_traits.hpp>
#include <SBL/Models/PDB_file_loader.hpp>
// #include <SBL/CSB/Alpha_complex_of_molecular_model.hpp>
// #include <SBL/IO/Alpha_complex_of_molecular_model_molecular_draw.hpp>
#include "Space_filling_model_surface_volume_traits.hpp"
#include "Space_filling_model_surface_volume_workflow.hpp"

typedef SBL::Models::T_Atom_with_flat_info_and_annotations_traits<>           Particle_traits;
typedef Particle_traits::Annotator_default                                    Particle_annotator;

typedef SBL::Models::T_PDB_file_loader<Particle_traits::Molecular_system>           Molecular_geometry_loader;

typedef std::vector<typename Particle_traits::Particle_type>                        Particles_container;

class Particles_builder
{
public:
  template <class OutputIterator>
  OutputIterator operator()(Molecular_geometry_loader& loader, OutputIterator out)const
  {
    return typename Particle_traits::Atom_with_flat_infos_builder()(loader.get_geometric_model(), out);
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
