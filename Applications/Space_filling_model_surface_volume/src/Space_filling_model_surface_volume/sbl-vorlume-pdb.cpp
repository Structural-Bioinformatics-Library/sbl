//! \sbl_add_program_to_Applications{sbl-vorlume-pdb.exe, Computes the volume of a molecular complex from a PDB file, Space_filling_model_surface_volume}


#include <boost/archive/xml_oarchive.hpp>
#include <SBL/Models/Atom_with_flat_info_and_annotations_traits.hpp>
#include <SBL/Models/PDB_file_loader.hpp>
#include "Space_filling_model_surface_volume_traits.hpp"
#include "Space_filling_model_surface_volume_workflow.hpp"

//! [models-definition]
//! [annotators]
typedef SBL::Models::T_Atom_with_flat_info_and_annotations_traits<>                 Particle_traits;
typedef Particle_traits::Annotator_default                                          Particle_annotator;
//! [annotators]

typedef SBL::Models::T_PDB_file_loader<Particle_traits::Molecular_system>           Molecular_geometry_loader;

typedef std::vector<Particle_traits::Particle_type>                        Particles_container;

class Particles_builder
{
public:
  template <class OutputIterator>
  OutputIterator operator()(Molecular_geometry_loader& loader, OutputIterator out)const
  {
    return typename Particle_traits::Atom_with_flat_infos_builder()(loader.get_geometric_model(), out);
  }
};
//! [models-definition]


typedef T_Space_filling_model_surface_volume_traits<Particle_traits, Molecular_geometry_loader, 
						    Particle_annotator,  Particles_container,
						    Particles_builder>                            Traits;

//multiple archives used for skipping useless info on particles in the xml file
#ifdef WINDOWS_PLATFORM
typedef T_Space_filling_model_surface_volume_workflow<Traits>                                     Workflow;
#else
typedef T_Space_filling_model_surface_volume_workflow
<Traits, SBL::IO::T_Multiple_archives_serialization_xml_oarchive<Traits::Alpha_complex::Vertex> > Workflow;
#endif

int main(int argc, char *argv[])
{
  Workflow workflow("sbl-vorlume-pdb", "This program takes as input a PDB file.");
  workflow.start(argc, argv);

  return 0;
}

