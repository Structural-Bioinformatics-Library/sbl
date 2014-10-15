//! \addExecutableToApplications{sbl-vorlume-pdb.exe, Computes the volume of a molecular complex from a PDB file, Space_filling_model_surface_volume}


#include <SBL/Models/Default_annotated_atom_traits.hpp>
#include <SBL/Models/PDB_file_loader.hpp>
#include <SBL/Models/Particle_annotator_collector.hpp>
#include <SBL/Models/Radius_annotator_for_particles_with_annotated_name.hpp>
#include <SBL/Models/Name_annotator_for_atoms.hpp>
#include <SBL/Models/No_particle_annotator.hpp>

#include <SBL/CSB/Alpha_complex_of_molecular_model.hpp>
#include <SBL/IO/Alpha_complex_of_molecular_model_VMD_draw.hpp>

#include "Space_filling_model_surface_volume_traits.hpp"
#include "Space_filling_model_surface_volume_workflow.hpp"

typedef SBL::Models::Default_annotated_atom_with_epick_traits             Particle_traits;
typedef SBL::Models::T_PDB_file_loader<Particle_traits::Molecular_system> File_loader;
typedef SBL::Models::T_Name_annotator_for_atoms<>                         Name_annotator;
typedef SBL::Models::T_Radius_annotator_for_particles_with_annotated_name
<Particle_traits::FT>                                                     Radius_annotator;
typedef SBL::Models::T_Particle_annotator_collector
<Name_annotator, Radius_annotator>                                        Annotations_loader;

typedef SBL::CSB::T_Alpha_complex_of_molecular_model<Particle_traits>     Alpha_complex;

struct Alpha_complex_input_builder 
{
  template <class AlphaComplexModule>
  void operator()(File_loader& loader, AlphaComplexModule& module)
  {
    assert(loader.get_data().has_model(loader.get_model_number()));
    Particle_traits::Default_atoms_builder()(loader.get_data().get_model(loader.get_model_number()), 
					     std::back_inserter(module.get_particles()));
    module.get_triangulation().set_added_radius(loader.get_radius_of_water_probe());    
  }

};

typedef T_Space_filling_model_surface_volume_traits<File_loader, Annotations_loader, 
						    Particle_traits::Particle_base, 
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

