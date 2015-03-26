//! \addExecutableToApplications{sbl-vorlume-pdb-whole-ouput.exe, Computes the volume of a molecular complex from a PDB file, Space_filling_model_surface_volume}

#include <boost/serialization/serialization.hpp>
#include <boost/serialization/nvp.hpp>
// #include "Annotated_atom_with_epick_trait_with_solvation_parameter.hpp"
#include <SBL/Models/PDB_file_loader.hpp>
#include <SBL/Models/Particle_annotator_collector.hpp>
#include <SBL/Models/Radius_annotator_for_particles_with_annotated_name.hpp>
#include <SBL/Models/Name_annotator_for_atoms.hpp>
#include "Solvation_parameter_annotator_for_atoms.hpp"
#include <SBL/Models/Default_annotated_atom_traits.hpp>

#include <SBL/CSB/Alpha_complex_of_molecular_model.hpp>
#include <SBL/IO/Alpha_complex_of_molecular_model_molecular_draw.hpp>

#include "Space_filling_model_surface_volume_traits.hpp"
#include "Space_filling_model_surface_volume_workflow.hpp"

// typedef SBL::Models::Default_atom_with_epick_traits                       Particle_traits;

struct Annotations : public SBL::Models::T_Name_and_radius_annotations<CGAL::Epick::FT>
{
  double solvation_parameter;
};

namespace boost
{
  namespace serialization
  {

    template <class Archive>
    inline void serialize(Archive& ar, Annotations& ann, boost::serialization::version_type version)
    {
      serialize(ar, boost::serialization::base_object<SBL::Models::T_Name_and_radius_annotations<CGAL::Epick::FT> >(ann), version);
      ar & boost::serialization::make_nvp("solvation_parameter", ann.solvation_parameter);
    }
  }

}

typedef SBL::Models::T_Default_annotated_atom_traits<CGAL::Epick, ESBTL::Default_system_items, Annotations> Particle_traits;
//typedef SBL::Models::Annotated_atom_with_epick_traits_with_solvation_parameter           Particle_traits;
typedef SBL::Models::T_PDB_file_loader<Particle_traits::Molecular_system> File_loader;
typedef SBL::CSB::T_Alpha_complex_of_molecular_model<Particle_traits>     Alpha_complex;

typedef SBL::Models::T_Name_annotator_for_atoms<>                          Name_annotator;
typedef SBL::Models::T_Radius_annotator_for_particles_with_annotated_name
<Particle_traits::FT>                                                 Radius_annotator;
typedef SBL::Models::T_Solvation_parameter_annotator_for_atoms<>             Solvation_parameter_annotator;
typedef SBL::Models::T_Particle_annotator_collector
<Name_annotator, Radius_annotator>          Annotations_loader_base;

typedef SBL::Models::T_Particle_annotator_collector
<Annotations_loader_base, Solvation_parameter_annotator>          Annotations_loader;

struct Alpha_complex_input_builder 
{
  template <class AlphaComplexModule>
  void operator()(File_loader& loader, AlphaComplexModule& module)
  {
    assert(loader.get_data().has_model(loader.get_model_number()));
    Particle_traits::Default_atoms_builder()(loader.get_data().get_model(loader.get_model_number()), 
					     std::back_inserter(module.get_particles()));
    // sm_modif
    // module.get_triangulation().set_added_radius(loader.get_radius_of_water_probe());    
  }

};

typedef T_Space_filling_model_surface_volume_traits<File_loader, Annotations_loader, 
						    Particle_traits::Particle_base,
						    Alpha_complex, Alpha_complex_input_builder>  Traits;
// All particle information are output
typedef T_Space_filling_model_surface_volume_workflow
<Traits, boost::archive::xml_oarchive >             Workflow;

int main(int argc, char *argv[])
{
  Workflow workflow("sbl-vorlume-pdb-whole-output", "This executable takes as input a PDB file.");
  workflow.start(argc, argv);

  return 0;
}









/*
#include <SBL/Models/Default_atom_traits.hpp>

#include "Space_filling_model_surface_volume_traits.hpp"
#include "Space_filling_model_surface_volume_manager_whole_output.hpp"

typedef SBL::Models::Default_atom_with_epick_traits Particle_traits;
typedef Particle_traits::Default_atoms_builder      Particles_builder;

typedef T_Space_filling_model_surface_volume_traits_for_particles<Particle_traits, Particles_builder>  Traits;
typedef T_Space_filling_model_surface_volume_manager<Traits>                                           Manager;

int main(int argc, char *argv[])
{
  Manager manager("sbl-vorlume-pdb-whole-output", "This executable takes as input a PDB file.");
  manager.parse_command_line(argc, argv);
  manager.run_application();

  return 0;
}

*/
