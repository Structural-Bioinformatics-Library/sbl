//! \sbl_add_executable_to_Applications{sbl-vorlume-txt.exe, Computes the volume of a molecular complex from a txt file listing 3D spheres, Space_filling_model_surface_volume}

#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <SBL/Models/Spheres_3_file_loader.hpp>
#include <SBL/Models/Geometric_particle_traits.hpp>


typedef CGAL::Exact_predicates_inexact_constructions_kernel                  K;
typedef SBL::Models::T_Geometric_particle_traits<K>                          Particle_traits;
typedef Particle_traits::Annotator_default                                   Particle_annotator;
typedef SBL::Models::T_Spheres_3_file_loader<Particle_traits::Particle_type> Molecular_geometric_model_loader;

struct Particles_builder
{
  template <class OutputIterator>
  OutputIterator operator()(Molecular_geometric_model_loader& loader, OutputIterator out)const
  {
    return std::copy(loader.get_data().begin(), loader.get_data().end(), out);
  }
};

#include "Space_filling_model_surface_volume_traits.hpp"
#include "Space_filling_model_surface_volume_workflow.hpp"

typedef T_Space_filling_model_surface_volume_traits<Particle_traits, Molecular_geometric_model_loader, 
						    Particle_annotator,  Particles_builder> Traits;
typedef T_Space_filling_model_surface_volume_workflow<Traits>                               Workflow;

int main(int argc, char *argv[])
{
  Workflow workflow("sbl-vorlume-txt", "This executable takes as input a txt file listing 3D spheres.");
  workflow.start(argc, argv);

  return 0;
}
