//! \sbl_add_program_to_Applications{sbl-vorlume-txt.exe, Computes the volume of a molecular complex from a txt file listing 3D spheres, Space_filling_model_surface_volume}

#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <SBL/Models/Spheres_3_file_loader.hpp>
#include <SBL/Models/Geometric_particle_traits.hpp>

//! [models-definition]
//! [annotators]
typedef CGAL::Exact_predicates_inexact_constructions_kernel                  K;
typedef SBL::Models::T_Geometric_particle_traits<K>                          Particle_traits;
typedef Particle_traits::Annotator_default                                   Particle_annotator;
//! [annotators]

typedef SBL::Models::T_Spheres_3_file_loader<Particle_traits::Particle_type> Molecular_geometry_loader;

typedef std::vector<typename Particle_traits::Particle_type>                 Particles_container;

class Particles_builder
{
public:
  template <class OutputIterator>
  OutputIterator operator()(Molecular_geometry_loader& loader, OutputIterator out)const
  {
    return std::copy(loader.get_geometric_model().begin(), loader.get_geometric_model().end(), out);
  }
};
//! [models-definition]

#include "Space_filling_model_surface_volume_traits.hpp"
#include "Space_filling_model_surface_volume_workflow.hpp"

typedef T_Space_filling_model_surface_volume_traits<Particle_traits, Molecular_geometry_loader, 
						    Particle_annotator,  Particles_container,
						    Particles_builder>                         Traits;
typedef T_Space_filling_model_surface_volume_workflow<Traits>                                  Workflow;

int main(int argc, char *argv[])
{
  Workflow workflow("sbl-vorlume-txt", "This program takes as input a txt file listing 3D spheres.");
  workflow.start(argc, argv);

  return 0;
}
