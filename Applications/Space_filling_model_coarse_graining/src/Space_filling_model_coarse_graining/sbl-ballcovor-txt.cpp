//! \sbl_add_executable_to_Applications{sbl-ballcovor-txt.exe, Coarse grain model of a list of input spheres in a plain txt file, Space_filling_model_coarse_graining}

#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <SBL/Models/Spheres_3_file_loader.hpp>
#include <SBL/Models/Geometric_particle_traits.hpp>
#include <SBL/Models/No_particle_annotator.hpp>
#include "Space_filling_model_coarse_graining_traits.hpp"
#include "Space_filling_model_coarse_graining_workflow.hpp"


typedef CGAL::Exact_predicates_inexact_constructions_kernel                  K;
typedef SBL::Models::T_Geometric_particle_traits<K>                          Particle_traits;
typedef SBL::Models::No_particle_annotator                                   Particle_annotator;
typedef SBL::Models::T_Spheres_3_file_loader<Particle_traits::Particle_type> Molecular_geometric_model_loader;

class Particles_builder
{
public:
  template <class OutputIterator>
  inline OutputIterator operator()(Molecular_geometric_model_loader& loader, unsigned i, std::string& molecule_name, OutputIterator out)const
  {
    return std::copy(loader.get_data(i).begin(), loader.get_data(i).end(), out);
  }
};

//Instantiation of the application
typedef T_Space_filling_model_coarse_graining_traits<Particle_traits, Molecular_geometric_model_loader, 
						     Particle_annotator,  Particles_builder>                 Traits;
typedef T_Space_filling_model_coarse_graining_workflow<Traits>                                               Workflow;

int main(int argc, char *argv[])
{
  std::string specific_help = "";
  Workflow workflow("sbl-ballcovor-txt", specific_help, "no loop");
  workflow.start(argc, argv);

  return 0;
}
