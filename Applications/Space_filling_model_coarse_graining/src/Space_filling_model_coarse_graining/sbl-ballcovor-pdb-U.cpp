//! \sbl_add_program_to_Applications{sbl-ballcovor-pdb-U.exe, Coarse grain model of a molecule from an input PDB file (Uniform version), Space_filling_model_coarse_graining}

#include <SBL/Models/Atom_with_flat_info_and_annotations_traits.hpp>
#include <SBL/Models/PDB_file_loader.hpp>

#include "Space_filling_model_coarse_graining_traits.hpp"
#include "Space_filling_model_coarse_graining_workflow.hpp"

typedef SBL::Models::T_Atom_with_flat_info_and_annotations_traits<>   Particle_traits;
typedef Particle_traits::Annotator_default                            Particle_annotator;
typedef Particle_traits::Molecular_system                             Molecular_system;
typedef SBL::Models::T_PDB_file_loader<Molecular_system>              Molecular_geometry_loader;

class Particles_builder
{
public:
  template <class OutputIterator>
  inline OutputIterator operator()(Molecular_geometry_loader& loader, unsigned i, std::string& molecule_name, OutputIterator out)const
  {
    assert(loader.get_geometric_model(i).has_model(loader.get_model_number()));
    return typename Particle_traits::Atom_with_flat_infos_builder()(loader.get_geometric_model(i).get_model(loader.get_model_number()), out);
  }
};

typedef T_Space_filling_model_coarse_graining_traits<Particle_traits, Molecular_geometry_loader, 
						     Particle_annotator,  Particles_builder>                 Traits;
typedef T_Space_filling_model_coarse_graining_workflow<Traits>                                               Workflow;

int main(int argc, char *argv[])
{
  std::string specific_help = "";
  Workflow workflow("sbl-ballcovor-pdb-U", specific_help, "no loop");
  workflow.start(argc, argv);

  return 0;
}
