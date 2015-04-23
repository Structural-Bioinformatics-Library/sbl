//! \sbl_add_executable_to_Applications{sbl-ballcovor-pdb-U.exe, Coarse grain model of a molecule from an input PDB file (Uniform version), Space_filling_model_coarse_graining}

#include <SBL/Models/Default_annotated_atom_traits.hpp>
#include <SBL/CSB/Alpha_complex_of_molecular_model.hpp>

#include <SBL/Models/PDB_file_loader.hpp>

#include "Space_filling_model_coarse_graining_traits.hpp"
#include "Space_filling_model_coarse_graining_workflow.hpp"

typedef SBL::Models::Default_annotated_atom_with_epick_traits         Particle_traits;
typedef Particle_traits::Annotator_default                            Particle_annotator;
typedef Particle_traits::Molecular_system                             Molecular_system;
typedef SBL::Models::T_PDB_file_loader<Molecular_system>              Molecular_geometric_model_loader;

class Particles_builder
{
public:
  template <class OutputIterator>
  inline OutputIterator operator()(Molecular_geometric_model_loader& loader, unsigned i, std::string& molecule_name, OutputIterator out)const
  {
    assert(loader.get_data(i).has_model(loader.get_model_number()));
    return typename Particle_traits::Default_atoms_builder()(loader.get_data(i).get_model(loader.get_model_number()), out);
  }
};

typedef T_Space_filling_model_coarse_graining_traits<Particle_traits, Molecular_geometric_model_loader, 
						     Particle_annotator,  Particles_builder>                 Traits;
typedef T_Space_filling_model_coarse_graining_workflow<Traits>                                               Workflow;

int main(int argc, char *argv[])
{
  std::string specific_help = "";
  Workflow workflow("sbl-ballcovor-pdb-U", specific_help, "no loop");
  workflow.start(argc, argv);

  return 0;
}
