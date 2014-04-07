#include "ABS-core/CSB/Molecular_structure_traits.hpp"

//Decomposition of a IG / Ag complex onto hierarchical system's labels.
#include "ABS-models/Default_epeck_traits.hpp"
#include "ABS-models/Particle_with_system_label_traits.hpp"
#include "ABS-models/IGAg_label_traits.hpp"
#include "ABS-models/Water_label_traits.hpp"
#include "ABS-models/No_label_traits.hpp"

//Instantiation of the forest, and of its outptu in Dot file format.
typedef T_Particle_with_system_label_traits
<Default_atom_with_epeck_traits, 
 IGAg_label_traits, Water_label_traits, No_label_traits>  Particle_traits;
typedef CSB::T_Molecular_structure_traits<Particle_traits>   IGAg_structure_traits;

int main()
{
  //Construct automatically the hierarchy associated to IG / Ag
  IGAg_structure_traits::Partner_labels_forest forest;

  //Print into the current output the hierarchy in Dot file format.
  forest.print_in_dot_format();

  return 0;
}
