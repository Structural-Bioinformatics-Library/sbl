#include <SBL/CSB/Molecular_structure_traits.hpp>

//Decomposition of a IG / Ag complex onto hierarchical system's labels.
#include <SBL/Models/Atom_with_flat_info_and_annotations_traits.hpp>
#include <SBL/Models/Particle_with_system_label_traits.hpp>
#include <SBL/Models/IGAg_label_traits.hpp>
#include <SBL/Models/Water_label_traits.hpp>
#include <SBL/Models/Extra_label_traits.hpp>

typedef SBL::Models::Atom_with_flat_info_and_annotations_traits_epick     Particle_traits_base;
typedef SBL::Models::IGAg_label_traits                            Partner_label_traits;
typedef SBL::Models::Water_label_traits                           Mediator_label_traits;
typedef SBL::Models::Extra_label_traits                           Extra_label_traits;
typedef SBL::Models::T_Particle_with_system_label_traits
<Particle_traits_base, 
 Partner_label_traits, Mediator_label_traits, Extra_label_traits> Particle_traits;
typedef SBL::CSB::T_Molecular_structure_traits<Particle_traits>   Molecular_structure_traits;

int main()
{
  //Construct automatically the hierarchy associated to IG / Ag
  Molecular_structure_traits::Partner_labels_forest forest;

  //Print into the current output the hierarchy in Dot file format.
  std::ofstream out("labels_forest.dot");
  forest.print_in_dot_format(out);
  out.close();

  return 0;
}
