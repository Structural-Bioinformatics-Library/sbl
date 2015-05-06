#include <SBL/CSB/Molecular_structure_traits.hpp>

//Decomposition of a IG / Ag complex onto hierarchical system's labels.
#include <SBL/Models/Atom_with_flat_info_and_annotations_traits.hpp>
#include <SBL/Models/Particle_with_system_label_traits.hpp>
#include <SBL/Models/Domain_label_traits.hpp>

//(i) defines all the models of system labels
typedef SBL::Models::Domain_label_traits                             Partner_label_traits;

//(ii) defines the particle type enriched with a system's label
typedef SBL::Models::T_Atom_with_flat_info_and_annotations_traits<>  Particle_traits_base;
typedef SBL::Models::T_Particle_with_system_label_traits
<Particle_traits_base, Partner_label_traits>                         Particle_traits;

//(iii) defines a traits class that contains the partners' forest type.
typedef SBL::CSB::T_Molecular_structure_traits<Particle_traits>      Molecular_structure_traits;

int main(int argc, char *argv[])
{
  if(argc < 2)
    return 0;

  //loads the specification file of domains
  Partner_label_traits::Primitive_label_classifier::set_specification_file(argv[1]);
  Partner_label_traits::Primitive_label_classifier classifier;
  classifier.load(true, std::cout);

  //builds and dump the forest
  Molecular_structure_traits::Partner_labels_forest forest;
  std::ofstream out("partners_forest.dot");
  forest.print_in_dot_format(out);
  out.close();

  return 0;
}
