//! \sbl_add_executable_to_Applications{sbl-intervor-IGAgW-atomic.exe, Provide statistics on a water mediated IG-Ag molecular interface, Space_filling_model_interface}

#include <SBL/Models/Default_annotated_atom_traits.hpp>
#include <SBL/Models/IGAg_label_traits.hpp>
#include <SBL/Models/Water_label_traits.hpp>

#include <SBL/Models/Particle_annotator_collector.hpp>
#include <SBL/Models/Radius_annotator_for_particles_with_annotated_name.hpp>
#include <SBL/Models/Name_annotator_for_atoms.hpp>

#include "Space_filling_model_interface_traits.hpp"
#include "Space_filling_model_interface_workflow.hpp"

struct Annotations 
{
  int         blabla;
  std::string name;
  double      radius;
  friend class access;
  template<class Archive>
  void serialize(Archive& ar, const unsigned BOOST_PFTO int file_version)
  {
    ar & boost::serialization::make_nvp("blabla", this->blabla);

  }
};
      
// namespace boost{
//   namespace serialization{
//     template<class Archive>
//     void serialize(Archive& ar, Annotations& A, const unsigned BOOST_PFTO int file_version)
//     {
//       boost::serialization::serialize(ar, boost::serialization::base_object<SBL::Models::T_Name_and_radius_annotations<double> >(A), file_version);
//       ar & boost::serialization::make_nvp("blabla", A.blabla);
//     }
//   }
// }

typedef SBL::Models::T_Default_annotated_atom_traits<CGAL::Exact_predicates_inexact_constructions_kernel,
						   ESBTL::Default_system_items,
						   Annotations>               Particle_traits_base;
//typedef SBL::Models::Default_annotated_atom_with_epick_traits              Particle_traits_base;
typedef SBL::Models::IGAg_label_traits                                     Partner_labels_traits;
typedef SBL::Models::Water_label_traits                                    Mediator_labels_traits;
typedef Particle_traits_base::Default_atoms_builder                        Particles_builder;

typedef SBL::Models::T_Name_annotator_for_atoms<>                          Name_annotator;
typedef SBL::Models::T_Radius_annotator_for_particles_with_annotated_name
<Particle_traits_base::FT>                                                 Radius_annotator;
typedef SBL::Models::T_Particle_annotator_collector
<Name_annotator, Radius_annotator>                                         Annotations_loader;

typedef T_Space_filling_model_interface_traits<Annotations_loader,
					       Particle_traits_base,
					       Particles_builder,
					       Partner_labels_traits,
					       Mediator_labels_traits>      Traits;


typedef T_Space_filling_model_interface_workflow<Traits>                    Workflow;

int main(int argc, char *argv[])
{
  Workflow workflow("sbl-intervor-IGAgW-atomic", "");
  workflow.start(argc, argv);

  return 0;
}
