#ifndef _SBL_CSB_ALPHA_COMPLEX_OF_MOLECULAR_MODEL_HPP_
#include <SBL/CSB/Alpha_complex_of_molecular_model.hpp>
#endif

#ifndef _SBL_CSB_MOLECULAR_GEOMETRIC_MODEL_CLASSIFIER_FOR_ALPHA_COMPLEX_HPP_
#include <SBL/CSB/Molecular_geometric_model_classifier_for_alpha_complex.hpp>
#endif

#ifndef _SBL_MODELS_PARTICLE_WITH_SYSTEM_LABEL_TRAITS_HPP_
#include <SBL/Models/Particle_with_system_label_traits.hpp>
#endif

#ifndef _SBL_CSB_MOLECULAR_STRUCTURE_CLASSIFIER_HPP_
#include <SBL/CSB/Molecular_structure_classifier.hpp>
#endif

#ifndef _SBL_GT_UNION_OF_BALLS_BOUNDARY_3_DATA_STRUCTURE_HPP_
#include <SBL/GT/Union_of_balls_boundary_3_data_structure.hpp>
#endif


// List of classes
template <class ParticleTraitsBase, class PartnerLabelsTraits, class MediatorLabelsTraits, bool AtInterfaceOnly = true> class T_Is_in_patch;

/*
 Allows to tune the original Is_in_patch predicate to choose whether
 subsequent analyses will be carried out over the binding patch only
 or all particles belonging to the boundary.
*/

//! \brief Predicate checking that an input particle is in a given patch.
//! \details It is used for defining binding patches for the module
//! SBL::Modules::T_Union_of_balls_boundary_patch_shelling_3 : a
//! binding patch is defined as the particles in a partner that are at
//! the interface with another partner.
template <class ParticleTraitsBase, class PartnerLabelsTraits, class MediatorLabelsTraits, bool AtInterfaceOnly>
class T_Is_in_patch
{
public:
  
  //! \copydoc SBL::Models::T_Particle_with_system_label_traits
  typedef SBL::Models::T_Particle_with_system_label_traits
  <ParticleTraitsBase, PartnerLabelsTraits, MediatorLabelsTraits>                 Particle_traits;
  
  //! \copydoc SBL::CSB::T_Alpha_complex_of_molecular_model
  typedef SBL::CSB::T_Alpha_complex_of_molecular_model<Particle_traits>           Alpha_complex;
  
  //! \copydoc SBL::CSB::T_Molecular_model_classifier_for_alpha_complex
  typedef SBL::CSB::T_Molecular_geometric_model_classifier_for_alpha_complex<Alpha_complex> Molecular_model_classifier;
  
  //! \copydoc SBL::CSB::T_Molecular_structure_classifier
  typedef SBL::CSB::T_Molecular_structure_classifier<Particle_traits,
						     Molecular_model_classifier>  Molecular_structure_classifier;

  //! \copydoc SBL::GT::T_Union_of_balls_boundary_3_data_structure
  typedef SBL::GT::T_Union_of_balls_boundary_3_data_structure<Alpha_complex>      Union_of_balls_boundary_3;

 private:
  
  typename PartnerLabelsTraits::Label    m_label;
  
  typename PartnerLabelsTraits::Label    m_label_other;
  
  // std::set<typename Molecular_structure_classifier::Vertex_handle_with_order> m_particles;
  std::set<typename Molecular_model_classifier::Vertex_handle_with_order> m_particles;

 public:

  T_Is_in_patch(Molecular_structure_classifier* classifier,
	      typename PartnerLabelsTraits::Label label = typename PartnerLabelsTraits::Label(), 
	      typename PartnerLabelsTraits::Label label_other = typename PartnerLabelsTraits::Label());

  void build(Molecular_structure_classifier& classifier, typename PartnerLabelsTraits::Label label, 
	     typename PartnerLabelsTraits::Label label_other);

  bool operator()(typename Union_of_balls_boundary_3::Face_handle face)const;
  
};//end struct T_Is_in_patch

// Implementation

template <class ParticleTraitsBase, class PartnerLabelsTraits, class MediatorLabelsTraits, bool AtInterfaceOnly>
T_Is_in_patch<ParticleTraitsBase, PartnerLabelsTraits, MediatorLabelsTraits, AtInterfaceOnly>::
T_Is_in_patch(Molecular_structure_classifier* classifier, typename PartnerLabelsTraits::Label label, 
	      typename PartnerLabelsTraits::Label label_other)
  : m_label(label),
    m_label_other(label_other)
{
  if(classifier != NULL)
    this->build(*classifier, label, label_other);
}

template <class ParticleTraitsBase, class PartnerLabelsTraits, class MediatorLabelsTraits, bool AtInterfaceOnly>
void 
T_Is_in_patch<ParticleTraitsBase, PartnerLabelsTraits, MediatorLabelsTraits, AtInterfaceOnly>::
build(Molecular_structure_classifier& classifier, 
      typename PartnerLabelsTraits::Label label, typename PartnerLabelsTraits::Label label_other)
{

  if (AtInterfaceOnly){
    classifier.get_particles_at_interface(label, label_other,
					  std::inserter(this->m_particles, this->m_particles.begin()));
    for(unsigned i = 1; i <= MediatorLabelsTraits::get_number_of_primitive_labels(); i++)
      classifier.get_particles_at_interface(label, label_other, typename MediatorLabelsTraits::Label(i),
					    std::inserter(this->m_particles, this->m_particles.begin()));
  }
  else{
    classifier.get_particles(label, std::inserter(this->m_particles, this->m_particles.begin()));
  }
}

template <class ParticleTraitsBase, class PartnerLabelsTraits, class MediatorLabelsTraits, bool AtInterfaceOnly>
bool
T_Is_in_patch<ParticleTraitsBase, PartnerLabelsTraits, MediatorLabelsTraits, AtInterfaceOnly>::
operator()(typename Union_of_balls_boundary_3::Face_handle face)const
{
  return this->m_particles.find(face->get_dual_simplex()) != this->m_particles.end();
}
