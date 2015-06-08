#ifndef _SPACE_FILLING_MODEL_SHELLING_DIAGRAM_SURFACE_ENCODING_TRAITS_EXTRA_STATS_HPP_
#define _SPACE_FILLING_MODEL_SHELLING_DIAGRAM_SURFACE_ENCODING_TRAITS_EXTRA_STATS_HPP_

/**
   \file Space_filling_model_shelling_diagram_surface_encoding_traits_extra_stats.hpp

   \brief  Traits class for instantiating the workflow T_Space_filling_model_shelling_diagram_surface_encoding_workflow.

   \author  Frederic Cazals and Tom Dreyfus (Modifs by Simon Marillet)

*/

//Biological models

#ifndef _SBL_MODELS_EXTRA_LABEL_TRAITS_HPP_
#include <SBL/Models/Extra_label_traits.hpp>
#endif

#ifndef _SBL_MODELS_PARTICLE_WITH_SYSTEM_LABEL_TRAITS_HPP_
#include <SBL/Models/Particle_with_system_label_traits.hpp>
#endif

#ifndef _SBL_MODELS_PDB_FILE_LOADER_HPP_
#include <SBL/Models/PDB_file_loader.hpp>
#endif

#ifndef _SBL_IO_PRIMITIVE_LABELS_LOADER_HPP_
#include <SBL/IO/Primitive_labels_loader.hpp>
#endif

//Requirements for modules

#ifndef _SBL_CSB_ALPHA_COMPLEX_OF_MOLECULAR_MODEL_HPP_
#include <SBL/CSB/Alpha_complex_of_molecular_model.hpp>
#endif

#ifndef _SBL_CSB_MOLECULAR_GEOMETRIC_MODEL_CLASSIFIER_FOR_ALPHA_COMPLEX_HPP_
#include <SBL/CSB/Molecular_geometric_model_classifier_for_alpha_complex.hpp>
#endif

#ifndef _SBL_CSB_MOLECULAR_STRUCTURE_CLASSIFIER_HPP_
#include <SBL/CSB/Molecular_structure_classifier.hpp>
#endif

#ifndef _SBL_GT_UNION_OF_BALLS_BOUNDARY_3_DATA_STRUCTURE_HPP_
#include <SBL/GT/Union_of_balls_boundary_3_data_structure.hpp>
#endif

#ifndef _SBL_GT_UNION_OF_BALLS_BOUNDARY_PATCH_SHELLING_3_HPP_
#include <SBL/GT/Union_of_balls_boundary_patch_shelling_3.hpp>
#endif

#ifndef _SBL_IO_ALPHA_COMPLEX_OF_MOLECULAR_MODEL_MOLECULAR_DRAW_HPP_
#include <SBL/IO/Alpha_complex_of_molecular_model_molecular_draw.hpp>
#endif

#ifndef _IS_IN_PATCH_HPP_
#include "Is_in_patch.hpp"
#endif

//List of classes
// template <bool is_at_interface, class AnnotationsLoader, class ParticleTraitsBase, class ParticlesBuilder, class PartnerLabelsTraits, class MediatorLabelsTraits>
template <bool is_at_interface, class ParticleTraitsBase, class PartnerLabelsTraits, class MediatorLabelsTraits, class ParticleAnnotator, class ParticlesBuilder>
struct T_Space_filling_model_shelling_diagram_surface_encoding_traits_extra_stats;

/**
   \addPackageComponent{Space_filling_model_shelling_diagram_surface_encoding, T_Space_filling_model_shelling_diagram_surface_encoding_traits_extra_stats,
   Traits class for instantiating the workflow T_Space_filling_model_shelling_diagram_surface_encoding_workflow.,

   \details The three main features that are parametrized are:

   \li the type of the input particles (atoms or pseudo-atoms\, see
   \refPackage{ParticleTraits})\, defined by the first template
   argument\,

   \li the way to build the input particles from a collection of atoms
   (in particular when the particles' type is pseudo-atom\, see
   \refPackage{ParticleTraits})\, defined by the second template
   argument\,

   \li the types of system's labels for the partners and the mediators
   (see \refPackage{MolecularSystemLabelsTraits})\, defined by the two last
   template arguments.

   Note that the extra labels are always represented using the model
   SBL::Models::Extra_label_traits\, that provides one label for all
   the extra particles.

   \tparam AnnotationLoaders It follows the concept \refPackage{ParticleAnnotator}.

   \tparam ParticleTraitsBase Traits class defining the type of particles (atoms or pseudo-atoms) following the concept \refPackage{ParticleTraits}.

   \tparam ParticlesBuilder Functor building the particles to be used in the application from the atoms loaded from a PDB file (see \refPackage{ParticleTraits} for more details).

   \tparam PartnerLabelsTraits Traits class defining the type of system's labels for the partners following the concept \refPackage{MolecularSystemLabelsTraits}.

   \tparam MediatorLabelsTraits Traits class defining the type of system's labels for the mediators following the concept \refPackage{MolecularSystemLabelsTraits}.
   }
*/
// template <bool is_at_interface, class AnnotationsLoader, class ParticleTraitsBase, class ParticlesBuilder, class PartnerLabelsTraits, class MediatorLabelsTraits>
template <bool is_at_interface, class ParticleTraitsBase, class PartnerLabelsTraits, class MediatorLabelsTraits, class ParticleAnnotator, class ParticlesBuilder>
struct T_Space_filling_model_shelling_diagram_surface_encoding_traits_extra_stats
{
     
  //! \copydoc SBL::Models::T_PDB_file_loader
  typedef SBL::Models::T_PDB_file_loader
  <typename ParticleTraitsBase::Molecular_system>                                 Molecular_geometry_loader;

  //! Loader of annotations for the input particles.
  typedef ParticleAnnotator                                                       Particle_annotator;

  //! \brief Functor building the particles to be used in the application from the atoms loaded from a PDB file.
  //! \details See \refPackage{ParticleTraits} for more details.
  typedef ParticlesBuilder                                                        Particles_builder;

  //! \copydoc SBL::IO::T_Primitive_labels_loader
  typedef SBL::IO::T_Primitive_labels_loader
  <PartnerLabelsTraits, MediatorLabelsTraits>                                     Labels_loader;

  //! Traits class defining the type of system's labels for the partners following the concept \refPackage{MolecularSystemLabelsTraits}.
  typedef PartnerLabelsTraits                                                     Partner_labels_traits;

  //! \copydoc SBL::Models::T_Particle_with_system_label_traits
  typedef SBL::Models::T_Particle_with_system_label_traits
  <ParticleTraitsBase, PartnerLabelsTraits, MediatorLabelsTraits>                 Particle_traits;

  //! \brief Container for the input particles (atoms or pseudo-atoms).
  //! \details See \refPackage{ParticleTraits} for more details.
  typedef typename std::vector<typename Particle_traits::Particle_type>           Particles_container;

  //! \copydoc SBL::CSB::T_Alpha_complex_of_molecular_model
  typedef SBL::CSB::T_Alpha_complex_of_molecular_model<Particle_traits>           Alpha_complex;

  //! \copydoc SBL::CSB::T_Molecular_geometric_model_classifier_for_alpha_complex
  typedef SBL::CSB::T_Molecular_geometric_model_classifier_for_alpha_complex<Alpha_complex> Molecular_geometric_model_classifier;

  //! \copydoc SBL::CSB::T_Molecular_structure_classifier
  typedef SBL::CSB::T_Molecular_structure_classifier<Particle_traits,
						     Molecular_geometric_model_classifier>  Molecular_structure_classifier;

  //! \copydoc SBL::GT::T_Union_of_balls_boundary_3_data_structure
  typedef SBL::GT::T_Union_of_balls_boundary_3_data_structure<Alpha_complex>      Union_of_balls_boundary_3;

  // struct Is_in_patch;
  typedef T_Is_in_patch<ParticleTraitsBase, PartnerLabelsTraits, 
			MediatorLabelsTraits, is_at_interface>                    Is_in_patch;      

  //! \copydoc SBL::GT::T_Union_of_balls_boundary_patch_shelling_3
  typedef SBL::GT::T_Union_of_balls_boundary_patch_shelling_3
  <Union_of_balls_boundary_3, Is_in_patch>                                    Union_of_balls_boundary_patch_shelling_3;

  //! @}
  
};//end struct T_Space_filling_model_shelling_diagram_surface_encoding_traits_extra_stats

//Implementation

/*

//! \brief Predicate checking that an input particle is in a given patch.
//! \details It is used for defining binding patches for the module
//! SBL::Modules::T_Union_of_balls_boundary_patch_shelling_3 : a
//! binding patch is defined as the particles in a partner that are at
//! the interface with another partner.
template <bool is_at_interface, class AnnotationsLoader, class ParticleTraitsBase, class ParticlesBuilder, class PartnerLabelsTraits, class MediatorLabelsTraits>
struct T_Space_filling_model_shelling_diagram_surface_encoding_traits_extra_stats<AnnotationsLoader, ParticleTraitsBase, ParticlesBuilder, PartnerLabelsTraits, MediatorLabelsTraits>::
  Is_in_patch
{
private:
  
  typename PartnerLabelsTraits::Label    m_label;
  
  typename PartnerLabelsTraits::Label    m_label_other;
  
  std::set<typename Molecular_structure_classifier::Particle_handle_with_order> m_interface;

public:

  inline Is_in_patch(Molecular_structure_classifier* classifier = NULL,
		     typename PartnerLabelsTraits::Label label = typename PartnerLabelsTraits::Label(), 
		     typename PartnerLabelsTraits::Label label_other = typename PartnerLabelsTraits::Label())
    : m_label(label),
      m_label_other(label_other)
  {
    if(classifier != NULL)
      this->build(*classifier, label, label_other);
  }

  inline void build(Molecular_structure_classifier& classifier,
		    typename PartnerLabelsTraits::Label label,
		    typename PartnerLabelsTraits::Label label_other)
  {
    classifier.get_particles_at_interface(label, label_other,
					  std::inserter(this->m_interface, this->m_interface.begin()));
    for(unsigned i = 1; i <= MediatorLabelsTraits::get_number_of_primitive_labels(); i++)
      classifier.get_particles_at_interface(label, label_other, typename MediatorLabelsTraits::Label(i),
					    std::inserter(this->m_interface, this->m_interface.begin()));
  }
  
  inline bool operator()(typename Union_of_balls_boundary_3::Face_handle face)const
  {
    return this->m_interface.find(face->get_dual_simplex()) != this->m_interface.end();
  }
  
};//end struct Is_in_patch



template <bool is_at_interface, class AnnotationsLoader, class ParticleTraitsBase, class ParticlesBuilder, class PartnerLabelsTraits, class MediatorLabelsTraits>
struct T_Space_filling_model_shelling_diagram_surface_encoding_traits_extra_stats<AnnotationsLoader, ParticleTraitsBase, ParticlesBuilder, PartnerLabelsTraits, MediatorLabelsTraits>::
  Is_in_patch_or_not
{
private:
  
  typename PartnerLabelsTraits::Label    m_label;
  
  typename PartnerLabelsTraits::Label    m_label_other;
  
  std::set<typename Molecular_structure_classifier::Particle_handle_with_order> m_interface;

public:

  inline Is_in_patch_or_not(Molecular_structure_classifier* classifier = NULL,
		     typename PartnerLabelsTraits::Label label = typename PartnerLabelsTraits::Label(), 
		     typename PartnerLabelsTraits::Label label_other = typename PartnerLabelsTraits::Label())
    : m_label(label),
      m_label_other(label_other)
  {
    if(classifier != NULL)
      this->build(*classifier, label, label_other);
  }

  inline void build(Molecular_structure_classifier& classifier,
		    typename PartnerLabelsTraits::Label label,
		    typename PartnerLabelsTraits::Label label_other)
  {
    // xsm: for all particles, we may use get_particles(Partner_label partner, OutputIterator out)const
    // instead of get_particles_at_interface(...)
    classifier.get_particles(label, std::inserter(this->m_particles, this->m_particles.begin()));
  }
  
  inline bool operator()(typename Union_of_balls_boundary_3::Face_handle face)const
  {
    return this->m_interface.find(face->get_dual_simplex()) != this->m_interface.end();
  }
  
};//end struct Is_in_patch_or_not

*/
#endif
