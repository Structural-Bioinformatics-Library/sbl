#ifndef _SPACE_FILLING_MODEL_INTERFACE_TRAITS_HPP_
#define _SPACE_FILLING_MODEL_INTERFACE_TRAITS_HPP_


/**
\file Space_filling_model_interface_traits.hpp

   \brief  Traits class for instantiating the workflow T_Space_filling_model_interface_workflow.

   \author Tom Dreyfus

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

#ifndef _SBL_MODELS_PRIMITIVE_LABELS_LOADER_HPP_
#include <SBL/Models/Primitive_labels_loader.hpp>
#endif

//Requirements for modules

#ifndef _SBL_CSB_ALPHA_COMPLEX8OF_MOLECULAR_MODEL_HPP_
#include <SBL/CSB/Alpha_complex_of_molecular_model.hpp>
#endif

#ifndef _SBL_CSB_MOLECULAR_MODEL_CLASSIFIER_FOR_ALPHA_COMPLEX_HPP_
#include <SBL/CSB/Molecular_model_classifier_for_alpha_complex.hpp>
#endif

#ifndef _SBL_CSB_MOLECULAR_STRUCTURE_CLASSIFIER_HPP_
#include <SBL/CSB/Molecular_structure_classifier.hpp>
#endif

//List of classes
template <class ParticleTraitsBase, class ParticlesBuilder, class PartnerLabelsTraits, class MediatorLabelsTraits>
struct T_Space_filling_model_interface_traits;

/**
   \addPackageComponent{Space_filling_model_interface, T_Space_filling_model_interface_traits,

   Traits class for instantiating the workflow T_Space_filling_model_interface_workflow.,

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

   \tparam ParticleTraitsBase Traits class defining the type of particles (atoms or pseudo-atoms) following the concept \refPackage{ParticleTraits}.

   \tparam ParticlesBuilder functor building the particles to be used in the application from the atoms loaded from a PDB file (see \refPackage{ParticleTraits} for more details).

   \tparam PartnerLabelsTraits Traits class defining the type of system's labels for the partners following the concept \refPackage{MolecularSystemLabelsTraits}.

   \tparam MediatorLabelsTraits Traits class defining the type of system's labels for the mediators following the concept \refPackage{MolecularSystemLabelsTraits}.
 }
*/
template <class ParticleTraitsBase, class ParticlesBuilder, class PartnerLabelsTraits, class MediatorLabelsTraits>
struct T_Space_filling_model_interface_traits
{
     
  //! \brief File loader for PDB files used for loading the atoms.
  //! \details Used in :
  //! \li T_Space_filling_model_interface_workflow 
  typedef SBL::Models::T_PDB_file_loader
  <typename ParticleTraitsBase::Molecular_system>                                 File_loader;

  //! \brief Builder for constructing the particles from the loaded atoms.
  //! \details Used in :
  //! \li T_Space_filling_model_interface_workflow 
  typedef ParticlesBuilder                                                        Particles_builder;

  //! \brief Loader for the primitive system's labels associated to the particles.
  //! \details Used in :
  //! \li T_Space_filling_model_interface_workflow
  typedef SBL::Models::T_Primitive_labels_loader
  <PartnerLabelsTraits, MediatorLabelsTraits>                                     Labels_loader;

  //! \brief Traits class defining particles enriched by a primitive system's label.
  //! \details Used in :
  //! \li SBL::Modules::T_Molecular_interface_builder_module
  typedef SBL::Models::T_Particle_with_system_label_traits
  <ParticleTraitsBase, PartnerLabelsTraits, MediatorLabelsTraits>                 Particle_traits;

  //! \brief Container for the input particles.
  //! \details Used in :
  //! \li SBL::Modules::T_Alpha_complex_of_molecular_model_module 
  typedef std::vector<typename Particle_traits::Atom>                             Particles_container;

  //! \brief Output alpha-complex type 
  //! \details Used in :
  //! \li SBL::Modules::T_Alpha_complex_of_molecular_model_module
  //! \li SBL::Modules::T_Buried_surface_area_with_labels_module.
  typedef SBL::CSB::T_Alpha_complex_of_molecular_model<Particle_traits>           Alpha_complex;

  //! \brief Classifier of the input molecular models.
  //! \details Used in : 
  //! \li SBL::Modules::T_Molecular_structure_classifier_module
  //! \li  SBL::Modules::T_Molecular_interface_builder_module
  typedef SBL::CSB::T_Molecular_model_classifier_for_alpha_complex<Alpha_complex> Molecular_model_classifier;

  //! \brief Classifier of the input molecular structures.
  //! \details Used in :
  //! \li SBL::Modules::T_Molecular_structure_classifier_module
  typedef SBL::CSB::T_Molecular_structure_classifier<Particle_traits,
						     Molecular_model_classifier>  Molecular_structure_classifier;

};//end struct T_Space_filling_model_interface_traits

#endif
