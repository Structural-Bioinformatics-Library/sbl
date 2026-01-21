// Copyright (c) 2008-2014 Inria Sophia Antipolis - Méditerranée (France).
// All rights reserved.
//
// This file is part of the STRUCTURAL BIOINFORMATICS LIBRARY (SBL, see http://sbl.inria.fr).
// Inria freely grants, for the duration of the copyright, the worldwide non-exclusive right
// to use this file for non-commercial research purposes only.
// This file remains at your institution and is not published, distributed, 
// or otherwise transferred or made available to other than institution employees
// and students involved in research under your supervision.
//
// NO COMMERCIAL USE, EXPLOITATION NOR DISTRIBUTION IS AUTHORIZED BY THIS LICENSE. 
// PLEASE CONTACT Inria IF SUCH USE IS DESIRED (sbl-contact@inria.fr).
//
// This file is provided "as is" and user undertakes to use the file on its own and entire liability. 
// Any express or implied warranties, including, but not limited to, the implied warranties of merchantability 
// and fitness for a particular purpose are disclaimed.
//
// You should have received a copy of the license along with SBL (see LICENSE.txt). 
// If not, see <http://sbl.inria.fr/license>
//
// Author(s)     : Frédéric Cazals <frederic.cazals@inria.fr>
//                 Tom Dreyfus <tom.dreyfus@inria.fr>
//                
//                
#ifndef _SPACE_FILLING_MODEL_INTERFACE_TRAITS_HPP_
#define _SPACE_FILLING_MODEL_INTERFACE_TRAITS_HPP_


/**
\file Space_filling_model_interface_traits.hpp

   \brief  Traits class for instantiating the workflow T_Space_filling_model_interface_workflow.

   \author Frederic Cazals and Tom Dreyfus

 */

//Biological models

#ifndef _SBL_MODELS_EXTRA_LABEL_TRAITS_HPP_
#include <SBL/Models/Extra_label_traits.hpp>
#endif

#ifndef _SBL_MODELS_PARTICLE_WITH_SYSTEM_LABEL_TRAITS_HPP_
#include <SBL/Models/Particle_with_system_label_traits.hpp>
#endif

#include <SBL/IO/Unified_molecular_system_loader.hpp>

#ifndef _SBL_IO_PRIMITIVE_LABELS_LOADER_HPP_
#include <SBL/IO/Primitive_labels_loader.hpp>
#endif

//Requirements for modules

#ifndef _SBL_CSB_ALPHA_COMPLEX8OF_MOLECULAR_MODEL_HPP_
#include <SBL/CSB/Alpha_complex_of_molecular_model.hpp>
#endif

#ifndef _SBL_CSB_MOLECULAR_GEOMETRIC_MODEL_CLASSIFIER_FOR_ALPHA_COMPLEX_HPP_
#include <SBL/CSB/Molecular_geometric_model_classifier_for_alpha_complex.hpp>
#endif

#ifndef _SBL_CSB_MOLECULAR_STRUCTURE_CLASSIFIER_HPP_
#include <SBL/CSB/Molecular_structure_classifier.hpp>
#endif

#ifndef _SBL_CSB_MOLECULAR_INTERFACES_BUILDER_HPP_
#include <SBL/CSB/Molecular_interfaces_builder.hpp>
#endif

//VMD Output for molecular alpha-complex

#ifndef _SBL_IO_ALPHA_COMPLEX_OF_MOLECULAR_MODEL_MOLECULAR_VIEW_HPP_
#include <SBL/IO/Alpha_complex_of_molecular_model_molecular_view.hpp>
#endif

//List of classes
template <class ParticleTraitsBase, class PartnerLabelsTraits, class MediatorLabelsTraits, class ParticleAnnotator, class ParticlesBuilder, class ParticleBSARecord, bool IsSerializedLabel>
struct T_Space_filling_model_interface_traits;

/**
   \sbl_add_package_main_class{Space_filling_model_interface, T_Space_filling_model_interface_traits,
   Traits class for instantiating the workflow T_Space_filling_model_interface_workflow.,

   \details \sbl_applications_traits_doc_header{T_Space_filling_model_interface_workflow}

   \li what is a particle (atoms or pseudo-atoms)\,

   \li what are the partners (e.g a binary complex\, an IG/Ag complex\, etc.)\,

   \li what are the mediators (e.g water molecules)\,

   \li how to annotate the particles\,

   \li how to build a particle if non-trivial steps are required (e.g.\, building pseudo-atoms from residues in a protein).

   \tparam ParticleTraitsBase Traits class defining the type of particles (atoms or pseudo-atoms) following the concept \sbl_ref_package{ParticleTraits}. It is a base for the class SBL::Models::T_Particle_with_system_label_traits that adds a system's label to each particle.

   \tparam PartnerLabelsTraits Traits class defining the type of system's labels for the partners following the concept \sbl_ref_package{MolecularSystemLabelsTraits}.

   \tparam MediatorLabelsTraits Traits class defining the type of system's labels for the mediators following the concept \sbl_ref_package{MolecularSystemLabelsTraits}.

   \tparam ParticleAnnotator Follow the concept \sbl_ref_package{ParticleAnnotator}.

   \tparam ParticlesBuilder Functor building the input particles\, as defined in the concept \sbl_ref_package{ParticleTraits}.

   \tparam IsSerializedLabel Tag for serializing the system labels with the particles.
 }
*/
template <class ParticleTraitsBase, class PartnerLabelsTraits, class MediatorLabelsTraits, class ParticleAnnotator, class ParticlesBuilder, class ParticleBSARecord, bool IsSerializedLabel = false>
struct T_Space_filling_model_interface_traits
{
     
  //! \copydoc SBL::IO::T_Unified_molecular_system_loader
  //! Uses ESBTL for fast PDB parsing, libcifpp for CIF/mmCIF
  typedef SBL::IO::T_Unified_molecular_system_loader
  <typename ParticleTraitsBase::Molecular_system>                                 Molecular_geometry_loader;
     
  //! Loader of annotations for the input particles.
  typedef ParticleAnnotator                                                       Particle_annotator;

  //! \brief Functor building the particles to be used in the application from the atoms loaded from a PDB file.
  //! \details See \sbl_ref_package{ParticleTraits} for more details.
  typedef ParticlesBuilder                                                        Particles_builder;

  //! \copydoc SBL::IO::T_Primitive_labels_loader
  typedef SBL::IO::T_Primitive_labels_loader
  <PartnerLabelsTraits, MediatorLabelsTraits>                                     Labels_loader;

  //! \copydoc SBL::Models::T_Particle_with_system_label_traits
  typedef SBL::Models::T_Particle_with_system_label_traits
  <ParticleTraitsBase, PartnerLabelsTraits, MediatorLabelsTraits,
   SBL::Models::Extra_label_traits, IsSerializedLabel>                            Particle_traits;

  //! \brief Container for the input particles (atoms or pseudo-atoms).
  //! \details See \sbl_ref_package{ParticleTraits} for more details.
  typedef std::vector<typename Particle_traits::Particle_type>                    Particles_container;

  //! \copydoc SBL::CSB::T_Alpha_complex_of_molecular_model
  typedef SBL::CSB::T_Alpha_complex_of_molecular_model<Particle_traits>           Alpha_complex;

  //! \copydoc SBL::CSB::T_Molecular_geometric_model_classifier_for_alpha_complex
  typedef SBL::CSB::T_Molecular_geometric_model_classifier_for_alpha_complex<Alpha_complex> Molecular_geometric_model_classifier;

  //! \copydoc SBL::CSB::T_Molecular_structure_classifier
  typedef SBL::CSB::T_Molecular_structure_classifier<Particle_traits,
						     Molecular_geometric_model_classifier>  Molecular_structure_classifier;

  //! \copydoc SBL::CSB::T_Molecular_interfaces_builder
  typedef SBL::CSB::T_Molecular_interfaces_builder<Particle_traits, 
						   Molecular_geometric_model_classifier>     Molecular_interfaces_builder;

  //! \copydoc SBL::CSB::Particle_BSA_record
  typedef ParticleBSARecord Particle_BSA_record;

};//end struct T_Space_filling_model_interface_traits

#endif
