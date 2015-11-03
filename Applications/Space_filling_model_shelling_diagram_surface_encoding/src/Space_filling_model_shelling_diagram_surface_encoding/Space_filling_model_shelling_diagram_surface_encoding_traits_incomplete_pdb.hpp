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
#ifndef _SPACE_FILLING_MODEL_SHELLING_DIAGRAM_SURFACE_ENCODING_TRAITS_HPP_
#define _SPACE_FILLING_MODEL_SHELLING_DIAGRAM_SURFACE_ENCODING_TRAITS_HPP_

/**
   \file Space_filling_model_shelling_diagram_surface_encoding_traits.hpp

   \brief  Traits class for instantiating the workflow T_Space_filling_model_shelling_diagram_surface_encoding_workflow.

   \author  Frederic Cazals and Tom Dreyfus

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

#ifndef _SBL_IO_ALPHA_COMPLEX_3_SERIALIZE_HPP_
#include <SBL/IO/Alpha_complex_3_serialize.hpp>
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

#ifndef _SBL_IO_ALPHA_COMPLEX_OF_MOLECULAR_MODEL_MOLECULAR_VIEW_HPP_
#include <SBL/IO/Alpha_complex_of_molecular_model_molecular_view.hpp>
#endif


//List of classes

struct Mandatory_fields_incomplete_pdb;

template <class ParticleTraitsBase, class PartnerLabelsTraits, class MediatorLabelsTraits, class ParticleAnnotator, class ParticlesBuilder>
struct T_Space_filling_model_shelling_diagram_surface_encoding_traits;


/** Modified class to specify to ESBTL::PDB::Line_format which PDB fields of a coordinate line are mandatory.*/
struct Mandatory_fields_incomplete_pdb : public ESBTL::PDB::Mandatory_fields_default
{
  static const bool record_name=true;
  static const bool atom_serial_number=true;
  static const bool atom_name=true;
  static const bool alternate_location=false;
  static const bool residue_name=true;
  static const bool chain_identifier=false;
  static const bool residue_sequence_number=true;
  static const bool insertion_code=false;
  static const bool x=true;
  static const bool y=true;
  static const bool z=true;
  static const bool occupancy=false;
  static const bool temperature_factor=false;
  static const bool element=false;
  static const bool charge_str=false;
  static const bool model_number=false;

  static const bool sse_identifier = false;

  static const bool helix_serial_number = false;
  static const bool helix_class = false;
  static const bool helix_comment = false;
  static const bool helix_length = false;
  static const bool helix_initial_residue_name = false;
  static const bool helix_initial_chain_identifier = false;
  static const bool helix_initial_residue_sequence_number = false;
  static const bool helix_initial_residue_insertion_code = false;
  static const bool helix_terminal_residue_name = false;
  static const bool helix_terminal_chain_identifier = false;
  static const bool helix_terminal_residue_sequence_number = false;
  static const bool helix_terminal_residue_insertion_code = false;

  static const bool sheet_strand = false;
  static const bool sheet_num_strands = false;
  static const bool sheet_sense = false;
  static const bool sheet_current_strand_atom_name = false;
  static const bool sheet_current_strand_residue_name = false;
  static const bool sheet_current_strand_chain_identifier = false;
  static const bool sheet_current_strand_residue_sequence_number = false;
  static const bool sheet_current_strand_residue_insertion_code = false;
  static const bool sheet_previous_strand_atom_name = false;
  static const bool sheet_previous_strand_residue_name = false;
  static const bool sheet_previous_strand_chain_identifier = false;
  static const bool sheet_previous_strand_residue_sequence_number = false;
  static const bool sheet_previous_strand_residue_insertion_code = false;
  static const bool sheet_length = false;
  static const bool sheet_initial_residue_name = false;
  static const bool sheet_initial_chain_identifier = false;
  static const bool sheet_initial_residue_sequence_number = false;
  static const bool sheet_initial_residue_insertion_code = false;
  static const bool sheet_terminal_residue_name = false;
  static const bool sheet_terminal_chain_identifier = false;
  static const bool sheet_terminal_residue_sequence_number = false;
  static const bool sheet_terminal_residue_insertion_code = false;
};


/**
   \sbl_add_package_main_class{Space_filling_model_shelling_diagram_surface_encoding, T_Space_filling_model_shelling_diagram_surface_encoding_traits,
   Traits class for instantiating the workflow T_Space_filling_model_shelling_diagram_surface_encoding_workflow.,

   \details \sbl_applications_traits_doc_header{T_Space_filling_model_shelling_diagram_surface_encoding_workflow}

   \li what is a particle (atoms or pseudo-atoms)\,

   \li what are the partners (e.g. a binary complex\, an IG/Ag complex\, etc.)\,

   \li what are the mediators (e.g. water molecules)\,

   \li how to annotate the particles\,

   \li how to build a particle if non-trivial steps are required (e.g.\, building pseudo-atoms from residues in a protein).

   \tparam ParticleTraitsBase Traits class defining the type of particles (atoms or pseudo-atoms) following the concept \sbl_ref_package{ParticleTraits}. It is a base for the class SBL::Models::T_Particle_with_system_label_traits that adds a system's label to each particle.

   \tparam PartnerLabelsTraits Traits class defining the type of system's labels for the partners following the concept \sbl_ref_package{MolecularSystemLabelsTraits}.

   \tparam MediatorLabelsTraits Traits class defining the type of system's labels for the mediators following the concept \sbl_ref_package{MolecularSystemLabelsTraits}.

   \tparam ParticleAnnotator Follow the concept \sbl_ref_package{ParticleAnnotator}.

   \tparam ParticlesBuilder Functor building the input particles\, as defined in the concept \sbl_ref_package{ParticleTraits}.
   }
*/
template <class ParticleTraitsBase, class PartnerLabelsTraits, class MediatorLabelsTraits, class ParticleAnnotator, class ParticlesBuilder>
struct T_Space_filling_model_shelling_diagram_surface_encoding_traits
{
     
  //! \copydoc SBL::Models::T_PDB_file_loader
  typedef SBL::Models::T_PDB_file_loader
  <typename ParticleTraitsBase::Molecular_system,
   ESBTL::PDB::Line_format<Mandatory_fields_incomplete_pdb> >                     Molecular_geometry_loader;
     
  //! Loader of annotations for the input particles.
  typedef ParticleAnnotator                                                       Particle_annotator;

  //! \brief Functor building the particles to be used in the application from the atoms loaded from a PDB file.
  //! \details See \sbl_ref_package{ParticleTraits} for more details.
  typedef ParticlesBuilder                                                        Particles_builder;

  //! \copydoc SBL::IO::T_Primitive_labels_loader
  typedef SBL::IO::T_Primitive_labels_loader
  <PartnerLabelsTraits, MediatorLabelsTraits>                                     Labels_loader;

  //! Traits class defining the type of system's labels for the partners following the concept \sbl_ref_package{MolecularSystemLabelsTraits}.
  typedef PartnerLabelsTraits                                                     Partner_labels_traits;

  //! \copydoc SBL::Models::T_Particle_with_system_label_traits
  typedef SBL::Models::T_Particle_with_system_label_traits
  <ParticleTraitsBase, PartnerLabelsTraits, MediatorLabelsTraits>                 Particle_traits;

  //! \brief Container for the input particles (atoms or pseudo-atoms).
  //! \details See \sbl_ref_package{ParticleTraits} for more details.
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

  struct Is_in_patch;

  //! @}
  
};//end struct T_Space_filling_model_shelling_diagram_surface_encoding_traits

//Implementation

//! \brief Predicate checking that an input particle is in a given patch.
//! \details It is used for defining binding patches for the module
//! SBL::Modules::T_Union_of_balls_boundary_patch_shelling_3 : a
//! binding patch is defined as the particles in a partner that are at
//! the interface with another partner.
template <class ParticleTraitsBase, class PartnerLabelsTraits, class MediatorLabelsTraits, class ParticleAnnotator, class ParticlesBuilder>
struct T_Space_filling_model_shelling_diagram_surface_encoding_traits<ParticleTraitsBase, PartnerLabelsTraits, MediatorLabelsTraits, ParticleAnnotator, ParticlesBuilder>::
  Is_in_patch
{
private:
  
  typename PartnerLabelsTraits::Label    m_label;
  
  typename PartnerLabelsTraits::Label    m_label_other;
  
  std::set<typename Molecular_structure_classifier::Particle_vertex_handle_with_order> m_interface;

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

#endif
