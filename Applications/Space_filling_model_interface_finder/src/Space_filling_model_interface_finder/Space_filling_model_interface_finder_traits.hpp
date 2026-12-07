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
#ifndef _SPACE_FILLING_MODEL_INTERFACE_FINDER_TRAITS_HPP_
#define _SPACE_FILLING_MODEL_INTERFACE_FINDER_TRAITS_HPP_

/**
\file Space_filling_model_interface_finder_traits.hpp

   \brief  Traits class for instantiating the workflow T_Space_filling_model_interface_workflow.

   \author Frederic Cazals and Tom Dreyfus

 */


//Biological models

#ifndef _SBL_MODELS_EXTRA_LABEL_TRAITS_HPP_
#include <SBL/Models/Extra_label_traits.hpp>
#endif

#ifndef _SBL_MODELS_ONE_LABEL_TRAITS_HPP_
#include <SBL/Models/One_label_traits.hpp>
#endif

#ifndef _SBL_MODELS_WATER_LABEL_TRAITS_HPP_
#include <SBL/Models/Water_label_traits.hpp>
#endif

#ifndef _SBL_MODELS_PARTICLE_WITH_SYSTEM_LABEL_TRAITS_HPP_
#include <SBL/Models/Particle_with_system_label_traits.hpp>
#endif

#include <SBL/IO/Unified_molecular_system_loader.hpp>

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

//Output

#ifndef _BOOST_ARCHIVE_XML_OARCHIVE_HPP_
#define _BOOST_ARCHIVE_XML_OARCHIVE_HPP_
#include <boost/archive/xml_oarchive.hpp>
#endif

#ifndef _BOOST_GRAPH_ADJ_LIST_SERIALIZE_HPP_
#define _BOOST_GRAPH_ADJ_LIST_SERIALIZE_HPP_
#include <boost/graph/adj_list_serialize.hpp>
#endif

#ifndef _BOOST_SERIALIZATION_MAP_HPP_
#define _BOOST_SERIALIZATION_MAP_HPP_
#include <boost/serialization/map.hpp>
#endif

#ifndef _STL_IOSTREAM_
#define _STL_IOSTREAM_
#include <iostream>
#endif

#ifndef _STL_FSTREAM_
#define _STL_FSTREAM_
#include <fstream>
#endif


//List of classes
template <class ParticleTraitsBase, class PartnerLabelsTraits, class ParticleAnnotator, class ParticlesBuilder>    
struct T_Space_filling_model_interface_finder_traits;


/**
   \sbl_add_package_main_class{Space_filling_model_interface_finder, T_Space_filling_model_interface_finder_traits,
   Traits class for instantiating the workflow T_Space_filling_model_interface_finder_workflow.,

   \details \sbl_applications_traits_doc_header{T_Space_filling_model_interface_finder_workflow}

   \li what is a particle (atoms or pseudo-atoms)\,

   \li what are the partners (e.g a binary complex\, an IG/Ag complex\, etc.)\,

   \li how to annotate the particles\,

   \li how to build a particle if non-trivial steps are required (e.g.\, building pseudo-atoms from residues in a protein).

   \tparam ParticleTraitsBase Traits class defining the type of particles (atoms or pseudo-atoms) following the concept \sbl_ref_package{ParticleTraits}. It is a base for the class SBL::Models::T_Particle_with_system_label_traits that adds a system's label to each particle.

   \tparam PartnerLabelsTraits Traits class defining the type of system's labels for the partners following the concept \sbl_ref_package{MolecularSystemLabelsTraits}.

   \tparam ParticleAnnotator Follow the concept \sbl_ref_package{ParticleAnnotator}.

   \tparam ParticlesBuilder Functor building the input particles\, as defined in the concept \sbl_ref_package{ParticleTraits}.
 }
*/
template <class ParticleTraitsBase, class PartnerLabelsTraits, class ParticleAnnotator, class ParticlesBuilder>
struct T_Space_filling_model_interface_finder_traits
{

public:

  //! Traits class defining system's labels attached to particles.
  typedef PartnerLabelsTraits                                                     Label_traits;

  //! \copydoc SBL::IO::T_Unified_molecular_system_loader
  //! Uses ESBTL for fast PDB parsing, libcifpp for CIF/mmCIF
  typedef SBL::IO::T_Unified_molecular_system_loader
  <typename ParticleTraitsBase::Molecular_system>                                 Molecular_geometry_loader;

  //! Representation of a loaded PDB file with a hierarchical data structure.
  typedef typename ParticleTraitsBase::Molecular_system                           SBL_molecular_system;

  //! Representation of a geometric model of a loaded PDB file with a hierarchical data structure.
  typedef typename SBL_molecular_system::Model                                  Molecular_model;
  
  //! Loader of annotations for the input particles.
  typedef ParticleAnnotator                                                       Particle_annotator;

  //! \brief Functor building the particles to be used in the application from the atoms loaded from a PDB file.
  //! \details See \sbl_ref_package{ParticleTraits} for more details.
  typedef ParticlesBuilder                                                        Particles_builder;

  //! \copydoc SBL::IO::T_Primitive_labels_loader
  typedef SBL::IO::T_Primitive_labels_loader
  <PartnerLabelsTraits, SBL::Models::Water_label_traits, 
   SBL::Models::No_label_traits>                                                  Labels_loader;

  //! \copydoc SBL::Models::T_Particle_with_system_label_traits
  typedef SBL::Models::T_Particle_with_system_label_traits
  <ParticleTraitsBase,
   SBL::Models::One_label_traits, SBL::Models::Water_label_traits, 
   SBL::Models::No_label_traits>                                                  Particle_traits;

  //! \brief Container for the input particles (atoms or pseudo-atoms).
  //! \details See \sbl_ref_package{ParticleTraits} for more details.
  typedef std::vector<typename Particle_traits::Particle_type>                    Particles_container;

  //! \copydoc SBL::CSB::T_Alpha_complex_of_molecular_model
  typedef SBL::CSB::T_Alpha_complex_of_molecular_model<Particle_traits>           Alpha_complex;

  //! \copydoc SBL::CSB::T_Molecular_geometric_model_classifier_for_alpha_complex
  typedef SBL::CSB::T_Molecular_geometric_model_classifier_for_alpha_complex<Alpha_complex> Molecular_geometric_model_classifier;

  //! \brief Traits class defining the type of system's labels for the partners.
  //! \details See \sbl_ref_package{MolecularSystemLabelsTraits} for more details.
  typedef PartnerLabelsTraits                                                      Partner_label_traits;

  //! \copydoc SBL::Models::Water_label_traits 
  typedef SBL::Models::Water_label_traits                                          Mediator_label_traits;

  struct Get_label_identifier;

  struct Is_in_partner;
  
};//end struct T_Space_filling_model_interface_finder_traits

//Implementation


//! \brief Functor returning the identifier of the primitive label of a particle.
//! \details It takes as argument a particle, and return the
//! identifier of its primitive label. The type of the identifier is
//! named result_type and has to be a concatenable type (e.g a
//! string).
template <class ParticleTraitsBase, class PartnerLabelsTraits, class ParticleAnnotator, class ParticlesBuilder>
struct T_Space_filling_model_interface_finder_traits<ParticleTraitsBase, PartnerLabelsTraits, ParticleAnnotator, ParticlesBuilder>::
  Get_label_identifier
{

public:

  typedef Get_label_identifier Self;

  //The result type should have a total ordering and concatenable with the operator +
  typedef std::string         result_type;

private:

  typename Partner_label_traits::Primitive_label_classifier* m_classifier;

  //Requirements: set the classifier

public:

  inline void set_label_classifier(typename Partner_label_traits::Primitive_label_classifier& classifier)
  {
    this->m_classifier = &classifier;
  }
  
public:

  inline result_type operator()(typename Particle_traits::Particle_type& p)const
  {
    std::ostringstream oss;
    std::pair<bool, typename Partner_label_traits::Label> pair = (*this->m_classifier)(p);
    if(!pair.first && p.residue_name().compare("HOH") == 0)
      return "HOH";
    else if(!pair.first && p.is_hetatm())
      return "het";
    else if(!pair.first)
      return "other";
    else
      {
	return Partner_label_traits::to_string(pair.second);
      }
  }  

  template <class ParticleHandle>
  inline result_type operator()(ParticleHandle p)const
  {
    return (*this)(p->get_particle());
  }

public:

  template <class ParticleHandle>
  inline bool is_null_identifier(ParticleHandle p)const
  {
    return (*this)(p).compare("") == 0;
  }  

};//end struct Get_label_identifier

//! \brief Predicate checking that a particle is in a given partner.
template <class ParticleTraitsBase, class PartnerLabelsTraits, class ParticleAnnotator, class ParticlesBuilder>
struct T_Space_filling_model_interface_finder_traits<ParticleTraitsBase, PartnerLabelsTraits, ParticleAnnotator, ParticlesBuilder>::
  Is_in_partner
{

  //Types

public:

  typedef Is_in_partner Self;

  //! \name Attributes
  //! @{

private:

  //! Access to the partner identifier of a particle.
  const Get_label_identifier*                m_get_identifier;

  //! Type for the identifier of the partner.
  typename Get_label_identifier::result_type m_identifier;
    
  //! @}
  //! \name Constructors
  //! @{

public:

  //! Constructor initializing the partner identifier to be compared with the particles.
  inline Is_in_partner(const Get_label_identifier* get_identifier = NULL, const std::string& identifier = "")
    : m_get_identifier(get_identifier),
      m_identifier(identifier)
  {
  }

  inline void set_label_identifier(const Get_label_identifier& get_identifier)
  {
    this->m_get_identifier = &get_identifier;
  }

  inline void set_identifier(const std::string& identifier)
  {
    this->m_identifier = identifier;
  }
    
  //! @}
  //! \name Functors
  //! @{

public:

  //! Simple check that a particle is in the partner with the identifier given at the construction.
  inline bool operator()(typename Particle_traits::Particle_type p)const
  {
    assert(this->m_get_identifier != NULL);
    return this->m_identifier.compare((*this->m_get_identifier)(p)) == 0;
  }
    
  //! @}

};//end struct Is_in_partner

namespace SBL
{
  namespace CSB
  {
    template <class System, class Point>
    inline bool is_fake_particle(const SBL::CSB::Molecular_atom<System, Point>& p)
    {
      return false;
    }
    template <class System, class Point>
    inline bool is_atom_particle(const SBL::CSB::Molecular_atom<System, Point>& p)
    {
      return true;
    }
  }//end namespace CSB

}//end namespace SBL

#endif
