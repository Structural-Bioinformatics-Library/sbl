#ifndef _SPACE_FILLING_MODEL_INTERFACE_FINDER_TRAITS_HPP_
#define _SPACE_FILLING_MODEL_INTERFACE_FINDER_TRAITS_HPP_

/**
\file Space_filling_model_interface_finder_traits.hpp

   \brief Traits class defining the types for computing the Interface Graph of a molecular complex.

   \author Tom Dreyfus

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

#ifndef _SBL_CSB_ALPHA_COMPLEX_OF_MOLECULAR_MODEL_HPP_
#include <SBL/CSB/Alpha_complex_of_molecular_model.hpp>
#endif
 
#ifndef _SBL_CSB_MOLECULAR_MODEL_CLASSIFIER_FOR_ALPHA_COMPLEX_HPP_
#include <SBL/CSB/Molecular_model_classifier_for_alpha_complex.hpp>
#endif

#ifndef _SBL_MODELS_PDB_FILE_LOADER_HPP_
#include <SBL/Models/PDB_file_loader.hpp>
#endif

#ifndef _SBL_MODELS_PRIMITIVE_LABELS_LOADER_HPP_
#include <SBL/Models/Primitive_labels_loader.hpp>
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
template <class ParticleTraitsBase, class ParticlesBuilder, class PartnerLabelTraits>    
struct T_Space_filling_model_interface_finder_traits;


/**
   \addPackageComponent{Space_filling_model_interface_finder, T_Space_filling_model_interface_finder_traits,
   Traits class defining the types for computing the Interface Graph of a molecular complex.,

   \details It is designed such that the input of the application is a
   molecular structure loaded from a PDB file\, represented with
   particles that can be atoms or pseudo-atoms\, as defined in
   \refPackage{ParticleTraits}. The dependency to the input format is
   reduced to the three template parameters.

   \tparam ParticleTraitsBase Traits class defining the types related to a particle (see \refPackage{ParticleTraits}).

   \tparam ParticlesBuilder Build the particles loaded from a file loader (in particular\, allows to construct coarse grain models\, see \refPackage{ParticleTraits}).

   \tparam PartnerLabelTraits ... to do

 }
*/
template <class ParticleTraitsBase, class ParticlesBuilder, class PartnerLabelTraits>
class T_Space_filling_model_interface_finder_traits
{

public:

  //File loader for PDB files.
  typedef SBL::Models::T_PDB_file_loader
  <typename ParticleTraitsBase::Molecular_system>                                 File_loader;

  //Loader for primitive labels.
  typedef SBL::Models::T_Primitive_labels_loader
  <PartnerLabelTraits, SBL::Models::Water_label_traits, 
   SBL::Models::No_label_traits>                                                  Labels_loader;

  typedef PartnerLabelTraits                                                      Partner_label_traits;

  typedef SBL::Models::Water_label_traits                                         Mediator_label_traits;

  typedef ParticlesBuilder                                                        Particles_builder;

  //Output of Partner_label_traits_module
  typedef SBL::Models::T_Particle_with_system_label_traits
  <ParticleTraitsBase,
   SBL::Models::One_label_traits, SBL::Models::Water_label_traits, 
   SBL::Models::No_label_traits>                                                  Particle_traits;

  //Requirements of Alpha_complex_of_molecular_model module
  typedef typename Particle_traits::Atom                                          Atom;

  typedef typename std::vector<Atom>                                              Particles_container;

  //Requirements of Alpha_complex_of_molecular_model module
  typedef SBL::CSB::T_Alpha_complex_of_molecular_model<Particle_traits>           Alpha_complex;

  typedef SBL::CSB::T_Molecular_model_classifier_for_alpha_complex<Alpha_complex> Molecular_model_classifier;

  struct Get_label_identifier;

  struct Is_in_partner;
  
};//end class T_Space_filling_model_interface_finder_traits

//Implementation


//! Functor returning the identifier of the primitive label of a
//! particle. It takes as argument a particle\, and return the
//! identifier of its primitive label. The type of the identifier is
//! named result_type and has to be a concatenable type (e.g a
//! string).
template <class ParticleTraitsBase, class ParticlesBuilder, class PartnerLabelTraits>
struct T_Space_filling_model_interface_finder_traits<ParticleTraitsBase, ParticlesBuilder, PartnerLabelTraits>::Get_label_identifier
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

  template <class ParticleHandle>
  inline result_type operator()(ParticleHandle p)const
  {
    std::ostringstream oss;
    std::pair<bool, typename Partner_label_traits::Label> pair = (*this->m_classifier)(*p);
    if(!pair.first)
      return "";
    else
      {
	return Partner_label_traits::to_string(pair.second);
      }
  }

public:

  template <class ParticleHandle>
  inline bool is_null_identifier(ParticleHandle p)const
  {
    return (*this)(p).compare("") == 0;
  }  

};//end struct Get_label_identifier

//! Predicate checking that a particle is in a given partner.
template <class ParticleTraitsBase, class ParticlesBuilder, class PartnerLabelTraits>
struct T_Space_filling_model_interface_finder_traits<ParticleTraitsBase, ParticlesBuilder, PartnerLabelTraits>::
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
  template <class ParticleHandle>
  inline bool operator()(ParticleHandle p)const
  {
    assert(this->m_get_identifier != NULL);
    return this->m_identifier.compare((*this->m_get_identifier)(p)) == 0;
  }
    
  //! @}

};//end struct Is_in_partner

#endif
