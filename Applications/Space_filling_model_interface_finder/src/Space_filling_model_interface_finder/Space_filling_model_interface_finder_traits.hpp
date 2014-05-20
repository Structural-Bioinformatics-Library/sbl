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

#ifndef _SBL_MODELS_AB_LABEL_TRAITS_HPP_
#include <SBL/Models/AB_label_traits.hpp>
#endif

#ifndef _SBL_MODELS_WATER_LABEL_TRAITS_HPP_
#include <SBL/Models/Water_label_traits.hpp>
#endif

#ifndef _SBL_MODELS_PARTICLE_WITH_SYSTEM_LABEL_TRAITS_HPP_
#include <SBL/Models/Particle_with_system_label_traits.hpp>
#endif

#ifndef _SBL_MODELS_PDB_FILE_LOADER_HPP_
#include <SBL/Models/PDB_file_loader.hpp>
#endif

//Finder
 
#ifndef _SPACE_FILLING_MODEL_INTERFACE_FINDER_HPP_
#include "Space_filling_model_interface_finder.hpp"
#endif

//Statistics

#ifndef _SBL_CSB_BURIED_SURFACE_AREA_HPP_
#include <SBL/CSB/Buried_surface_area.hpp>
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
template <class ParticleTraits, class ESBTLParticlesBuilder, class GetLabelIdentifier>    
struct T_Space_filling_model_interface_finder_traits;


/**
   \addPackageComponent{Space_filling_model_interface_finder, T_Space_filling_model_interface_finder_traits,
   Traits class defining the types for computing the Interface Graph of a molecular complex.,

   \details It is designed such that the input of the application is a
   molecular structure loaded from a PDB file\, represented with
   particles that can be atoms or pseudo-atoms\, as defined in
   \refPackage{ParticleTraits}. The dependency to the input format is
   reduced to the three template parameters.

   \tparam ParticleTraits Traits class defining the types related to a particle (see \refPackage{ParticleTraits}).

   \tparam ESBTLParticlesBuilder Build the particles loaded from a file loader (in particular\, allows to construct coarse grain models\, see \refPackage{ParticleTraits}).

   \tparam GetLabelIdentifier Functor returning the identifier of the
   primitive label of a particle. It takes as argument a particle\, and
   return the identifier of its primitive label. The type of the
   identifier is named result_type and has to be a concatenable type
   (e.g a string).

 }
*/
template <class ParticleTraits, class ESBTLParticlesBuilder, class GetLabelIdentifier>
class T_Space_filling_model_interface_finder_traits
{

  //Types

public:

  typedef T_Space_filling_model_interface_finder_traits<ParticleTraits,
				ESBTLParticlesBuilder,
				GetLabelIdentifier>                       Self;

  typedef ParticleTraits                                                  Particle_traits;

  typedef ESBTLParticlesBuilder                                           ESBTL_particles_builder;

  typedef GetLabelIdentifier                                              Get_label_identifier;
    
  //! \name Load a PDB file
  //! @{

public:

  //! Representation of a molecular system in ESBTL.
  typedef typename ParticleTraits::Molecular_system                  Molecular_system;

  //! File loader for PDB files (see \refPackage{FileLoader}).
  typedef SBL::Models::T_PDB_file_loader
  <typename ParticleTraits::Molecular_system>                       PDB_file_loader;
    
  //! @}
  //! \name Interface Finder
  //! @{

public:

  //! Engine finding all water-mediated binary interfaces of an input molecular complex.
  typedef T_Space_filling_model_interface_finder
  <ParticleTraits, SBL::Models::Water_label_traits, GetLabelIdentifier>  BIF; 

  //! Graph representation of the binary interfaces found with the BIF engine.
  typedef typename BIF::Interfaces_graph                                Interfaces_graph;

  //! \cond INTERNAL_PUBLIC_METHODS
  struct Is_lower_edge;

  //! Set of edges of the Interfaces_graph sorted by increasing number of contacts.
  typedef std::multiset<typename boost::graph_traits<Interfaces_graph>::edge_descriptor,
			Is_lower_edge>                                                   Interfaces_graph_edge_set;
  //! \endcond
    
  //! @}
  //! \name Statistics
  //! @{

public:

  //! \cond INTERNAL_PUBLIC_METHODS
  struct Is_in_partner;
  //! \endcond

  //! Compute the Buried Surface Area of a set of undefined partners (see \refPackage{Buried_surface_area}).
  typedef SBL::CSB::T_Buried_surface_area_without_label<ParticleTraits> Buried_surface_area;
    
  //! @}
  
};//end class T_Space_filling_model_interface_finder_traits

//Implementation

//! \cond INTERNAL_PUBLIC_METHODS
//! Less comparator for Interfaces_graph edges comparing the number of contacts in the corresponding interface.
template <class ParticleTraits, class ESBTLParticlesBuilder, class GetLabelIdentifier>
struct T_Space_filling_model_interface_finder_traits<ParticleTraits, ESBTLParticlesBuilder, GetLabelIdentifier>::
  Is_lower_edge
{

  //Types

public:

  typedef Is_lower_edge Self;

  //! \name Attributes
  //! @{

private:
  
  //! Graph from which we compare the edges.
  const Interfaces_graph* m_graph;
    
  //! @}
  //! \name Constructors
  //! @{

public:

  //! Constructor initializing the graph containing the edges to be compared (graph should not be NULL).
  inline Is_lower_edge(const Interfaces_graph* graph = NULL)
    : m_graph(graph)
  {
    assert(graph != NULL);
  }
    
  //! @}
  //! \name Functors
  //! @{

public:
    
  //! Operator comparing two edges e and f of the same graph, and returning true iff e corresponds to an itnerface with less contacts than f.
  inline bool operator()(typename boost::graph_traits<Interfaces_graph>::edge_descriptor e,
			 typename boost::graph_traits<Interfaces_graph>::edge_descriptor f)const
  {
    return boost::get(boost::edge_weight, *this->m_graph, e) < boost::get(boost::edge_weight, *this->m_graph, f);
  }
    
  //! @}
 
};//end struct Is_lower_edge

//! Predicate checking that a particle is in a given partner.
template <class ParticleTraits, class ESBTLParticlesBuilder, class GetLabelIdentifier>
struct T_Space_filling_model_interface_finder_traits<ParticleTraits, ESBTLParticlesBuilder, GetLabelIdentifier>::
  Is_in_partner
{

  //Types

public:

  typedef Is_in_partner Self;

  //! \name Attributes
  //! @{

private:

  //! Access to the partner identifier of a particle.
  Get_label_identifier                       m_get_identifier;

  //! Type for the identifier of the partner.
  typename Get_label_identifier::result_type m_identifier;
    
  //! @}
  //! \name Constructors
  //! @{

public:

  //! Constructor initializing the partner identifier to be compared with the particles.
  inline Is_in_partner(const std::string& identifier = "")
    : m_get_identifier(),
      m_identifier(identifier)
  {
  }
    
  //! @}
  //! \name Functors
  //! @{

public:

  //! Simple check that a particle is in the partner with the identifier given at the construction.
  template <class ParticleHandle>
  inline bool operator()(ParticleHandle p)const
  {
    return this->m_identifier == this->m_get_identifier(p);
  }
    
  //! @}

};//end struct Is_in_partner
  //! \endcond

#endif
