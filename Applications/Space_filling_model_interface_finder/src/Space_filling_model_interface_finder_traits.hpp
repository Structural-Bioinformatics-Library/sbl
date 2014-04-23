#ifndef _SPACE_FILLING_MODEL_INTERFACE_FINDER_TRAITS_HPP_
#define _SPACE_FILLING_MODEL_INTERFACE_FINDER_TRAITS_HPP_

/**
\file Space_filling_model_interface_finder_traits.hpp

   \brief Instantiations of the types in Core with types in Models for using Space_filling_model_interface_finder.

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
template <class ParticleTraits, class ESBTLParticlesBuilder, class GetIdentifier>    
struct T_Space_filling_model_interface_finder_traits;


/**
   \addPackageComponent{Space_filling_model_interface_finder, T_Space_filling_model_interface_finder_traits,

   Space_filling_model_interface_finder_traits.hpp,

   Traits class defining the types used in the package,

   \tparam ParticleTraits Traits class defining the types related to a particle (see \refPackage{ParticleTraits}).

   \tparam ESBTLParticlesBuilder Build the particles loaded from a file loader (in particular\, allows to construct coarse grain models\, see \refPackage{ParticleTraits}).

   \tparam GetIdentifier Get the primitive label identifier associated to a particle.
 }
*/
template <class ParticleTraits, class ESBTLParticlesBuilder, class GetIdentifier>
class T_Space_filling_model_interface_finder_traits
{

  //Types

public:

  typedef T_Space_filling_model_interface_finder_traits<ParticleTraits,
				ESBTLParticlesBuilder,
				GetIdentifier>                       Self;

  typedef ParticleTraits                                             Particle_traits;

  typedef ESBTLParticlesBuilder                                      ESBTL_particles_builder;

  typedef GetIdentifier                                              Get_identifier;
    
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
  <ParticleTraits, SBL::Models::Water_label_traits, GetIdentifier>  BIF; 

  //! Graph representation of the binary interfaces found with the BIF engine.
  typedef typename BIF::Interfaces_graph                            Interfaces_graph;

  struct Is_lower_edge;

  //! Set of edges of the Interfaces_graph sorted by increasing number of contacts.
  typedef std::multiset<typename boost::graph_traits<Interfaces_graph>::edge_descriptor,
			Is_lower_edge>                                                   Interfaces_graph_edge_set;
    
  //! @}
  //! \name Statistics
  //! @{

public:

  struct Is_in_partner;

  //! Compute the Buried Surface Area of a set of undefined partners (see \refPackage{Buried_surface_area}).
  typedef SBL::CSB::T_Buried_surface_area_without_label<ParticleTraits> Buried_surface_area;
    
  //! @}
  
};//end class T_Space_filling_model_interface_finder_traits

//Implementation

//! Less comparator for Interfaces_graph edges comparing the number of contacts in the corresponding interface.
template <class ParticleTraits, class ESBTLParticlesBuilder, class GetIdentifier>
struct T_Space_filling_model_interface_finder_traits<ParticleTraits, ESBTLParticlesBuilder, GetIdentifier>::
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
template <class ParticleTraits, class ESBTLParticlesBuilder, class GetIdentifier>
struct T_Space_filling_model_interface_finder_traits<ParticleTraits, ESBTLParticlesBuilder, GetIdentifier>::
  Is_in_partner
{

  //Types

public:

  typedef Is_in_partner Self;

  //! \name Attributes
  //! @{

private:

  //! Access to the partner identifier of a particle.
  Get_identifier                       m_get_identifier;

  //! Type for the identifier of the partner.
  typename Get_identifier::result_type m_identifier;
    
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

#endif
