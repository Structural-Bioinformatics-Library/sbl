#ifndef _SPACE_FILLING_MODEL_INTERFACE_FINDER_TRAITS_HPP_
#define _SPACE_FILLING_MODEL_INTERFACE_FINDER_TRAITS_HPP_

/**
\file Space_filling_model_interface_finder_traits.hpp

\brief Instantiations of the types in Core with types in Models for Intervor.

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
template <class ParticleTraitsBase, class ESBTLParticlesBuilder, class GetIdentifier>      struct T_Space_filling_model_interface_finder_traits;

/**
\struct T_Space_filling_model_interface_finder_traits

\brief Instantiations of the types in Core with types in Models for Intervor-bif.

*/
template <class ParticleTraitsBase, class ESBTLParticlesBuilder, class GetIdentifier>
struct T_Space_filling_model_interface_finder_traits
{

public:

  typedef T_Space_filling_model_interface_finder_traits<ParticleTraitsBase,
				ESBTLParticlesBuilder,
				GetIdentifier>                       Self;

  //Load

public:

  typedef ParticleTraitsBase                                         Particle_traits;

  typedef ESBTLParticlesBuilder                                      ESBTL_particles_builder;

  typedef typename ParticleTraitsBase::Molecular_system              Molecular_system;

  typedef SBL::Models::T_PDB_file_loader
  <typename ParticleTraitsBase::Molecular_system>                    PDB_file_loader;

  //Finder

public:

  typedef GetIdentifier                                              Get_identifier;

  typedef T_Space_filling_model_interface_finder
  <ParticleTraitsBase, SBL::Models::Water_label_traits, GetIdentifier>            BIF; 

  typedef typename BIF::Interfaces_graph        Interfaces_graph;

  struct Is_lower_edge
  {
  public:
    const Interfaces_graph* m_graph;
    inline Is_lower_edge(const Interfaces_graph* graph = NULL)
      : m_graph(graph)
    {
    }
    
    bool operator()(typename boost::graph_traits<Interfaces_graph>::edge_descriptor e,
		    typename boost::graph_traits<Interfaces_graph>::edge_descriptor f)const
    {
      return boost::get(boost::edge_weight, *this->m_graph, e) < boost::get(boost::edge_weight, *this->m_graph, f);
    }
 
  };//end struct Is_lower_edge

  typedef std::multiset<typename boost::graph_traits<Interfaces_graph>::edge_descriptor,
			Is_lower_edge>                                                   Interfaces_graph_edge_set;

  //Statistics

public:

  typedef SBL::CSB::T_Buried_surface_area_without_label<ParticleTraitsBase> Buried_surface_area;

  struct Is_in_partner
  {
    Get_identifier                       m_get_identifier;
    typename Get_identifier::result_type m_identifier;
    inline Is_in_partner(const std::string& identifier = "")
      : m_get_identifier(),
	m_identifier(identifier)
    {
    }
    
    template <class ParticleHandle>
    inline bool operator()(ParticleHandle p)const
    {
      return this->m_identifier == this->m_get_identifier(p);
    }

  };//end struct Is_in_partner
  
};//end struct T_Space_filling_model_interface_finder_traits

#endif
