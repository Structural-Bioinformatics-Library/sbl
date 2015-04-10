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
#ifndef _SPACE_FILLING_MODEL_INTERFACE_FINDER_HPP_
#define _SPACE_FILLING_MODEL_INTERFACE_FINDER_HPP_

/**
\file Space_filling_model_interface_finder.hpp

   \brief Computation of the interfaces graph of an input molecular complex.

   \author Tom Dreyfus

 */

#ifndef _SBL_MODELS_ONE_LABEL_TRAITS_HPP_
#include <SBL/Models/One_label_traits.hpp>
#endif

#ifndef _SBL_MODELS_NO_LABEL_TRAITS_HPP_
#include <SBL/Models/No_label_traits.hpp>
#endif

#ifndef _SBL_MODELS_PARTICLE_WITH_SYSTEM_LABEL_TRAITS_HPP_
#include <SBL/Models/Particle_with_system_label_traits.hpp>
#endif
 
#ifndef _SBL_CSB_ALPHA_COMPLEX_OF_MOLECULAR_MODEL_HPP_
#include <SBL/CSB/Alpha_complex_of_molecular_model.hpp>
#endif
 
#ifndef _SBL_CSB_MOLECULAR_GEOMETRIC_MODEL_CLASSIFIER_FOR_ALPHA_COMPLEX_HPP_
#include <SBL/CSB/Molecular_geometric_model_classifier_for_alpha_complex.hpp>
#endif

#ifndef BOOST_NO_HASH
#define BOOST_NO_HASH
#endif

#ifndef _BOOST_GRAPH_ADJACENCY_LIST_HPP_
#define _BOOST_GRAPH_ADJACENCY_LIST_HPP_
#include <boost/graph/adjacency_list.hpp>
#endif

//note: to be included after dijkstra includes, if any
#ifndef _BOOST_GRAPH_GRAPHVIZ_HPP_
#define _BOOST_GRAPH_GRAPHVIZ_HPP_
#include <boost/graph/graphviz.hpp>
#endif
 
//List of classes
template <class ParticleTraitsBase, class MediatorLabelTraits, class GetIdentifier> 
class T_Space_filling_model_interface_finder; 

/**
   \sbl_add_package_internal_class{Space_filling_model_interface_finder, 

   \class T_Space_filling_model_interface_finder

   \brief  Compute the interfaces graph of an input molecular complex.

   \tparam ParticleTraitsBase Base traits class defining the types related to a particle (see \sbl_ref_package{ParticleTraits}).

   \tparam MediatorLabelTraits Traits class defining the mediator labels (see \sbl_ref_package{ParticleTraits}).

   \tparam GetIdentifier Get the primitive label identifier associated to a particle.
   } 
  */
template <class ParticleTraitsBase, class MediatorLabelTraits, class GetIdentifier>
class T_Space_filling_model_interface_finder
{

  //Types

public:

  typedef T_Space_filling_model_interface_finder<ParticleTraitsBase,
				     MediatorLabelTraits,
				     GetIdentifier>                   Self;

private:

  //! Traits class for particles enriched with partners, mediators and extras labels.
  typedef SBL::Models::T_Particle_with_system_label_traits<ParticleTraitsBase,
							   SBL::Models::One_label_traits,
							   MediatorLabelTraits,
							   SBL::Models::No_label_traits>      Particle_traits;

  //! Type of the partner's identifier.
  typedef typename GetIdentifier::result_type                       Identifier_type;

  //! Classifier for primitive mediators' labels.
  typedef typename Particle_traits::Primitive_mediator_classifier   Mediator_classifier;

  //! 3D weighted alpha-complex where each vertex is a particle.
  typedef SBL::CSB::T_Alpha_complex_of_molecular_model<Particle_traits>  Alpha_complex;

  //! Underlaying 3D triangulation of the alpha-complex.
  typedef typename Alpha_complex::Triangulation_of_molecular_model  Triangulation;

  //! Number type used for representign geometric objects in the alpha-complex.
  typedef typename Alpha_complex::FT                                FT;

  //! Pointer over a particle in the alpha-complex.
  typedef typename Alpha_complex::Particle_vertex_handle                   Particle_vertex_handle;

  //! Geometric classifier of a molecular model based on its alpha-complex.
  typedef SBL::CSB::T_Molecular_geometric_model_classifier_for_alpha_complex
  <Alpha_complex>                                                   Model_classifier;

  //! Representation of a contact, that is a pair of particles.
  typedef boost::tuple<Particle_vertex_handle, Particle_vertex_handle>            Contact;

  //! Sorted set of particles.
  typedef std::set<Particle_vertex_handle>                    Particles_set;

  //! Set of contacts sorted using the lexicographical order.
  typedef std::set<Contact>                            Contacts_set;

  //! Map the identifier of an interface to the set of particles and contacts involved at this interface.
  typedef std::map<Identifier_type, std::pair<Particles_set, Contacts_set> > Interfaces_to_contacts;

  //! Attach the identifier of partners to the corresponding vertices in the interfaces graph.
  typedef boost::property<boost::vertex_index_t, int,
			  boost::property<boost::vertex_name_t, Identifier_type> > Vertex_properties;

  //! Attach two weights (the number of contacts and the number of connected components) to the edges of the interfaces graph.
  typedef boost::property
  <boost::edge_index_t, int, 
   boost::property<boost::edge_name_t, Identifier_type,
		   boost::property<boost::edge_weight_t, int,
				   boost::property<boost::edge_weight2_t, int> > > > Edge_properties;

public:

  //! Representation of the interfaces graph, where vertices are labelled with an identifier, and edges are weighted with the number of c.c and the number of contacts.
  typedef boost::adjacency_list<boost::vecS, boost::vecS,
				boost::undirectedS,
				Vertex_properties, 
				Edge_properties>                   Interfaces_graph;

private:

  //! Representation of a vertex in the intergfaces graph.
  typedef typename boost::graph_traits<Interfaces_graph>::
  vertex_descriptor                                               Interfaces_graph_vertex;

  //! Representation of an edge in the intergfaces graph.
  typedef typename boost::graph_traits<Interfaces_graph>::
  edge_descriptor                                                 Interfaces_graph_edge; 

  //! Iterator over all the vertices of the intergfaces graph.
  typedef typename boost::graph_traits<Interfaces_graph>::
  vertex_iterator                                                 Interfaces_graph_vertices_iterator;

  //! Iterator over all the edges of the intergfaces graph.
  typedef typename boost::graph_traits<Interfaces_graph>::
  edge_iterator                                                   Interfaces_graph_edges_iterator; 


  struct Particle_for_union_find;

  //! Union-find engine where the vertices are the particles of the molecular complex.
  typedef SBL::CADS::T_Union_find_contains_with_map<Particle_for_union_find>     Union_find_interface;

  template <class Name1, class Name2>
  class T_Double_label_writer;

  //! \name Attributes
  //! @{
    
private:

  //! Accessor to the identifier of a partner.
  GetIdentifier m_identifier;

  //! Tag checking that the inter-chains computation mode is on.
  bool          m_only_interchains_contacts;

  //! @}
  //! \name Constructors
  //! @{
    
public:

  //! Constructor initializing the identifier accessor and the inter-chains computation mode.
  inline T_Space_filling_model_interface_finder(const GetIdentifier& identifier = GetIdentifier(), bool only_interchains_contact = false);

  //! @}
  //! \name Functor
  //! @{
    
public:

  //! Functor constructing the interfaces_graph from a range of particles, with a possible added radius to all particles, and a possible threshold on the size of the interfaces to be reported.
  template <class InputIterator>
  inline void operator()(InputIterator begin, InputIterator end, Interfaces_graph& graph, unsigned threshold = 0)const;

  //! Functor constructing the interfaces_graph from a range of particles, with a possible threshold on the size of the interfaces to be reported.
  template <class InputIterator>
  inline void operator()(InputIterator begin, InputIterator end, Interfaces_graph& graph, unsigned threshold = 0)const;

  //! Print the graph on dot format into an output stream.
  inline void print(const Interfaces_graph& graph, std::ostream& out)const;

  //! @}
  //! \name Parameters
  //! @{
    
public:

  //! Switch the mode of computation: compute only inter-chains interfaces or not.
  inline void set_only_interchains_contacts(bool b);

  //! @}
  //! \name Internal Methods
  //! @{

private:

  //! Allows to write the vertices' label and the edges' weights in the dot file.
  template <class Name1, class Name2>
  T_Double_label_writer<Name1, Name2> make_double_label_writer(const Name1& name1, const Name2& name2)const;

  //! Compute the number of connected components of the interface defined by the given particles and contacts.
  unsigned get_number_of_connected_components(Particles_set& particles, Contacts_set& contacts)const;

  //! Report the particles making a mediated contact with the same mediator's particle.
  void record_mediated_contact(Particle_vertex_handle p, Particle_vertex_handle q, const Model_classifier& classifier, Interfaces_to_contacts& interfaces)const;

  //! Report particles making a contact.
  inline void record_contact(Particle_vertex_handle p, Particle_vertex_handle q, Interfaces_to_contacts& interfaces)const;

  //! Check that p is in a partner, q in a mediator, and that q makes a contact with p and another particles in another partner.
  inline bool is_mediated_contact(Particle_vertex_handle p, Particle_vertex_handle q)const;

  //! Check that p and q are in different partners and make a contact.
  inline bool is_contact(Particle_vertex_handle p, Particle_vertex_handle q)const;

  //! @}
  
};//end class T_Space_filling_model_interface_finder
  
//Implementation

//! Wrapper for a particle for Union-Find
template <class ParticleTraitsBase, class MediatorLabelTraits, class GetIdentifier>
struct T_Space_filling_model_interface_finder<ParticleTraitsBase, MediatorLabelTraits, GetIdentifier>::
  Particle_for_union_find
{
  //Type

public:

  typedef Particle_for_union_find Self;

  //! \name Attributes
  //! @{

private:

  //! Particle associated to the Union-Find vertex.
  Particle_vertex_handle m_p;

  //! @}
  //! \name Constructors
  //! @{

public:

  //! Initialize the wrapper with a particle.
  inline Particle_for_union_find(Particle_vertex_handle p)
    : m_p(p)
  {  
  }

  //! @}
  //! \name Ordering
  //! @{

public:

  //! Ordering identical to the one for particles.
  friend bool operator<(const Particle_for_union_find& p, const Particle_for_union_find& q)
  {  
    return *p.m_p < *q.m_p;
  }

  //! @}

};//end Particle_for_union_find

//! Functor allowing to write two properties associated to a vertex or an edge into a dot file representing a graph.
template <class ParticleTraitsBase, class MediatorLabelTraits, class GetIdentifier>
template <class Name1, class Name2>
struct T_Space_filling_model_interface_finder<ParticleTraitsBase, MediatorLabelTraits, GetIdentifier>::
  T_Double_label_writer
{
  //Type

public:

  typedef T_Double_label_writer<Name1, Name2> Self;

  //! \name Attributes
  //! @{

private:

  //! First property of the graph item.
  Name1 m_name1;

  //! Second property of the graph item.
  Name2 m_name2;

  //! @}
  //! \name Constructors
  //! @{

public:

  //! Initialize the two properties to the graph item.
  inline T_Double_label_writer(const Name1& name1, const Name2& name2)
    : m_name1(name1),
      m_name2(name2)
  {
  }

  //! @}
  //! \name Functors
  //! @{

public:
    
  //! Write in the otuput stream the two properties associated to one graph item.
  template <class VertexOrEdge>
  inline void operator()(std::ostream& out, const VertexOrEdge& v)const 
  {
    out << "[label=\"(" << this->m_name1[v]  << ", " << this->m_name2[v] << ")\"]";
  }

  //! @}

};//end class  T_Double_label_writer

template <class ParticleTraitsBase, class MediatorLabelTraits, class GetIdentifier>
T_Space_filling_model_interface_finder<ParticleTraitsBase, MediatorLabelTraits, GetIdentifier>::
T_Space_filling_model_interface_finder(const GetIdentifier& identifier, bool only_interchains_contacts)
  : m_identifier(identifier),
    m_only_interchains_contacts(false)
{
}

template <class ParticleTraitsBase, class MediatorLabelTraits, class GetIdentifier>
template <class InputIterator>
void
T_Space_filling_model_interface_finder<ParticleTraitsBase, MediatorLabelTraits, GetIdentifier>::
operator()(InputIterator begin, InputIterator end, Interfaces_graph& graph , unsigned threshold)const
{
  graph.clear();
  
  Triangulation T(begin, end);
  Alpha_complex A(T);
  Model_classifier model_classifier(A);
  //Step 0: find all the identifiers and mark mediators
  std::multimap<Identifier_type, Particle_vertex_handle> identifiers;
  Mediator_classifier mediator_classifier;
  std::vector<Particle_vertex_handle> particles;
  model_classifier.get_particles(std::back_inserter(particles));
  for(unsigned i = 0; i < particles.size(); i++)
    if(mediator_classifier(*particles[i]).first)
      {
	particles[i]->set_system_label(mediator_classifier(*particles[i]).second);
      }
    else if(!this->m_identifier.is_null_identifier(particles[i]))
      {
	particles[i]->set_system_label(SBL::Models::One_label_traits::A_LABEL);
	identifiers.insert(std::make_pair(this->m_identifier(particles[i]), particles[i]));
      }
  
  if(identifiers.empty())
    return;

  //Step 1: for each contact in the model, record it in a map
  Interfaces_to_contacts interfaces;
  std::vector<boost::tuple<Particle_vertex_handle, Particle_vertex_handle> > contacts;
  model_classifier.get_contacts_order_2(std::back_inserter(contacts));
  for(unsigned i = 0; i < contacts.size(); i++)
    if(this->is_contact(contacts[i].get<0>(), contacts[i].get<1>()))
      this->record_contact(contacts[i].get<0>(), contacts[i].get<1>(), interfaces);
    else if(this->is_mediated_contact(contacts[i].get<0>(), contacts[i].get<1>()))
      this->record_mediated_contact(contacts[i].get<0>(), contacts[i].get<1>(), model_classifier, interfaces);
    else if(this->is_mediated_contact(contacts[i].get<1>(), contacts[i].get<0>()))
      this->record_mediated_contact(contacts[i].get<1>(), contacts[i].get<0>(), model_classifier, interfaces);

  //if threshold is positive, we remove the interfaces with less than the given number of particles
  typename Interfaces_to_contacts::iterator remover = interfaces.begin();
  while(remover != interfaces.end())
    if(remover->second.first.size() <= threshold)
      {
	typename Interfaces_to_contacts::iterator it = remover;
	remover++;
	interfaces.erase(it);
      }
    else
      remover++;
      

  //Step 2: add one vertex in the graph for each identifier
  for(typename std::multimap<Identifier_type, Particle_vertex_handle>::const_iterator
	it = identifiers.begin(); it != identifiers.end(); it = identifiers.upper_bound(it->first))
    {
      Interfaces_graph_vertex v = boost::add_vertex(graph);
      boost::put(boost::vertex_name, graph, v, it->first);
    }

  //Step 3: add the edges 
  //Here, we can improve this.
  Interfaces_graph_vertices_iterator end_v = boost::vertices(graph).second;
  for(Interfaces_graph_vertices_iterator it = boost::vertices(graph).first; it != end_v; it++)
    for(Interfaces_graph_vertices_iterator jt = it; jt != end_v; jt++)
	if(jt != it)
	  {
	    Identifier_type id;
	    if(boost::get(boost::vertex_name, graph, *it) < boost::get(boost::vertex_name, graph, *jt))
	      id = boost::get(boost::vertex_name, graph, *it) + boost::get(boost::vertex_name, graph, *jt);
	    else
	      id = boost::get(boost::vertex_name, graph, *jt) + boost::get(boost::vertex_name, graph, *it);

	    typename Interfaces_to_contacts::iterator find = interfaces.find(id);
	    if(find == interfaces.end())
	      continue;

	    unsigned n = find->second.first.size();
	    if(n > 0)
	      {
		unsigned nb_cc = this->get_number_of_connected_components(find->second.first, find->second.second);

		Interfaces_graph_edge e = boost::add_edge(*it, *jt, graph).first;
		boost::put(boost::edge_weight, graph, e, n);
		boost::put(boost::edge_weight2, graph, e, nb_cc);
		boost::put(boost::edge_name, graph, e, id);
	      }
	  }


}

template <class ParticleTraitsBase, class MediatorLabelTraits, class GetIdentifier>
template <class InputIterator>
void
T_Space_filling_model_interface_finder<ParticleTraitsBase, MediatorLabelTraits, GetIdentifier>::
operator()(InputIterator begin, InputIterator end, Interfaces_graph& graph, unsigned threshold)const
{
  (*this)(begin, end, 0, graph, threshold);
}

template <class ParticleTraitsBase, class MediatorLabelTraits, class GetIdentifier>
void
T_Space_filling_model_interface_finder<ParticleTraitsBase, MediatorLabelTraits, GetIdentifier>::
set_only_interchains_contacts(bool b)
{
  this->m_only_interchains_contacts = b;
}

template <class ParticleTraitsBase, class MediatorLabelTraits, class GetIdentifier>
void
T_Space_filling_model_interface_finder<ParticleTraitsBase, MediatorLabelTraits, GetIdentifier>::
print(const Interfaces_graph& graph, std::ostream& out)const
{
  boost::write_graphviz(out, graph, 
			boost::make_label_writer(boost::get(boost::vertex_name, graph)),
			this->make_double_label_writer(boost::get(boost::edge_weight, graph),
						       boost::get(boost::edge_weight2, graph)));
}

template <class ParticleTraitsBase, class MediatorLabelTraits, class GetIdentifier>
template <class Name1, class Name2>
typename T_Space_filling_model_interface_finder<ParticleTraitsBase, MediatorLabelTraits, GetIdentifier>::template T_Double_label_writer<Name1, Name2> 
T_Space_filling_model_interface_finder<ParticleTraitsBase, MediatorLabelTraits, GetIdentifier>::
make_double_label_writer(const Name1& name1, const Name2& name2)const
{
  return T_Double_label_writer<Name1, Name2>(name1, name2);
}

template <class ParticleTraitsBase, class MediatorLabelTraits, class GetIdentifier>
unsigned
T_Space_filling_model_interface_finder<ParticleTraitsBase, MediatorLabelTraits, GetIdentifier>::
get_number_of_connected_components(Particles_set& particles, Contacts_set& contacts)const
{
  Union_find_interface uf;
  for(typename Particles_set::iterator it = particles.begin(); it != particles.end(); it++)
    uf.make_set(*it);

  //link incident particles.
  for(typename Contacts_set::iterator it = contacts.begin(); it != contacts.end(); it++)
    uf.union_sets((*it).get<0>(), (*it).get<1>());
  return uf.get_number_of_independent_sets();
}

template <class ParticleTraitsBase, class MediatorLabelTraits, class GetIdentifier>
bool
T_Space_filling_model_interface_finder<ParticleTraitsBase, MediatorLabelTraits, GetIdentifier>::
is_mediated_contact(Particle_vertex_handle p, Particle_vertex_handle q)const
{
  return p->is_partner() && q->is_mediator();
}

template <class ParticleTraitsBase, class MediatorLabelTraits, class GetIdentifier>
bool
T_Space_filling_model_interface_finder<ParticleTraitsBase, MediatorLabelTraits, GetIdentifier>::
is_contact(Particle_vertex_handle p, Particle_vertex_handle q)const
{ 
  if(p->is_partner() && q->is_partner())
    if(!this->m_only_interchains_contacts || p->chain_identifier() != q->chain_identifier())
      return this->m_identifier(p) != this->m_identifier(q);
    else
      return false;
  else
    return false;
}

template <class ParticleTraitsBase, class MediatorLabelTraits, class GetIdentifier>
void
T_Space_filling_model_interface_finder<ParticleTraitsBase, MediatorLabelTraits, GetIdentifier>::
record_mediated_contact(Particle_vertex_handle p, Particle_vertex_handle q, const Model_classifier& classifier, Interfaces_to_contacts& interfaces)const
{
  std::vector<Particle_vertex_handle> incident_particles;
  classifier.get_neighborhood(q, std::back_inserter(incident_particles));
  for(unsigned i = 0; i < incident_particles.size(); i++)
    if(incident_particles[i]->is_partner() &&
       this->m_identifier(incident_particles[i]) != this->m_identifier(p) &&
       classifier(incident_particles[i], q))
      if(!this->m_only_interchains_contacts || p->chain_identifier() != incident_particles[i]->chain_identifier())
	this->record_contact(p, incident_particles[i], interfaces);
}

template <class ParticleTraitsBase, class MediatorLabelTraits, class GetIdentifier>
void
T_Space_filling_model_interface_finder<ParticleTraitsBase, MediatorLabelTraits, GetIdentifier>::
record_contact(Particle_vertex_handle p, Particle_vertex_handle q, Interfaces_to_contacts& interfaces)const
{
  Identifier_type id;
  if(this->m_identifier(p) < this->m_identifier(q))
    id = this->m_identifier(p) + this->m_identifier(q);
  else
    id = this->m_identifier(q) + this->m_identifier(p);

  typename Interfaces_to_contacts::iterator find = interfaces.find(id);
  if(find == interfaces.end())
    find = interfaces.insert(std::make_pair(id, std::make_pair(Particles_set(), Contacts_set()))).first;
  
  find->second.first.insert(p);
  find->second.first.insert(q);
  if(*p < *q)
    find->second.second.insert(boost::make_tuple(p, q));
  else
    find->second.second.insert(boost::make_tuple(q, p));
}

#endif
