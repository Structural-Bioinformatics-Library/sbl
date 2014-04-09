#ifndef _BINARY_INTERFACES_FINDER_HPP_
#define _BINARY_INTERFACES_FINDER_HPP_

#ifndef _ABS_MODELS_ONE_LABEL_TRAITS_HPP_
#include "ABS-models/One_label_traits.hpp"
#endif

#ifndef _ABS_MODELS_NO_LABEL_TRAITS_HPP_
#include "ABS-models/No_label_traits.hpp"
#endif

#ifndef _ABS_MODELS_PARTICLE_WITH_SYSTEM_LABEL_TRAITS_HPP_
#include "ABS-models/Particle_with_system_label_traits.hpp"
#endif
 
#ifndef _CSB_ALPHA_COMPLEX_OF_MOLECULAR_MODEL_HPP_
#include "ABS-core/CSB/Alpha_complex_of_molecular_model.hpp"
#endif
 
#ifndef _CSB_MOLECULAR_MODEL_CLASSIFIER_FOR_ALPHA_COMPLEX_HPP_
#include "ABS-core/CSB/Molecular_model_classifier_for_alpha_complex.hpp"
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
template <class ParticleTraitsBase, class MediatorLabelTraits> class T_Binary_interfaces_finder;

  /**
     \addPackageComponent{Intervor, T_Binary_interfaces_finder, Binary_interfaces_finder.hpp, Given a molecular structure, return its corresponding connectivity graph of chains.} 
  */
template <class ParticleTraitsBase, class MediatorLabelTraits>
class T_Binary_interfaces_finder
{

public:

  typedef T_Binary_interfaces_finder<ParticleTraitsBase,
			      MediatorLabelTraits>                   Self;

private:

  typedef T_Particle_with_system_label_traits<ParticleTraitsBase,
					      One_label_traits,
					      MediatorLabelTraits,
					      No_label_traits>      Particle_traits;

  typedef typename Particle_traits::Primitive_mediator_classifier   Mediator_classifier;

  typedef CSB::T_Alpha_complex_of_molecular_model<Particle_traits>  Alpha_complex;

  typedef typename Alpha_complex::Triangulation_of_molecular_model  Triangulation;

  typedef typename Alpha_complex::FT                                FT;

  typedef typename Alpha_complex::Particle_handle                   Particle_handle;

  typedef CSB::T_Molecular_model_classifier_for_alpha_complex
  <Alpha_complex>                                                   Model_classifier;

  struct Is_lower_particle
  {
    inline bool operator()(Particle_handle p, Particle_handle q)const {return p->get_index() < q->get_index();}
  };

  typedef std::set<Particle_handle, Is_lower_particle>                    Particles_set;

  typedef std::map<std::string, Particles_set>                     Interfaces_to_particles;

  typedef boost::property<boost::vertex_index_t, int,
			  boost::property<boost::vertex_name_t, std::string> 
			  >                                        Vertex_properties;

  typedef boost::property
  <boost::edge_index_t, int, 
   boost::property<boost::edge_weight_t, int,
		   boost::property<boost::edge_name_t, std::string> > > Edge_properties;

public:

  typedef boost::adjacency_list<boost::vecS, boost::vecS,
				boost::undirectedS,
				Vertex_properties, 
				Edge_properties>                   Interfaces_graph;

private:

  typedef typename boost::graph_traits<Interfaces_graph>::
  vertex_descriptor                                               Interfaces_graph_vertex;

  typedef typename boost::graph_traits<Interfaces_graph>::
  vertex_iterator                                                 Interfaces_graph_vertices_iterator;

  typedef typename boost::graph_traits<Interfaces_graph>::
  edge_iterator                                                   Interfaces_graph_edges_iterator;

  typedef typename boost::graph_traits<Interfaces_graph>::
  edge_descriptor                                                 Interfaces_graph_edge;

  //! @}
  //! \name Functor
  //! @{
    
public:

  template <class InputIterator>
  inline void operator()(InputIterator begin, InputIterator end, const FT& added_radius, Interfaces_graph& graph)const;

  template <class InputIterator>
  inline void operator()(InputIterator begin, InputIterator end, Interfaces_graph& graph)const;

  inline void print(const Interfaces_graph& graph, std::ostream& out)const;

private:

  void record_mediated_contact(Particle_handle p, Particle_handle q, const Model_classifier& classifier, Interfaces_to_particles& interfaces)const;

  inline void record_contact(Particle_handle p, Particle_handle q, Interfaces_to_particles& interfaces)const;

  inline bool is_mediated_contact(Particle_handle p, Particle_handle q)const;

  inline bool is_contact(Particle_handle p, Particle_handle q)const;

  //! @}
  
};
  
//Implementation

template <class ParticleTraitsBase, class MediatorLabelTraits>
template <class InputIterator>
void
T_Binary_interfaces_finder<ParticleTraitsBase, MediatorLabelTraits>::
operator()(InputIterator begin, InputIterator end, const FT& added_radius, Interfaces_graph& graph)const
{
  graph.clear();
  
  Triangulation T(begin, end, added_radius);
  Alpha_complex A(T);
  Model_classifier model_classifier(A);

  //Step 0: find all the chains and mark mediators
  std::multimap<char, Particle_handle> chains;
  Mediator_classifier mediator_classifier;
  for(typename Alpha_complex::Finite_vertices_iterator 
	it = A.finite_vertices_begin(); it != A.finite_vertices_end(); it++)
    if(mediator_classifier(*it).first)
      it->set_system_label(mediator_classifier(*it).second);
    else
      {
	it->set_system_label(One_label_traits::A_LABEL);
	chains.insert(std::make_pair(it->chain_identifier(), it));
      }

  if(chains.empty())
    return;

  //Step 1: add one vertex in the graph for each chain
  for(typename std::multimap<char, Particle_handle>::const_iterator it = chains.begin(); it != chains.end(); it = chains.upper_bound(it->first))
    {
      Interfaces_graph_vertex v = boost::add_vertex(graph);
      std::ostringstream oss;
      oss << it->first;
      boost::put(boost::vertex_name, graph, v, oss.str());
    }

  //Step 2: for each contact in the model, record it in a map
  Interfaces_to_particles interfaces;
  std::vector<boost::tuple<Particle_handle, Particle_handle> > contacts;
  model_classifier.get_contacts_order_2(std::back_inserter(contacts));
  for(unsigned i = 0; i < contacts.size(); i++)
    if(this->is_contact(contacts[i].get<0>(), contacts[i].get<1>()))
      this->record_contact(contacts[i].get<0>(), contacts[i].get<1>(), interfaces);
    else if(this->is_mediated_contact(contacts[i].get<0>(), contacts[i].get<1>()))
      this->record_mediated_contact(contacts[i].get<0>(), contacts[i].get<1>(), model_classifier, interfaces);
    else if(this->is_mediated_contact(contacts[i].get<1>(), contacts[i].get<0>()))
      this->record_mediated_contact(contacts[i].get<1>(), contacts[i].get<0>(), model_classifier, interfaces);
       
  //Step 3: add the edges 
  Interfaces_graph_vertices_iterator end_v = boost::vertices(graph).second;
  for(Interfaces_graph_vertices_iterator it = boost::vertices(graph).first; it != end_v; it++)
    for(Interfaces_graph_vertices_iterator jt = it; jt != end_v; jt++)
	if(jt != it)
	  {
	    std::ostringstream oss;
	    if(boost::get(boost::vertex_name, graph, *it) < boost::get(boost::vertex_name, graph, *jt))
	    oss << boost::get(boost::vertex_name, graph, *it)
		<< boost::get(boost::vertex_name, graph, *jt);
	  else
	    oss << boost::get(boost::vertex_name, graph, *jt)
		<< boost::get(boost::vertex_name, graph, *it);

	    typename Interfaces_to_particles::const_iterator find = interfaces.find(oss.str());
	    if(find == interfaces.end())
	      continue;

	    unsigned n = find->second.size();
	    if(n > 0)
	      {
		Interfaces_graph_edge e = boost::add_edge(*it, *jt, graph).first;
		boost::put(boost::edge_weight, graph, e, n);
		boost::put(boost::edge_name, graph, e, oss.str());
	      }
	  }

}

template <class ParticleTraitsBase, class MediatorLabelTraits>
template <class InputIterator>
void
T_Binary_interfaces_finder<ParticleTraitsBase, MediatorLabelTraits>::
operator()(InputIterator begin, InputIterator end, Interfaces_graph& graph)const
{
  (*this)(begin, end, 0, graph);
}
 
template <class ParticleTraitsBase, class MediatorLabelTraits>
void
T_Binary_interfaces_finder<ParticleTraitsBase, MediatorLabelTraits>::
print(const Interfaces_graph& graph, std::ostream& out)const
{
  boost::write_graphviz(out, graph, 
			boost::make_label_writer(boost::get(boost::vertex_name, graph)), 
			boost::make_label_writer(boost::get(boost::edge_weight, graph)));
}

template <class ParticleTraitsBase, class MediatorLabelTraits>
bool
T_Binary_interfaces_finder<ParticleTraitsBase, MediatorLabelTraits>::
is_mediated_contact(Particle_handle p, Particle_handle q)const
{
  return p->is_partner() && q->is_mediator();
}

template <class ParticleTraitsBase, class MediatorLabelTraits>
bool
T_Binary_interfaces_finder<ParticleTraitsBase, MediatorLabelTraits>::
is_contact(Particle_handle p, Particle_handle q)const
{ 
  if(p->is_partner() && q->is_partner())
    return p->chain_identifier() != q->chain_identifier();
  else
    return false;
}

template <class ParticleTraitsBase, class MediatorLabelTraits>
void
T_Binary_interfaces_finder<ParticleTraitsBase, MediatorLabelTraits>::
record_mediated_contact(Particle_handle p, Particle_handle q, const Model_classifier& classifier, Interfaces_to_particles& interfaces)const
{
  std::vector<Particle_handle> incident_particles;
  classifier.get_neighborhood(q, std::back_inserter(incident_particles));
  for(unsigned i = 0; i < incident_particles.size(); i++)
    if(incident_particles[i]->is_partner() &&
       incident_particles[i]->chain_identifier() != p->chain_identifier() &&
       classifier(incident_particles[i], q))
      this->record_contact(p, incident_particles[i], interfaces);
}

template <class ParticleTraitsBase, class MediatorLabelTraits>
void
T_Binary_interfaces_finder<ParticleTraitsBase, MediatorLabelTraits>::
record_contact(Particle_handle p, Particle_handle q, Interfaces_to_particles& interfaces)const
{
  std::ostringstream oss;
  if(p->chain_identifier() < q->chain_identifier())
    oss << p->chain_identifier()
	<< q->chain_identifier();
  else
    oss << q->chain_identifier()
	<< p->chain_identifier();

  typename Interfaces_to_particles::iterator find = interfaces.find(oss.str());
  if(find == interfaces.end())
    find = interfaces.insert(std::make_pair(oss.str(), Particles_set())).first;

  find->second.insert(p);
  find->second.insert(q);
}

#endif
