#ifndef _SPACE_FILLING_MODEL_INTERFACE_FINDER_MODULE_HPP_
#define _SPACE_FILLING_MODEL_INTERFACE_FINDER_MODULE_HPP_

/**
\file Space_filling_model_interface_finder_module.hpp

   \brief Computation of the interfaces graph of an input molecular complex.

   \author Tom Dreyfus

 */

#ifndef _SBL_MODULES_MODULE_BASE_HPP_
#include <SBL/Modules/Module_base.hpp>
#endif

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

#ifndef _SBL_CSB_MOLECULAR_STRUCTURE_TRAITS_HPP_
#include <SBL/CSB/Molecular_structure_traits.hpp>
#endif

#ifndef _SBL_CSB_MOLECULAR_MODEL_CLASSIFIER_FOR_ALPHA_COMPLEX_HPP_
#include <SBL/CSB/Molecular_model_classifier_for_alpha_complex.hpp>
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

#ifndef _BOOST_ARCHIVE_XML_OARCHIVE_HPP_
#define _BOOST_ARCHIVE_XML_OARCHIVE_HPP_
#include <boost/archive/xml_oarchive.hpp>
#endif
#ifndef _BOOST_GRAPH_ADJ_LIST_SERIALIZE_HPP_
#define _BOOST_GRAPH_ADJ_LIST_SERIALIZE_HPP_
#include <boost/graph/adj_list_serialize.hpp>
#endif
 
//List of classes
template <class ModuleTraits> 
class T_Space_filling_model_interface_finder_module; 

/**
   \addPackageInternalComponent{Space_filling_model_interface_finder, 

   \class T_Space_filling_model_interface_finder_module

   \brief  Compute the interfaces graph of an input molecular complex.

   \tparam ParticleTraitsBase Base traits class defining the types related to a particle (see \refPackage{ParticleTraits}).

   \tparam MediatorLabelTraits Traits class defining the mediator labels (see \refPackage{ParticleTraits}).

   \tparam GetIdentifier Get the primitive label identifier associated to a particle.
   } 
  */
template <class ModuleTraits>
class T_Space_filling_model_interface_finder_module : public SBL::Modules::Module_base
{

  //Types

public:

  typedef SBL::Modules::Module_base                                      Base;

  typedef T_Space_filling_model_interface_finder_module<ModuleTraits>    Self;

private:

  typedef typename ModuleTraits::Get_label_identifier                    Get_label_identifier;

  //! Traits class for particles enriched with partners, mediators and extras labels.
  typedef typename ModuleTraits::Particle_traits                         Particle_traits;

  //! Traits class for particles enriched  partners, mediators and extras labels.
  typedef typename ModuleTraits::Particles_container                     Particles_container;

  //! Type of the partner's identifier.
  typedef typename Get_label_identifier::result_type                     Identifier_type;

  //! Classifier for primitive mediators' labels.
  typedef typename Particle_traits::Primitive_mediator_classifier        Mediator_classifier;

  //! 3D weighted alpha-complex where each vertex is a particle.
  typedef typename ModuleTraits::Alpha_complex                           Alpha_complex;

  //! Underlaying 3D triangulation of the alpha-complex.
  typedef typename Alpha_complex::Triangulation_of_molecular_model       Triangulation;

  //! Number type used for representign geometric objects in the alpha-complex.
  typedef typename Alpha_complex::FT                                     FT;

  typedef SBL::CSB::T_Molecular_structure_traits<Particle_traits, 
						 Alpha_complex>          Molecular_structure_traits;

  typedef typename Molecular_structure_traits::Particle_handle            Particle_handle;

  typedef typename Molecular_structure_traits::Particle_handle_with_order Particle_handle_with_order;

  typedef typename Molecular_structure_traits::Contact                    Contact;

  typedef typename Molecular_structure_traits::Contact_with_order         Contact_with_order;

  //! Geometric classifier of a molecular model based on its alpha-complex.
  typedef SBL::CSB::T_Molecular_model_classifier_for_alpha_complex
  <Alpha_complex>                                                        Model_classifier;

  //! Sorted set of particles.
  typedef std::set<Particle_handle_with_order>                           Particles_set;

  //! Set of contacts sorted using the lexicographical order.
  typedef std::set<Contact_with_order>                                   Contacts_set;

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

  struct Is_less_edge;

  typedef std::multiset<Interfaces_graph_edge, Is_less_edge>      Interfaces_graph_edges_set;


  struct Particle_for_union_find;

  //! Union-find engine where the vertices are the particles of the molecular complex.
  typedef SBL::CADS::T_Union_find_contains_with_map<Particle_for_union_find>     Union_find_interface;

  template <class Name1, class Name2>
  class T_Double_label_writer;

  //! \name Attributes
  //! @{
    
private:

  //! Accessor to the identifier of a partner.
  Get_label_identifier  m_identifier;

  //! Tag checking that the inter-chains computation mode is on.
  bool                  m_only_interchains_contacts;

  //! Input

  Particles_container   m_particles;

  FT                    m_added_radius;

  Alpha_complex*        m_alpha_complex;  

  unsigned              m_threshold;

  //! Output
  Interfaces_graph      m_graph;

  //! @}
  //! \name Constructors
  //! @{
    
public:

  //! Constructor initializing the identifier accessor and the inter-chains computation mode.
  inline T_Space_filling_model_interface_finder_module(void);

  inline T_Space_filling_model_interface_finder_module(const Self& other);

  inline ~T_Space_filling_model_interface_finder_module(void);

  //! @}
  //! \name Input / Output
  //! @{
    
public:

  inline Get_label_identifier& get_label_identifier(void);

  inline FT& get_added_radius(void);

  inline Particles_container& get_particles(void);

  inline Alpha_complex*& get_alpha_complex(void);

  inline const Alpha_complex*& get_alpha_complex(void)const;

  inline Interfaces_graph& get_interfaces_graph(void);

  inline const Interfaces_graph& get_interfaces_graph(void)const;

  //! @}
  //! \name Functor
  //! @{
    
public:

  //! Functor constructing the interfaces_graph from a range of particles, with a possible added radius to all particles, and a possible threshold on the size of the interfaces to be reported.
  template <class InputIterator>
  inline void run(InputIterator begin, InputIterator end, const FT& added_radius, Interfaces_graph& graph, unsigned threshold = 0);

  //! Print the graph on dot format into an output stream.
  inline void print(const Interfaces_graph& graph, std::ostream& out)const;

  //! @}
  //! \name Parameters
  //! @{
    
public:

  //! Switch the mode of computation: compute only inter-chains interfaces or not.
  inline void set_only_interchains_contacts(bool b);
      
  //! @}
  //! \name Requirements
  //! @{
    
public:

  inline std::string get_name(void)const {return "Space_filling_model_interface_finder";}

  inline std::string get_output_prefix(void)const;

  //! Report high-level statistics on the built alpha-complex.
  inline void statistics(std::ostream& out);

  //! Report the alpha-complex in an output file.
  inline void report(const std::string& prefix);

  inline bool is_runnable(void)const;

  inline void run(bool verbose, std::ostream& out);

  inline Self* clone(void)const;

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
  void record_mediated_contact(Particle_handle p, Particle_handle q, const Model_classifier& classifier, Interfaces_to_contacts& interfaces)const;

  //! Report particles making a contact.
  inline void record_contact(Particle_handle p, Particle_handle q, Interfaces_to_contacts& interfaces)const;

  //! Check that p is in a partner, q in a mediator, and that q makes a contact with p and another particles in another partner.
  inline bool is_mediated_contact(Particle_handle p, Particle_handle q)const;

  //! Check that p and q are in different partners and make a contact.
  inline bool is_contact(Particle_handle p, Particle_handle q)const;

  //! @}
  
};//end class T_Space_filling_model_interface_finder_module
  
//Implementation

//! Wrapper for a particle for Union-Find
template <class ModuleTraits>
struct T_Space_filling_model_interface_finder_module<ModuleTraits>::
  Particle_for_union_find
{
  //Type

public:

  typedef Particle_for_union_find Self;

  //! \name Attributes
  //! @{

private:

  //! Particle associated to the Union-Find vertex.
  Particle_handle m_p;

  //! @}
  //! \name Constructors
  //! @{

public:

  //! Initialize the wrapper with a particle.
  inline Particle_for_union_find(Particle_handle p)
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
template <class ModuleTraits>
template <class Name1, class Name2>
struct T_Space_filling_model_interface_finder_module<ModuleTraits>::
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

template <class ModuleTraits>
struct T_Space_filling_model_interface_finder_module<ModuleTraits>::Is_less_edge
{
  //Type

public:

  typedef Is_less_edge Self;

  //! \name Attributes
  //! @{

private:

  const Interfaces_graph& m_graph;

  //! @}
  //! \name Constructors
  //! @{

public:

  //! Initialize the two properties to the graph item.
  inline Is_less_edge(const Interfaces_graph& graph)
    : m_graph(graph)
  {
  }

  //! @}
  //! \name Functors
  //! @{

public:
    
  //! Write in the otuput stream the two properties associated to one graph item.
  inline bool operator()(Interfaces_graph_edge e, Interfaces_graph_edge f)const 
  {
    return  boost::get(boost::edge_weight, this->m_graph, e) < boost::get(boost::edge_weight, this->m_graph, f);
  }

};//end class Is_less_edge

template <class ModuleTraits>
T_Space_filling_model_interface_finder_module<ModuleTraits>::
T_Space_filling_model_interface_finder_module(void)
  : Base("Binary Interfaces Finder"),
    m_only_interchains_contacts(false),
    m_added_radius(0),
    m_threshold(0),
    m_alpha_complex(NULL)
{
  this->get_options()->add_options()
    ("interchains-contacts-only",
     boost::program_options::value<bool>(&this->m_only_interchains_contacts)->default_value(false)->implicit_value(true), "Inspect only  interfaces involving different chains")
    ("bif-threshold",boost::program_options::value<unsigned>(&this->m_threshold)->default_value(0),"Threshold on the number of atoms at an interface");
}

template <class ModuleTraits>
T_Space_filling_model_interface_finder_module<ModuleTraits>::
T_Space_filling_model_interface_finder_module(const Self& other)
  : Base(other),
    m_only_interchains_contacts(other.m_only_interchains_contacts),
    m_added_radius(1.4),
    m_threshold(0),
    m_alpha_complex(NULL)
{
}

template <class ModuleTraits>
T_Space_filling_model_interface_finder_module<ModuleTraits>::
~T_Space_filling_model_interface_finder_module(void)
{
  if(this->m_alpha_complex != NULL)
    delete this->m_alpha_complex;
  this->m_alpha_complex = NULL;
}

template <class ModuleTraits>
typename T_Space_filling_model_interface_finder_module<ModuleTraits>::Get_label_identifier&
T_Space_filling_model_interface_finder_module<ModuleTraits>::
get_label_identifier(void)
{
  return this->m_identifier;
}

template <class ModuleTraits>
typename T_Space_filling_model_interface_finder_module<ModuleTraits>::FT&
T_Space_filling_model_interface_finder_module<ModuleTraits>::
get_added_radius(void)
{
  return this->m_added_radius;
}

template <class ModuleTraits>
typename T_Space_filling_model_interface_finder_module<ModuleTraits>::Particles_container&
T_Space_filling_model_interface_finder_module<ModuleTraits>::
get_particles(void)
{
  return this->m_particles;
}

template <class ModuleTraits>
typename T_Space_filling_model_interface_finder_module<ModuleTraits>::Alpha_complex*&
T_Space_filling_model_interface_finder_module<ModuleTraits>::
get_alpha_complex(void)
{
  return this->m_alpha_complex;
}

template <class ModuleTraits>
const typename T_Space_filling_model_interface_finder_module<ModuleTraits>::Alpha_complex*&
T_Space_filling_model_interface_finder_module<ModuleTraits>::
get_alpha_complex(void)const
{
  return this->m_alpha_complex;
}

template <class ModuleTraits>
typename T_Space_filling_model_interface_finder_module<ModuleTraits>::Interfaces_graph&
T_Space_filling_model_interface_finder_module<ModuleTraits>::
get_interfaces_graph(void)
{
  return this->m_graph;
}

template <class ModuleTraits>
const typename T_Space_filling_model_interface_finder_module<ModuleTraits>::Interfaces_graph&
T_Space_filling_model_interface_finder_module<ModuleTraits>::
get_interfaces_graph(void)const
{
  return this->m_graph;
}

template <class ModuleTraits>
template <class InputIterator>
void
T_Space_filling_model_interface_finder_module<ModuleTraits>::
run(InputIterator begin, InputIterator end, const FT& added_radius, Interfaces_graph& graph , unsigned threshold)
{
  Triangulation T(begin, end, added_radius);
  if(this->m_alpha_complex!= NULL)
    delete this->m_alpha_complex;
  this->m_alpha_complex = new Alpha_complex(T);
  Model_classifier model_classifier(*this->m_alpha_complex);
  //Step 0: find all the identifiers and mark mediators
  std::multimap<Identifier_type, Particle_handle> identifiers;
  Mediator_classifier mediator_classifier;
  std::vector<Particle_handle> particles;
  model_classifier.get_particles(std::back_inserter(particles));
  for(unsigned i = 0; i < particles.size(); i++)
    if(mediator_classifier(*particles[i]).first)
      particles[i]->set_mediator_label(mediator_classifier(*particles[i]).second);
      
    else if(!this->m_identifier.is_null_identifier(particles[i]))
      {
	particles[i]->set_partner_label(SBL::Models::One_label_traits::A_LABEL);
	identifiers.insert(std::make_pair(this->m_identifier(particles[i]), particles[i]));
      }
  
  if(identifiers.empty())
    return;

  //Step 1: for each contact in the model, record it in a map
  Interfaces_to_contacts interfaces;
  std::vector<boost::tuple<Particle_handle, Particle_handle> > contacts;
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
  for(typename std::multimap<Identifier_type, Particle_handle>::const_iterator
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

template <class ModuleTraits>
void
T_Space_filling_model_interface_finder_module<ModuleTraits>::
set_only_interchains_contacts(bool b)
{
  this->m_only_interchains_contacts = b;
}

template <class ModuleTraits>
void
T_Space_filling_model_interface_finder_module<ModuleTraits>::
print(const Interfaces_graph& graph, std::ostream& out)const
{
  boost::write_graphviz(out, graph, 
			boost::make_label_writer(boost::get(boost::vertex_name, graph)),
			this->make_double_label_writer(boost::get(boost::edge_weight, graph),
						       boost::get(boost::edge_weight2, graph)));
}

template <class ModuleTraits>
std::string
T_Space_filling_model_interface_finder_module<ModuleTraits>::
get_output_prefix(void)const
{
  std::string prefix = "";
  if(this->m_only_interchains_contacts)
    prefix += "_only_interchains_contacts_";
  if(this->m_threshold > 0)
    {
      std::ostringstream oss;
      oss << this->m_threshold;
      prefix += "_bif-threshold_" + oss.str() + "_";
    }
  return prefix;
}

template <class ModuleTraits>
void
T_Space_filling_model_interface_finder_module<ModuleTraits>::
statistics(std::ostream& out)
{
  int n = boost::num_vertices(this->m_graph)*(boost::num_vertices(this->m_graph) - 1)/2 ;
  out << "Found " << boost::num_edges(this->m_graph) << " non empty binary interfaces over " << n << " pairs."<< std::endl;

  Interfaces_graph_edges_set edges(this->m_graph);
  for(typename boost::graph_traits<Interfaces_graph>::edge_iterator 
	it = boost::edges(this->m_graph).first; it != boost::edges(this->m_graph).second; it++)
    edges.insert(*it);

  for(typename Interfaces_graph_edges_set::const_iterator it = edges.begin(); it != edges.end(); it++)
    {
      out << "-- " << boost::get(boost::edge_name, this->m_graph, *it)
	  << ": " << boost::get(boost::edge_weight, this->m_graph, *it) << " atoms defining " 
	  << boost::get(boost::edge_weight2, this->m_graph, *it) << " connected components." 
	  << std::endl;
    }
  out << "-- advanced analysis with AB partners: sbl-intervor-ABW-atomic.exe" 
      << " -f <PDB file name>"  
      << " -P <Partner 1> -P <Partner 2>"
      << " -v -o -l -w" << std::endl;

}


template <class ModuleTraits>
void
T_Space_filling_model_interface_finder_module<ModuleTraits>::
report(const std::string& prefix)
{
  std::ofstream out((prefix + "_interfaces_graph.dot").c_str());
  boost::write_graphviz(out, this->m_graph, 
			boost::make_label_writer(boost::get(boost::vertex_name, this->m_graph)),
			this->make_double_label_writer(boost::get(boost::edge_weight, this->m_graph),
						       boost::get(boost::edge_weight2, this->m_graph)));
  out.close();

  std::ofstream out_xml((prefix + "_interfaces_graph.xml").c_str());
  boost::archive::xml_oarchive* xml = new boost::archive::xml_oarchive(out_xml);
  *xml  << boost::serialization::make_nvp("interfaces_graph", this->m_graph);
  delete xml;
  out_xml.close();

}

template <class ModuleTraits>
bool
T_Space_filling_model_interface_finder_module<ModuleTraits>::
is_runnable(void)const
{
  return !this->m_particles.empty();
}

template <class ModuleTraits>
void
T_Space_filling_model_interface_finder_module<ModuleTraits>::
run(bool verbose, std::ostream& out)
{
  this->m_graph.clear();
  this->run(this->m_particles.begin(), this->m_particles.end(), this->m_added_radius, this->m_graph, this->m_threshold);
}

template <class ModuleTraits>
T_Space_filling_model_interface_finder_module<ModuleTraits>*
T_Space_filling_model_interface_finder_module<ModuleTraits>::
clone(void)const
{
  return new Self(*this);
}

template <class ModuleTraits>
template <class Name1, class Name2>
typename T_Space_filling_model_interface_finder_module<ModuleTraits>::template T_Double_label_writer<Name1, Name2> 
T_Space_filling_model_interface_finder_module<ModuleTraits>::
make_double_label_writer(const Name1& name1, const Name2& name2)const
{
  return T_Double_label_writer<Name1, Name2>(name1, name2);
}

template <class ModuleTraits>
unsigned
T_Space_filling_model_interface_finder_module<ModuleTraits>::
get_number_of_connected_components(Particles_set& particles, Contacts_set& contacts)const
{
  Union_find_interface uf;
  for(typename Particles_set::iterator it = particles.begin(); it != particles.end(); it++)
    uf.make_set(**it);

  //link incident particles.
  for(typename Contacts_set::iterator it = contacts.begin(); it != contacts.end(); it++)
    uf.union_sets(*(*it).get<0>(), *(*it).get<1>());
  return uf.get_number_of_independent_sets();
}

template <class ModuleTraits>
bool
T_Space_filling_model_interface_finder_module<ModuleTraits>::
is_mediated_contact(Particle_handle p, Particle_handle q)const
{
  return p->is_partner() && q->is_mediator();
}

template <class ModuleTraits>
bool
T_Space_filling_model_interface_finder_module<ModuleTraits>::
is_contact(Particle_handle p, Particle_handle q)const
{ 
  if(p->is_partner() && q->is_partner())
    if(!this->m_only_interchains_contacts || p->chain_identifier() != q->chain_identifier())
      return this->m_identifier(p) != this->m_identifier(q);
    else
      return false;
  else
    return false;
}

template <class ModuleTraits>
void
T_Space_filling_model_interface_finder_module<ModuleTraits>::
record_mediated_contact(Particle_handle p, Particle_handle q, const Model_classifier& classifier, Interfaces_to_contacts& interfaces)const
{
  std::vector<Particle_handle> incident_particles;
  classifier.get_neighborhood(q, std::back_inserter(incident_particles));
  for(unsigned i = 0; i < incident_particles.size(); i++)
    if(incident_particles[i]->is_partner() &&
       this->m_identifier(incident_particles[i]) != this->m_identifier(p) &&
       classifier(incident_particles[i], q))
      if(!this->m_only_interchains_contacts || p->chain_identifier() != incident_particles[i]->chain_identifier())
	this->record_contact(p, incident_particles[i], interfaces);
}

template <class ModuleTraits>
void
T_Space_filling_model_interface_finder_module<ModuleTraits>::
record_contact(Particle_handle p, Particle_handle q, Interfaces_to_contacts& interfaces)const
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
