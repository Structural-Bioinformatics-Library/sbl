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
#ifndef _SPACE_FILLING_MODEL_INTERFACE_FINDER_MODULE_HPP_
#define _SPACE_FILLING_MODEL_INTERFACE_FINDER_MODULE_HPP_

/**
\file Space_filling_model_interface_finder_module.hpp
   \brief Module building the Interfaces Graph of a molecular structure.
   \author  Frederic Cazals and Tom Dreyfus
   \details 
   <b>Namespace</b>: Modules\n

   <b>Dependency level</b>: ??\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :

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

#ifndef _SBL_CSB_MOLECULAR_GEOMETRIC_MODEL_CLASSIFIER_FOR_ALPHA_COMPLEX_HPP_
#include <SBL/CSB/Molecular_geometric_model_classifier_for_alpha_complex.hpp>
#endif

#ifndef _BOOST_TUPLE_TUPLE_COMPARISON_HPP_
#define _BOOST_TUPLE_TUPLE_COMPARISON_HPP_
#include <boost/tuple/tuple_comparison.hpp>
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

#ifndef _SBL_IO_VMD_VIEWER_HPP_
#include <SBL/IO/VMD_viewer.hpp>
#endif

#ifndef _SBL_IO_PYMOL_VIEWER_HPP_
#include <SBL/IO/PyMOL_viewer.hpp>
#endif

#ifndef _SBL_IO_CHIMERAX_VIEWER_HPP_
#include <SBL/IO/ChimeraX_viewer.hpp>
#endif

#ifndef _SBL_IO_POINT_3_MOLECULAR_VIEW_HPP_
#include <SBL/IO/Point_3_molecular_view.hpp>
#endif

#ifndef _SBL_IO_TEXT_MOLECULAR_VIEW_HPP_
#include <SBL/IO/Text_molecular_view.hpp>
#endif

#ifndef _SBL_IO_CHAIN_SELECTION_MOLECULAR_VIEW_HPP_
#include <SBL/IO/Chain_selection_molecular_view.hpp>
#endif
 
//List of classes
template <class ModuleTraits> 
class T_Space_filling_model_interface_finder_module; 

/**
   \sbl_add_package_internal_class{Space_filling_model_interface_finder, 

   \class T_Space_filling_model_interface_finder_module

   \brief   Module building the Interfaces Graph of a molecular structure.

   \details It first groups all particles of each primitive partner's
   label. Then\, it looks for all binary tricolor primitive interfaces\,
   meaning that:

   \li it looks for all possible pairs of different primitive partner's labels\,

   \li it records for each such pair the bicolor and mediated contacts
   (i.e direct contacts\, and contacts mediated by mediator's
   particles).

   The particle type is defined in the traits class
   T_Space_filling_model_interface_finder_module::Particle_traits and
   are store in a container of type
   T_Space_filling_model_interface_finder_traits::Particles_container. The
   method T_Space_filling_model_interface_finder_traits::get_particles
   returns a reference toi the particles' container. It is also
   possible to add a constant value to the radius of all particles
   with the method

   The primitive label of a particle is identified using the functor
   T_Space_filling_model_interface_finder_traits::Get_label_identifier. The
   method
   T_Space_filling_model_interface_finder_traits::get_label_identifier
   returns a reference to this functor.

   The contacts between particles are deduced from the
   \sbl_eql{\alpha}-complex instantiated from the type
   T_Space_filling_model_interface_finder_module::Alpha_complex.  The
   method
   T_Space_filling_model_interface_finder_traits::get_alpha_complex
   returns a reference to the output \sbl_eql{\alpha}-complex.

   Finally\, the output Interfaces Graph has the type
   T_Space_filling_model_interface_finder_module::Interfaces_graph :
   it is a boost graph where vertices are labeled with the
   corresponding partner's primitive label\, and edges are weighted by
   the number of contacts at the corresponding interface. The method
   T_Space_filling_model_interface_finder_module::get_interfaces_graph
   returns a reference to the Interfaces Graph.

   \tparam ModuleTraits Traits class defining the types T_Space_filling_model_interface_finder_module::Particle_traits\, T_Space_filling_model_interface_finder_module::Particles_container\, T_Space_filling_model_interface_finder_module::Get_label_identifier and T_Space_filling_model_interface_finder_module::Alpha_complex.
   } 
  */
template <class ModuleTraits>
class T_Space_filling_model_interface_finder_module : public SBL::Modules::Module_base
{

  //Types

public:

  typedef T_Space_filling_model_interface_finder_module<ModuleTraits>    Self;

  typedef SBL::Modules::Module_base                                      Base;

public:

  //! \copydoc T_Space_filling_model_interface_finder_traits::Particle_traits
  typedef typename ModuleTraits::Particle_traits                         Particle_traits;

  //! \copydoc T_Space_filling_model_interface_finder_traits::Particles_container
  typedef typename ModuleTraits::Particles_container                     Particles_container;

  //! \copydoc T_Space_filling_model_interface_finder_traits::Get_label_identifier
  typedef typename ModuleTraits::Get_label_identifier                    Get_label_identifier;

  //! \copydoc T_Space_filling_model_interface_finder_traits::Alpha_complex
  typedef typename ModuleTraits::Alpha_complex                           Alpha_complex;

private:

  //! Classifier for primitive mediators' labels.
  typedef typename Particle_traits::Primitive_mediator_classifier        Mediator_classifier;

  //! Type of the partner's identifier.
  typedef typename Get_label_identifier::result_type                     Identifier_type;

  //! Underlaying 3D triangulation of the alpha-complex.
  typedef typename Alpha_complex::Triangulation_of_molecular_model       Triangulation;

  //! Number type used for representign geometric objects in the alpha-complex.
  typedef typename Alpha_complex::FT                                     FT;

  //! \copydoc SBL::CSB::T_Molecular_structure_traits
  typedef SBL::CSB::T_Molecular_structure_traits<Particle_traits, 
						 Alpha_complex>          Molecular_structure_traits;

  //! \copydoc SBL::CSB::T_Molecular_structure_traits::Particle_vertex_handle
  typedef typename Molecular_structure_traits::Particle_vertex_handle            Particle_vertex_handle;

  //! \copydoc SBL::CSB::T_Molecular_structure_traits::Particle_vertex_handle_with_order
  typedef typename Molecular_structure_traits::Particle_vertex_handle_with_order Particle_vertex_handle_with_order;

  //! \copydoc SBL::CSB::T_Molecular_structure_traits::Contact
  typedef typename Molecular_structure_traits::Contact                    Contact;

  //! \copydoc SBL::CSB::T_Molecular_structure_traits::Contact_with_order
  typedef typename Molecular_structure_traits::Contact_with_order         Contact_with_order;

  //! \copydoc SBL::CSB::T_Molecular_geometric_model_classifier_for_alpha_complex
  typedef SBL::CSB::T_Molecular_geometric_model_classifier_for_alpha_complex
  <Alpha_complex>                                                        Model_classifier;

  //! Set of particles sorted by their atomic serial number (for atoms) or by their indices (pseudo-atoms).
  typedef std::set<Particle_vertex_handle_with_order>                           Particles_set;

  //! Set of contacts sorted using the lexicographical order over the particles they connect.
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

  //! Representation of the interfaces graph, where vertices are labeled with an identifier, and edges are weighted with the number of c.c and the number of contacts.
  typedef boost::adjacency_list<boost::vecS, boost::vecS,
				boost::undirectedS,
				Vertex_properties, 
				Edge_properties>                   Interfaces_graph;

private:

  //!   \cond INTERNAL_PUBLIC_METHODS

  struct Is_less_edge;

  struct Particle_for_union_find;

  template <class Name1, class Name2>
  class T_Double_label_writer;

  //! \endcond

  //! Vertex type in the Interfaces Graph.
  typedef typename boost::graph_traits<Interfaces_graph>::
  vertex_descriptor                                               Interfaces_graph_vertex;

  //! Edge type in the Interfaces Graph.
  typedef typename boost::graph_traits<Interfaces_graph>::
  edge_descriptor                                                 Interfaces_graph_edge; 

  //! Iterator over all the vertices of the Interfaces Graph.
  typedef typename boost::graph_traits<Interfaces_graph>::
  vertex_iterator                                                 Interfaces_graph_vertices_iterator;

  //! Iterator over all the edges of the Interfaces Graph.
  typedef typename boost::graph_traits<Interfaces_graph>::
  edge_iterator                                                   Interfaces_graph_edges_iterator; 

  //! Set of edges sorted by increasing interface size.
  typedef std::multiset<Interfaces_graph_edge, Is_less_edge>      Interfaces_graph_edges_set;

  //! \copydoc SBL::CADS::T_Union_find_contains_with_map
  typedef SBL::CADS::T_Union_find_contains_with_map<Particle_for_union_find>     Union_find_interface;

  //! \name Attributes
  //! @{
    
private:

  //! Input container of particles.
  Particles_container*   m_particles;

  //! Input functor identifying the labels.
  Get_label_identifier  m_identifier;

  //! Output \sbl_eql{\alpha}-complex.
  Alpha_complex*        m_alpha_complex;  

  //! Output Interfaces Graph.
  Interfaces_graph      m_graph;

  //! Parameter checking that the inter-chains computation mode is on.
  static bool                  s_only_interchains_contacts;

  //! Parameter for skipping all interfaces with less than a number of particles.
  static unsigned              s_threshold;

  static std::string           s_bif_viewer_name;

  //! \cond INTERNAL_PUBLIC_METHODS

  //! @}
  //! \name Constructors
  //! @{
    
public:

  //! Constructs the module with default parameters, and no input / output..
  inline T_Space_filling_model_interface_finder_module(void);

  //! Constructs the module by cloning the parameters but not the input / output.
  inline T_Space_filling_model_interface_finder_module(const Self& other);

  //! Deletes the \sbl_eql{\alpha}-complex.
  inline ~T_Space_filling_model_interface_finder_module(void);

  //! \endcond

  //! @}
  //! \name Input Accessors
  //! @{
    
public:

  //! Reference to the container of particles.
  inline Particles_container*& get_particles(void);

  //! Reference to the functor labeling the particles.
  inline Get_label_identifier& get_label_identifier(void);

  //! @}
  //! \name Output Accessors
  //! @{
    
public:

  //! Const reference to a pointer over the output \sbl_eql{\alpha}-complex.
  inline const Alpha_complex*& get_alpha_complex(void)const;

  //! Reference to a pointer over the output \sbl_eql{\alpha}-complex.
  inline Alpha_complex*& get_alpha_complex(void);

  //! Const reference to the output Interfaces Graph.
  inline Interfaces_graph& get_interfaces_graph(void);

  //! Reference to the output Interfaces Graph.
  inline const Interfaces_graph& get_interfaces_graph(void)const;

  //! @}
  //! \name Mandatory Requirements
  //! @{
    
public:

  //! \copydoc SBL::Modules::Module_base::run
  inline void run(unsigned verbose, std::ostream& out) override;

  //! \copydoc SBL::Modules::Module_base::is_runnable
  inline bool is_runnable(void) const override;

  //! \copydoc SBL::Modules::Module_base::statistics
  inline void statistics(std::ostream& out) override;

  //! \copydoc SBL::Modules::Module_base::clone
  inline Self* clone(void)const;

  //! \copydoc SBL::Modules::Module_base::get_name
  inline std::string get_name(void) const override;

  //! @}
  //! \name Optional Requirements
  //! @{
    
public:

  //! \copydoc SBL::Modules::Module_base::add_options(void)
  inline boost::program_options::options_description add_options(void) override;

  //! \copydoc SBL::Modules::Module_base::check_options
  inline bool check_options(std::string& message) const override;

  //! \copydoc SBL::Modules::Module_base::get_output_prefix
  inline std::string get_output_prefix(void) const override;

  //! \copydoc SBL::Modules::Module_base::report
  inline void report(const std::string& prefix) override;

  //! @}
  //! \name Internal Methods
  //! @{

private:

  template <class InputIterator, class MolecularViewer>
  inline void report_interfaces_graph(InputIterator begin, InputIterator end, MolecularViewer& viewer);

  //! Allows to write the vertices' label and the edges' weights in the dot file.
  template <class Name1, class Name2>
  T_Double_label_writer<Name1, Name2> make_double_label_writer(const Name1& name1, const Name2& name2)const;

  //! Computes the number of connected components of the interface defined by the given particles and contacts.
  unsigned get_number_of_connected_components(Particles_set& particles, Contacts_set& contacts)const;

  //! Reports the particles making a mediated contact with the same mediator's particle.
  void record_mediated_contact(Particle_vertex_handle p, Particle_vertex_handle q, const Model_classifier& classifier, Interfaces_to_contacts& interfaces)const;

  //! Report particles making a contact.
  inline void record_contact(Particle_vertex_handle p, Particle_vertex_handle q, Interfaces_to_contacts& interfaces)const;

  //! Checks that p is in a partner, q in a mediator, and that q makes a contact with p and another particles in another partner.
  inline bool is_mediated_contact(Particle_vertex_handle p, Particle_vertex_handle q)const;

  //! Checks that p and q are in different partners and make a contact.
  inline bool is_contact(Particle_vertex_handle p, Particle_vertex_handle q)const;

  //! Constructs the interfaces_graph from the input range of particles, with a possible added radius to all particles, and a possible threshold on the size of the interfaces to be reported.
  template <class InputIterator>
  inline void run(InputIterator begin, InputIterator end, Interfaces_graph& graph, unsigned threshold = 0);

  //! Prints the graph on dot format into an output stream.
  inline void print(const Interfaces_graph& graph, std::ostream& out)const;

  //! @}
  
};//end class T_Space_filling_model_interface_finder_module
  
//Implementation

//!   \cond INTERNAL_PUBLIC_METHODS

template <class ModuleTraits>
bool T_Space_filling_model_interface_finder_module<ModuleTraits>::s_only_interchains_contacts = false;

template <class ModuleTraits>
unsigned T_Space_filling_model_interface_finder_module<ModuleTraits>::s_threshold = 0;

template <class ModuleTraits>
std::string T_Space_filling_model_interface_finder_module<ModuleTraits>::s_bif_viewer_name = "none";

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
template <class ModuleTraits>
template <class Name1, class Name2>
class  T_Space_filling_model_interface_finder_module<ModuleTraits>::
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
  : Base(),
    m_alpha_complex(NULL)
{
}

template <class ModuleTraits>
T_Space_filling_model_interface_finder_module<ModuleTraits>::
T_Space_filling_model_interface_finder_module(const Self& other)
  : Base(other),
    m_alpha_complex(other.m_alpha_complex)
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

//!   \endcond

template <class ModuleTraits>
typename T_Space_filling_model_interface_finder_module<ModuleTraits>::Particles_container*&
T_Space_filling_model_interface_finder_module<ModuleTraits>::
get_particles(void)
{
  return this->m_particles;
}

template <class ModuleTraits>
typename T_Space_filling_model_interface_finder_module<ModuleTraits>::Get_label_identifier&
T_Space_filling_model_interface_finder_module<ModuleTraits>::
get_label_identifier(void)
{
  return this->m_identifier;
}

template <class ModuleTraits>
const typename T_Space_filling_model_interface_finder_module<ModuleTraits>::Alpha_complex*&
T_Space_filling_model_interface_finder_module<ModuleTraits>::
get_alpha_complex(void)const
{
  return this->m_alpha_complex;
}

template <class ModuleTraits>
typename T_Space_filling_model_interface_finder_module<ModuleTraits>::Alpha_complex*&
T_Space_filling_model_interface_finder_module<ModuleTraits>::
get_alpha_complex(void)
{
  return this->m_alpha_complex;
}

template <class ModuleTraits>
const typename T_Space_filling_model_interface_finder_module<ModuleTraits>::Interfaces_graph&
T_Space_filling_model_interface_finder_module<ModuleTraits>::
get_interfaces_graph(void)const
{
  return this->m_graph;
}

template <class ModuleTraits>
typename T_Space_filling_model_interface_finder_module<ModuleTraits>::Interfaces_graph&
T_Space_filling_model_interface_finder_module<ModuleTraits>::
get_interfaces_graph(void)
{
  return this->m_graph;
}

template <class ModuleTraits>
void
T_Space_filling_model_interface_finder_module<ModuleTraits>::
run(unsigned verbose, std::ostream& out)
{
  this->m_graph.clear();
  this->run(this->m_particles->begin(), this->m_particles->end(), this->m_graph, Self::s_threshold);
}

template <class ModuleTraits>
bool
T_Space_filling_model_interface_finder_module<ModuleTraits>::
is_runnable(void)const
{
  return !this->m_particles->empty();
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
T_Space_filling_model_interface_finder_module<ModuleTraits>*
T_Space_filling_model_interface_finder_module<ModuleTraits>::
clone(void)const
{
  return new Self(*this);
}

template <class ModuleTraits>
std::string
T_Space_filling_model_interface_finder_module<ModuleTraits>::
get_name(void)const
{
  return "Space_filling_model_interface_finder";
}

template <class ModuleTraits>
boost::program_options::options_description
T_Space_filling_model_interface_finder_module<ModuleTraits>::
add_options(void)
{
  boost::program_options::options_description options("Geomtrical Interfaces Finder");
  options.add_options()
    ("interchains-contacts-only",
     boost::program_options::bool_switch(&Self::s_only_interchains_contacts)->default_value(false)->implicit_value(true), "Inspect only  interfaces involving different chains")
    ("bif-threshold",boost::program_options::value<unsigned>(&Self::s_threshold)->default_value(0),"Threshold on the number of atoms at an interface")
    ("bif-viewer",
     boost::program_options::value<std::string>(&Self::s_bif_viewer_name)->default_value("none"), "Viewer for the binary interfaces graph (vmd, pymol, chimerax or none)");
  return options;
}

template <class ModuleTraits>
bool
T_Space_filling_model_interface_finder_module<ModuleTraits>::
check_options(std::string& message)const
{
  if(Self::s_bif_viewer_name.compare("vmd") != 0 && Self::s_bif_viewer_name.compare("pymol") != 0 && Self::s_bif_viewer_name.compare("chimerax") != 0 && Self::s_bif_viewer_name.compare("none") != 0)
    {
      message = "Error: molecular viewer should be vmd, pymol, chimerax or none !";
      return false;
    }
  return Base::check_options(message);
}

template <class ModuleTraits>
std::string
T_Space_filling_model_interface_finder_module<ModuleTraits>::
get_output_prefix(void)const
{
  std::string prefix = "";
  if(Self::s_only_interchains_contacts)
    prefix += "_only_interchains_contacts_";
  if(Self::s_threshold > 0)
    {
      std::ostringstream oss;
      oss << Self::s_threshold;
      prefix += "_bif_threshold_" + oss.str() + "_";
    }
  return prefix;
}

template <class ModuleTraits>
template <class InputIterator, class MolecularViewer>
void
T_Space_filling_model_interface_finder_module<ModuleTraits>::
report_interfaces_graph(InputIterator begin, InputIterator end, MolecularViewer& viewer)
{
  //Compute centroid of all atoms for a given label
  std::map<Identifier_type, std::pair<typename CGAL::Cartesian<FT>::Point_3, unsigned> > identifier_to_centroid;
  for(InputIterator it = begin; it != end; it++)
    {
      typename std::map<Identifier_type, std::pair<typename CGAL::Cartesian<FT>::Point_3, unsigned> >::iterator
    find = identifier_to_centroid.find(this->m_identifier(*it));
      if(find == identifier_to_centroid.end())
    find = identifier_to_centroid.insert(std::make_pair(this->m_identifier(*it),
                                std::make_pair(typename CGAL::Cartesian<FT>::Point_3((*it).x(), (*it).y(), (*it).z()),
                                       1))).first;
      else
    {
      find->second.first = typename CGAL::Cartesian<FT>::Point_3(find->second.first.x() + (*it).x(), 
                                     find->second.first.y() + (*it).y(),
                                     find->second.first.z() + (*it).z());
      find->second.second++;
    }
    }
  
  std::list<std::pair<std::string, typename CGAL::Cartesian<FT>::Point_3> > centroids;
  for(typename std::map<Identifier_type, std::pair<typename CGAL::Cartesian<FT>::Point_3, unsigned> >::iterator
    it = identifier_to_centroid.begin(); it != identifier_to_centroid.end(); it++)
    {
      (*it).second.first = typename CGAL::Cartesian<FT>::Point_3((*it).second.first.x() / (*it).second.second,
                                 (*it).second.first.y() / (*it).second.second,
                                 (*it).second.first.z() / (*it).second.second);
      std::ostringstream oss;
      oss << (*it).first;
      centroids.push_back(std::make_pair(oss.str(), (*it).second.first));
    }
  

  //For each interface, draw an edge linking the centroids
  std::list<std::pair<typename CGAL::Cartesian<FT>::Point_3, typename CGAL::Cartesian<FT>::Point_3> > interfaces;
  std::list<std::pair<std::string, typename CGAL::Cartesian<FT>::Point_3> > interfaces_info;
  for(Interfaces_graph_edges_iterator it = boost::edges(this->m_graph).first; it != boost::edges(this->m_graph).second; it++)
    {
      interfaces.push_back(std::make_pair(identifier_to_centroid[boost::get(boost::vertex_name, this->m_graph, boost::source(*it, this->m_graph))].first,
                      identifier_to_centroid[boost::get(boost::vertex_name, this->m_graph, boost::target(*it, this->m_graph))].first));
      std::ostringstream oss;
      oss << "(" << boost::get(boost::edge_weight, this->m_graph, *it) << ", " << boost::get(boost::edge_weight2, this->m_graph, *it) << ")";
      interfaces_info.push_back(std::make_pair(oss.str(),
                           typename CGAL::Cartesian<FT>::Point_3((interfaces.back().first.x() + interfaces.back().second.x())/2,
                                             (interfaces.back().first.y() + interfaces.back().second.y())/2,
                                             (interfaces.back().first.z() + interfaces.back().second.z())/2)
                           )
                );
    }
  
  // Create a unified collection of all geometric objects for the interaction graph
  std::list<std::pair<std::string, typename CGAL::Cartesian<FT>::Point_3> > all_graph_objects;
  std::list<std::pair<typename CGAL::Cartesian<FT>::Point_3, typename CGAL::Cartesian<FT>::Point_3> > all_graph_lines;
  
  all_graph_objects.insert(all_graph_objects.end(), centroids.begin(), centroids.end());
  all_graph_objects.insert(all_graph_objects.end(), interfaces_info.begin(), interfaces_info.end());
  all_graph_lines.insert(all_graph_lines.end(), interfaces.begin(), interfaces.end());
  
  // Send all objects to viewer as a single interaction graph
  viewer.set_graphics_color("blue");
  viewer << std::make_pair("Interaction_graph", std::make_pair(all_graph_objects.begin(), all_graph_objects.end()));
  viewer << std::make_pair(all_graph_lines.begin(), all_graph_lines.end());
  
  viewer.finalize_molecule();

  //For each identifier, create a selection for this identifier
  std::size_t i = 0;
  for(typename std::map<Identifier_type, std::pair<typename CGAL::Cartesian<FT>::Point_3, unsigned> >::iterator
    it = identifier_to_centroid.begin(); it != identifier_to_centroid.end(); it++, i++)
    {
      std::string id = "chain_" + it->first;
      
      // Create chain selection object instead of collecting particles
      SBL::IO::Chain_selection chain_sel(it->first);
      
      // Use the viewer-agnostic selection object
      viewer << std::make_pair(id.c_str(), chain_sel);
      viewer.set_color(i);
      viewer.set_representation("NewRibbons");
      viewer.finalize_molecule();
    }
  
  
}

template <class ModuleTraits>
void
T_Space_filling_model_interface_finder_module<ModuleTraits>::
report(const std::string& prefix)
{
  std::ofstream out((prefix + "vor_interfaces_graph.dot").c_str());
  boost::write_graphviz(out, this->m_graph, 
			boost::make_label_writer(boost::get(boost::vertex_name, this->m_graph)),
			this->make_double_label_writer(boost::get(boost::edge_weight, this->m_graph),
						       boost::get(boost::edge_weight2, this->m_graph)));
  out.close();

  std::ofstream out_xml((prefix + "vor_interfaces_graph.xml").c_str());
  boost::archive::xml_oarchive* xml = new boost::archive::xml_oarchive(out_xml);
  *xml  << boost::serialization::make_nvp("interfaces_graph", this->m_graph);
  delete xml;
  out_xml.close();

  if(Self::s_bif_viewer_name.compare("vmd") == 0)
    {
      std::ofstream* vmd_out = new std::ofstream((prefix + "vor_interfaces_graph.vmd").c_str());
      SBL::IO::VMD_viewer* vmd_viewer = new SBL::IO::VMD_viewer(*vmd_out);
      vmd_viewer->set_cloning(true);
      this->report_interfaces_graph(this->m_particles->begin(), this->m_particles->end(), *vmd_viewer);
      delete vmd_viewer;
      delete vmd_out;
    }
  else if(Self::s_bif_viewer_name.compare("pymol") == 0)
    {
      std::ofstream* pymol_out = new std::ofstream((prefix + "vor_interfaces_graph.py").c_str());
      SBL::IO::PyMOL_viewer* pymol_viewer = new SBL::IO::PyMOL_viewer(*pymol_out);
      this->report_interfaces_graph(this->m_particles->begin(), this->m_particles->end(), *pymol_viewer);
      delete pymol_viewer;
      delete pymol_out;

    }
  else if(Self::s_bif_viewer_name.compare("chimerax") == 0)
    {
      std::ofstream* chimerax_out = new std::ofstream((prefix + "vor_interfaces_graph_chimerax.py").c_str());
      SBL::IO::ChimeraX_viewer* chimerax_viewer = new SBL::IO::ChimeraX_viewer(*chimerax_out);
      this->report_interfaces_graph(this->m_particles->begin(), this->m_particles->end(), *chimerax_viewer);
      delete chimerax_viewer;
      delete chimerax_out;

    }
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
    uf.union_sets(*boost::get<0>(*it), *boost::get<1>(*it));
  return uf.get_number_of_independent_sets();
}

template <class ModuleTraits>
void
T_Space_filling_model_interface_finder_module<ModuleTraits>::
record_mediated_contact(Particle_vertex_handle p, Particle_vertex_handle q, const Model_classifier& classifier, Interfaces_to_contacts& interfaces)const
{
  std::vector<Particle_vertex_handle> incident_particles;
  classifier.get_neighborhood(q, std::back_inserter(incident_particles));
  for(unsigned i = 0; i < incident_particles.size(); i++)
    if(incident_particles[i]->get_particle().is_partner() &&
       this->m_identifier(incident_particles[i]) != this->m_identifier(p) &&
       classifier(incident_particles[i], q))
      if(!Self::s_only_interchains_contacts || p->get_particle().chain_identifier() != incident_particles[i]->get_particle().chain_identifier())
	this->record_contact(p, incident_particles[i], interfaces);
}

template <class ModuleTraits>
void
T_Space_filling_model_interface_finder_module<ModuleTraits>::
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

template <class ModuleTraits>
bool
T_Space_filling_model_interface_finder_module<ModuleTraits>::
is_mediated_contact(Particle_vertex_handle p, Particle_vertex_handle q)const
{
  return p->get_particle().is_partner() && q->get_particle().is_mediator();
}

template <class ModuleTraits>
bool
T_Space_filling_model_interface_finder_module<ModuleTraits>::
is_contact(Particle_vertex_handle p, Particle_vertex_handle q)const
{ 
  if(p->get_particle().is_partner() && q->get_particle().is_partner())
    if(!Self::s_only_interchains_contacts || p->get_particle().chain_identifier() != q->get_particle().chain_identifier())
      return this->m_identifier(p) != this->m_identifier(q);
    else
      return false;
  else
    return false;
}

template <class ModuleTraits>
template <class InputIterator>
void
T_Space_filling_model_interface_finder_module<ModuleTraits>::
run(InputIterator begin, InputIterator end, Interfaces_graph& graph , unsigned threshold)
{
  Triangulation T(begin, end);
  if(this->m_alpha_complex!= NULL)
    delete this->m_alpha_complex;
  this->m_alpha_complex = new Alpha_complex(T);
  Model_classifier model_classifier(*this->m_alpha_complex);
  //Step 0: find all the identifiers and mark mediators
  std::multimap<Identifier_type, Particle_vertex_handle> identifiers;
  Mediator_classifier mediator_classifier;
  std::vector<Particle_vertex_handle> particles;
  model_classifier.get_particles(std::back_inserter(particles));
  for(unsigned i = 0; i < particles.size(); i++)
    if(mediator_classifier(particles[i]->get_particle()).first)
      particles[i]->get_particle().set_mediator_label(mediator_classifier(particles[i]->get_particle()).second);
      
    else if(!this->m_identifier.is_null_identifier(particles[i]))
      {
	particles[i]->get_particle().set_partner_label(SBL::Models::One_label_traits::A_LABEL);
	identifiers.insert(std::make_pair(this->m_identifier(particles[i]), particles[i]));
      }
  
  if(identifiers.empty())
    return;

  //Step 1: for each contact in the model, record it in a map
  Interfaces_to_contacts interfaces;
  std::vector<boost::tuple<Particle_vertex_handle, Particle_vertex_handle> > contacts;
  model_classifier.get_contacts_order_2(std::back_inserter(contacts));
  for(unsigned i = 0; i < contacts.size(); i++)
    if(this->is_contact(boost::get<0>(contacts[i]), boost::get<1>(contacts[i])))
      this->record_contact(boost::get<0>(contacts[i]), boost::get<1>(contacts[i]), interfaces);
    else if(this->is_mediated_contact(boost::get<0>(contacts[i]), boost::get<1>(contacts[i])))
      this->record_mediated_contact(boost::get<0>(contacts[i]), boost::get<1>(contacts[i]), model_classifier, interfaces);
    else if(this->is_mediated_contact(boost::get<1>(contacts[i]), boost::get<0>(contacts[i])))
      this->record_mediated_contact(boost::get<1>(contacts[i]), boost::get<0>(contacts[i]), model_classifier, interfaces);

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

#endif
