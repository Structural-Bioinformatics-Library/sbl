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
#ifndef _SPACE_FILLING_MODEL_BIOCHEMICAL_INTERFACE_FINDER_MODULE_HPP_
#define _SPACE_FILLING_MODEL_BIOCHEMICAL_INTERFACE_FINDER_MODULE_HPP_

/**
\file Space_filling_model_biochemical_interface_finder_module.hpp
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

#ifndef _SBL_IO_POINT_3_MOLECULAR_VIEW_HPP_
#include <SBL/IO/Point_3_molecular_view.hpp>
#endif

#ifndef _SBL_IO_TEXT_MOLECULAR_VIEW_HPP_
#include <SBL/IO/Text_molecular_view.hpp>
#endif

#ifndef _SBL_CSB_SALT_BRIDGES_FINDER_HPP_
#include <SBL/CSB/Salt_bridges_finder.hpp>
#endif
 
//List of classes
template <class ModuleTraits> 
class T_Space_filling_model_biochemical_interface_finder_module; 

/**
   \sbl_add_package_internal_class{Space_filling_model_interface_finder, 

   \class T_Space_filling_model_biochemical_interface_finder_module

   \brief   Module building the Interfaces Graph of a molecular structure from biochemical annotations.

   \details It first groups all particles of each primitive partner's
   label. Then\, it looks for all binary tricolor primitive interfaces\,
   meaning that:

   \li it looks for all possible pairs of different primitive partner's labels\,

   \li it records for each such pair the bicolor and mediated contacts
   (i.e direct contacts\, and contacts mediated by mediator's
   particles).

   The particle type is defined in the traits class
   T_Space_filling_model_biochemical_interface_finder_module::Particle_traits and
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
   T_Space_filling_model_biochemical_interface_finder_module::Alpha_complex.  The
   method
   T_Space_filling_model_interface_finder_traits::get_alpha_complex
   returns a reference to the output \sbl_eql{\alpha}-complex.

   Finally\, the output Interfaces Graph has the type
   T_Space_filling_model_biochemical_interface_finder_module::Interfaces_graph :
   it is a boost graph where vertices are labeled with the
   corresponding partner's primitive label\, and edges are weighted by
   the number of contacts at the corresponding interface. The method
   T_Space_filling_model_biochemical_interface_finder_module::get_interfaces_graph
   returns a reference to the Interfaces Graph.

   \tparam ModuleTraits Traits class defining the types T_Space_filling_model_biochemical_interface_finder_module::Particle_traits\, T_Space_filling_model_biochemical_interface_finder_module::Particles_container\, T_Space_filling_model_biochemical_interface_finder_module::Get_label_identifier and T_Space_filling_model_biochemical_interface_finder_module::Alpha_complex.
   } 
  */
template <class ModuleTraits>
class T_Space_filling_model_biochemical_interface_finder_module : public SBL::Modules::Module_base
{
  //Types

public:

  typedef T_Space_filling_model_biochemical_interface_finder_module<ModuleTraits>    Self;

  typedef SBL::Modules::Module_base                                                  Base;

public:

  //! \copydoc T_Space_filling_model_interface_finder_traits::Particle_traits
  typedef typename ModuleTraits::Particle_traits                         Particle_traits;
  
  typedef typename Particle_traits::Particle_type                        Particle_type;

  //! \copydoc T_Space_filling_model_interface_finder_traits::Particles_container
  typedef typename ModuleTraits::Particles_container                     Particles_container;

  //! \copydoc T_Space_filling_model_interface_finder_traits::ESBTL_molecular_system
  typedef typename ModuleTraits::ESBTL_molecular_system                  ESBTL_molecular_system;

  //! \copydoc T_Space_filling_model_interface_finder_traits::Get_label_identifier
  typedef typename ModuleTraits::Get_label_identifier                    Get_label_identifier;

private:


  typedef SBL::CSB::T_Salt_bridges_finder<Particle_traits>                    Salt_bridges_finder;
  
  //! Type of the partner's identifier.
  typedef typename Get_label_identifier::result_type                     Identifier_type;

  enum Bond_type
    {
      COVALENT_BOND,
      SS_BOND,
      SALT_BOND,
      NONE_BOND
    };

  //! Attach the identifier of partners to the corresponding vertices in the interfaces graph.
  typedef boost::property
  <boost::vertex_name_t, Identifier_type> Vertex_properties;

  //! Attach two weights (the number of contacts and the number of connected components) to the edges of the interfaces graph.
  typedef boost::property
  <boost::edge_name_t, std::string, boost::property<boost::edge_weight_t, Bond_type> > Edge_properties;

public:

  //! Representation of the interfaces graph, where vertices are labeled with an identifier, and edges are weighted with the number of c.c and the number of contacts.
  typedef boost::adjacency_list<boost::vecS, boost::vecS,
				boost::undirectedS,
				Vertex_properties, 
				Edge_properties>                   Interfaces_graph;

private:

  //!   \cond INTERNAL_PUBLIC_METHODS

  struct Is_less_edge;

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

  //! \name Attributes
  //! @{
    
private:

  //! Input functor identifying the labels.
  Get_label_identifier  m_identifier;

  //! Input container of particles.
  Particles_container*   m_particles;

  // //! Input data structure representing the topology of the molecule.
  const ESBTL_molecular_system* m_system;

  // //! Input model number of the system to consider.
  unsigned m_model_number;

  //! Output Interfaces Graph.
  Interfaces_graph      m_graph;

  static std::string    s_bif_viewer_name;

  static bool           s_add_covalent_bonds;

  static bool           s_add_ss_bonds;

  static bool           s_add_salt_bonds;

  //! \cond INTERNAL_PUBLIC_METHODS

  //! @}
  //! \name Constructors
  //! @{
    
public:

  //! Constructs the module with default parameters, and no input / output..
  inline T_Space_filling_model_biochemical_interface_finder_module(void);

  //! Constructs the module by cloning the parameters but not the input / output.
  inline T_Space_filling_model_biochemical_interface_finder_module(const Self& other);

  //! Deletes the \sbl_eql{\alpha}-complex.
  inline ~T_Space_filling_model_biochemical_interface_finder_module(void);

  //! \endcond

  //! @}
  //! \name Input Accessors
  //! @{
    
public:

  //! Reference to the container of particles.
  inline Particles_container*& get_particles(void);

  // //! Reference to the representation of the molecule.
  inline const ESBTL_molecular_system*& get_molecular_system(void);

  // //! Reference to the representation of the molecule.
  inline unsigned& get_model_number(void);

  //! Reference to the functor labeling the particles.
  inline Get_label_identifier& get_label_identifier(void);

  //! @}
  //! \name Output Accessors
  //! @{
    
public:

  //! Const reference to the output Interfaces Graph.
  inline Interfaces_graph& get_interfaces_graph(void);

  //! Reference to the output Interfaces Graph.
  inline const Interfaces_graph& get_interfaces_graph(void)const;

  //! @}
  //! \name Mandatory Requirements
  //! @{
    
public:

  //! \copydoc SBL::Modules::Module_base::run
  inline void run(unsigned verbose, std::ostream& out);

  //! \copydoc SBL::Modules::Module_base::is_runnable
  inline bool is_runnable(void)const;

  //! \copydoc SBL::Modules::Module_base::statistics
  inline void statistics(std::ostream& out);

  //! \copydoc SBL::Modules::Module_base::clone
  inline Self* clone(void)const;

  //! \copydoc SBL::Modules::Module_base::get_name
  inline std::string get_name(void)const;

  //! @}
  //! \name Optional Requirements
  //! @{
    
public:

  //! \copydoc SBL::Modules::Module_base::add_options(void)const
  inline boost::program_options::options_description add_options(void)const;

  //! \copydoc SBL::Modules::Module_base::check_options
  inline bool check_options(std::string& message)const;

  //! \copydoc SBL::Modules::Module_base::get_output_prefix
  inline std::string get_output_prefix(void)const;

  //! \copydoc SBL::Modules::Module_base::report
  inline void report(const std::string& prefix);

  //! @}
  //! \name Internal Methods
  //! @{

private:

  template <class InputIterator, class MolecularViewer>
  inline void report_interfaces_graph(InputIterator begin, InputIterator end, MolecularViewer& viewer);

  //! Allows to write the vertices' label and the edges' weights in the dot file.
  template <class Name1, class Name2>
  T_Double_label_writer<Name1, Name2> make_double_label_writer(const Name1& name1, const Name2& name2)const;

  //! Constructs the interfaces_graph from the input range of particles, with a possible added radius to all particles, and a possible threshold on the size of the interfaces to be reported.
  template <class InputIterator>
  inline void run(InputIterator begin, InputIterator end, Interfaces_graph& graph, unsigned threshold = 0);

  //! Prints the graph on dot format into an output stream.
  inline void print(const Interfaces_graph& graph, std::ostream& out)const;

  //! @}
  
};//end class T_Space_filling_model_biochemical_interface_finder_module
  
//Implementation

//!   \cond INTERNAL_PUBLIC_METHODS

template <class ModuleTraits>
std::string T_Space_filling_model_biochemical_interface_finder_module<ModuleTraits>::s_bif_viewer_name = "none";

template <class ModuleTraits>
bool T_Space_filling_model_biochemical_interface_finder_module<ModuleTraits>::s_add_covalent_bonds = false;

template <class ModuleTraits>
bool T_Space_filling_model_biochemical_interface_finder_module<ModuleTraits>::s_add_ss_bonds = false;

template <class ModuleTraits>
bool T_Space_filling_model_biochemical_interface_finder_module<ModuleTraits>::s_add_salt_bonds = false;

//! Functor allowing to write two properties associated to a vertex or an edge into a dot file representing a graph.
template <class ModuleTraits>
template <class Name1, class Name2>
class  T_Space_filling_model_biochemical_interface_finder_module<ModuleTraits>::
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
struct T_Space_filling_model_biochemical_interface_finder_module<ModuleTraits>::Is_less_edge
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
T_Space_filling_model_biochemical_interface_finder_module<ModuleTraits>::
T_Space_filling_model_biochemical_interface_finder_module(void)
  : Base()
{
}

template <class ModuleTraits>
T_Space_filling_model_biochemical_interface_finder_module<ModuleTraits>::
T_Space_filling_model_biochemical_interface_finder_module(const Self& other)
  : Base(other)
{
}

template <class ModuleTraits>
T_Space_filling_model_biochemical_interface_finder_module<ModuleTraits>::
~T_Space_filling_model_biochemical_interface_finder_module(void)
{
}

//!   \endcond

template <class ModuleTraits>
typename T_Space_filling_model_biochemical_interface_finder_module<ModuleTraits>::Particles_container*&
T_Space_filling_model_biochemical_interface_finder_module<ModuleTraits>::
get_particles(void)
{
  return this->m_particles;
}

template <class ModuleTraits>
const typename T_Space_filling_model_biochemical_interface_finder_module<ModuleTraits>::ESBTL_molecular_system*&
T_Space_filling_model_biochemical_interface_finder_module<ModuleTraits>::
get_molecular_system(void)
{
  return this->m_system;
}

template <class ModuleTraits>
unsigned&
T_Space_filling_model_biochemical_interface_finder_module<ModuleTraits>::
get_model_number(void)
{
  return this->m_model_number;
}

template <class ModuleTraits>
typename T_Space_filling_model_biochemical_interface_finder_module<ModuleTraits>::Get_label_identifier&
T_Space_filling_model_biochemical_interface_finder_module<ModuleTraits>::
get_label_identifier(void)
{
  return this->m_identifier;
}

template <class ModuleTraits>
const typename T_Space_filling_model_biochemical_interface_finder_module<ModuleTraits>::Interfaces_graph&
T_Space_filling_model_biochemical_interface_finder_module<ModuleTraits>::
get_interfaces_graph(void)const
{
  return this->m_graph;
}

template <class ModuleTraits>
typename T_Space_filling_model_biochemical_interface_finder_module<ModuleTraits>::Interfaces_graph&
T_Space_filling_model_biochemical_interface_finder_module<ModuleTraits>::
get_interfaces_graph(void)
{
  return this->m_graph;
}

template <class ModuleTraits>
void
T_Space_filling_model_biochemical_interface_finder_module<ModuleTraits>::
run(unsigned verbose, std::ostream& out)
{
  this->m_graph.clear();

  //Step 1 : For all particles, take the identifier, make a vertex if
  //not existing, and make a map from the identifiers to the vertices.
  std::map<Identifier_type, Interfaces_graph_vertex> id_to_vertex;
  for(unsigned i = 0; i < this->m_particles->size(); i++)
    {
      Identifier_type id = this->m_identifier((*this->m_particles)[i]);
      if(id_to_vertex.find(id) != id_to_vertex.end())
	continue;
      Interfaces_graph_vertex v =  boost::add_vertex(id, this->m_graph);
      boost::put(boost::vertex_name, this->m_graph, v, id);
      id_to_vertex.insert(std::make_pair(id,v));
    }

  //Step 2 : Classify the particles by increasing residue sequence
  //number, for each chain. 
  std::map<char, std::map<int, Particle_type*> > sorted_particles;
  for(unsigned i = 0; i < this->m_particles->size(); i++)
    {
      if((*this->m_particles)[i].atom_name().compare("CA") != 0)
	continue;
      
      char chain_id = (*this->m_particles)[i].chain_identifier();
      std::map<int, Particle_type*>* chain;
      if(sorted_particles.find(chain_id) != sorted_particles.end())
	chain = &sorted_particles.find(chain_id)->second;
      else
	chain = &sorted_particles.insert(std::make_pair(chain_id, std::map<int, Particle_type*>())).first->second;

      int res_id = (*this->m_particles)[i].residue_sequence_number();
      if(chain->find(res_id) == chain->end())
	chain->insert(std::make_pair(res_id, &(*this->m_particles)[i]));
    }
  
  //Step 3 : Covalent bonds. For two successive residues in the same
  //chain, if their particle have different identifiers, make a link
  //between the corresponding vertices
  if(Self::s_add_covalent_bonds)
    {
      for(typename std::map<char, std::map<int, Particle_type*> >::const_iterator it = sorted_particles.begin(); it != sorted_particles.end(); it++)
	{
	  typename std::map<int, Particle_type*>::const_iterator jt = it->second.begin();
	  if(jt == it->second.end())
	    continue;
      
	  typename std::map<int, Particle_type*>::const_iterator kt = jt;
	  kt++;

	  for(; kt != it->second.end(); jt++,kt++)
	    {
	      Identifier_type id1 = this->m_identifier(*jt->second);
	      Identifier_type id2 = this->m_identifier(*kt->second);
	      if(id1 != id2)
		{
		  Interfaces_graph_edge e = boost::add_edge(id_to_vertex[id1], id_to_vertex[id2], this->m_graph).first;
		  boost::put(boost::edge_weight, this->m_graph, e, COVALENT_BOND);
		  boost::put(boost::edge_name, this->m_graph, e, "covalent");
		}
	    }
      
	}
    }

  if(Self::s_add_ss_bonds)
    {
      //Step 4 : For each SSBOND, take the corresponding chains and find
      //the corresponding residues. Make an edge between the two found
      //vertices if they are different.
      if(this->m_system != NULL)
	{
	  for(typename ESBTL_molecular_system::SS_bonds_const_iterator it = this->m_system->ss_bonds_begin(); it != this->m_system->ss_bonds_end(); it++)
	    {
	      Particle_type * p1 = sorted_particles.find(it->first_residue_chain())->second.find(it->first_residue_id())->second;
	      Particle_type * p2 = sorted_particles.find(it->second_residue_chain())->second.find(it->second_residue_id())->second;
	      Identifier_type id1 = this->m_identifier(*p1);
	      Identifier_type id2 = this->m_identifier(*p2);

	      if(id_to_vertex[id1] == id_to_vertex[id2])
		continue;
	      
	      Interfaces_graph_edge e = boost::add_edge(id_to_vertex[id1], id_to_vertex[id2], this->m_graph).first;
	      boost::put(boost::edge_weight, this->m_graph, e, SS_BOND);
	      boost::put(boost::edge_name, this->m_graph, e, "SS");
	    }
	
	}
    }

  if(Self::s_add_salt_bonds)
    {
      //Step 5 : For each salt bond, take the corresponding chains and
      //find the corresponding residues. Make an edge between the two
      //found vertices.
      Salt_bridges_finder finder;
      finder.add_residues(this->m_system->get_model(this->m_model_number).residues_begin(),
			  this->m_system->get_model(this->m_model_number).residues_end());
      finder.find_salt_bridges();
      const typename Salt_bridges_finder::Salt_bridges& sb = finder.get_salt_bridges();
      for(unsigned i = 0; i < sb.size(); i++)
	{
	  Particle_type * p1 = sorted_particles.find(sb[i].acidic_residue.chain)->second.find(sb[i].acidic_residue.resid)->second;
	  Particle_type * p2 = sorted_particles.find(sb[i].basic_residue.chain)->second.find(sb[i].basic_residue.resid)->second;
	  Identifier_type id1 = this->m_identifier(*p1);
	  Identifier_type id2 = this->m_identifier(*p2);

	  if(id_to_vertex[id1] == id_to_vertex[id2])
	    continue;
	      
	  Interfaces_graph_edge e = boost::add_edge(id_to_vertex[id1], id_to_vertex[id2], this->m_graph).first;
	  boost::put(boost::edge_weight, this->m_graph, e, SALT_BOND);
	  boost::put(boost::edge_name, this->m_graph, e, "salt");
	}
    }
  
}

template <class ModuleTraits>
bool
T_Space_filling_model_biochemical_interface_finder_module<ModuleTraits>::
is_runnable(void)const
{
  return this->m_particles != NULL;
}

template <class ModuleTraits>
void
T_Space_filling_model_biochemical_interface_finder_module<ModuleTraits>::
statistics(std::ostream& out)
{
  unsigned nb_ss_bonds = 0;
  unsigned nb_cov_bonds = 0;
  unsigned nb_salt_bonds = 0;
  for(Interfaces_graph_edges_iterator it = boost::edges(this->m_graph).first; it != boost::edges(this->m_graph).second; it++)
    switch(boost::get(boost::edge_weight, this->m_graph, *it))
      {
      case COVALENT_BOND : nb_cov_bonds++;break;
      case SS_BOND : nb_ss_bonds++;break;
      case SALT_BOND : nb_salt_bonds++;break;
      case NONE_BOND : break;
      }
  out << "Found " << boost::num_edges(this->m_graph) << " biochemical interfaces : "<< std::endl;
  out << "-- " << nb_cov_bonds << " covalent bonds"<< std::endl;
  out << "-- " << nb_ss_bonds << " ss bonds"<< std::endl;
  out << "-- " << nb_salt_bonds << " salt bonds"<< std::endl;

}

template <class ModuleTraits>
T_Space_filling_model_biochemical_interface_finder_module<ModuleTraits>*
T_Space_filling_model_biochemical_interface_finder_module<ModuleTraits>::
clone(void)const
{
  return new Self(*this);
}

template <class ModuleTraits>
std::string
T_Space_filling_model_biochemical_interface_finder_module<ModuleTraits>::
get_name(void)const
{
  return "Space_filling_model_biochemical_interface_finder";
}

template <class ModuleTraits>
boost::program_options::options_description
T_Space_filling_model_biochemical_interface_finder_module<ModuleTraits>::
add_options(void)const
{
  boost::program_options::options_description options("Binary Interfaces Finder");
  options.add_options()
    ("covalent-bonds",
     boost::program_options::bool_switch(&Self::s_add_covalent_bonds)->implicit_value(true)->default_value(false), "Add covalent bonds between vertices")
    ("ss-bonds",
     boost::program_options::bool_switch(&Self::s_add_ss_bonds)->implicit_value(true)->default_value(false), "Add SS bonds between vertices")
    ("salt-bonds",
     boost::program_options::bool_switch(&Self::s_add_salt_bonds)->implicit_value(true)->default_value(false), "Add salt bonds between vertices")
    ("bbif-viewer",
     boost::program_options::value<std::string>(&Self::s_bif_viewer_name)->default_value("none"), "Viewer for the binary interfaces graph (vmd or pymol or none)");
  return options;
}

template <class ModuleTraits>
bool
T_Space_filling_model_biochemical_interface_finder_module<ModuleTraits>::
check_options(std::string& message)const
{
  if(Self::s_bif_viewer_name.compare("vmd") != 0 && Self::s_bif_viewer_name.compare("pymol") != 0 && Self::s_bif_viewer_name.compare("none") != 0)
    {
      message = "Error: molecular viewer should be vmd or pymol or none !";
      return false;
    }
  return Base::check_options(message);
}

template <class ModuleTraits>
std::string
T_Space_filling_model_biochemical_interface_finder_module<ModuleTraits>::
get_output_prefix(void)const
{
  std::string prefix = "";
  return prefix;
}

template <class ModuleTraits>
template <class InputIterator, class MolecularViewer>
void
T_Space_filling_model_biochemical_interface_finder_module<ModuleTraits>::
report_interfaces_graph(InputIterator begin, InputIterator end, MolecularViewer& viewer)
{
  // //Compute centroid of all atoms for a given label
  // std::map<Identifier_type, std::pair<typename CGAL::Cartesian<FT>::Point_3, unsigned> > identifier_to_centroid;
  // for(InputIterator it = begin; it != end; it++)
  //   {
  //     typename std::map<Identifier_type, std::pair<typename CGAL::Cartesian<FT>::Point_3, unsigned> >::iterator
  // 	find = identifier_to_centroid.find(this->m_identifier(*it));
  //     if(find == identifier_to_centroid.end())
  // 	find = identifier_to_centroid.insert(std::make_pair(this->m_identifier(*it),
  // 							    std::make_pair(typename CGAL::Cartesian<FT>::Point_3((*it).x(), (*it).y(), (*it).z()),
  // 									   1))).first;
  //     else
  // 	{
  // 	  find->second.first = typename CGAL::Cartesian<FT>::Point_3(find->second.first.x() + (*it).x(), 
  // 								     find->second.first.y() + (*it).y(),
  // 								     find->second.first.z() + (*it).z());
  // 	  find->second.second++;
  // 	}
  //   }
  
  // std::list<std::pair<std::string, typename CGAL::Cartesian<FT>::Point_3> > centroids;
  // for(typename std::map<Identifier_type, std::pair<typename CGAL::Cartesian<FT>::Point_3, unsigned> >::iterator
  // 	it = identifier_to_centroid.begin(); it != identifier_to_centroid.end(); it++)
  //   {
  //     (*it).second.first = typename CGAL::Cartesian<FT>::Point_3((*it).second.first.x() / (*it).second.second,
  // 								 (*it).second.first.y() / (*it).second.second,
  // 								 (*it).second.first.z() / (*it).second.second);
  //     std::ostringstream oss;
  //     oss << (*it).first;
  //     centroids.push_back(std::make_pair(oss.str(), (*it).second.first));
  //   }
  

  // //For each interface, draw an edge linking the centroids
  // std::list<std::pair<typename CGAL::Cartesian<FT>::Point_3, typename CGAL::Cartesian<FT>::Point_3> > interfaces;
  // std::list<std::pair<std::string, typename CGAL::Cartesian<FT>::Point_3> > interfaces_info;
  // for(Interfaces_graph_edges_iterator it = boost::edges(this->m_graph).first; it != boost::edges(this->m_graph).second; it++)
  //   {
  //     interfaces.push_back(std::make_pair(identifier_to_centroid[boost::get(boost::vertex_name, this->m_graph, boost::source(*it, this->m_graph))].first,
  // 					  identifier_to_centroid[boost::get(boost::vertex_name, this->m_graph, boost::target(*it, this->m_graph))].first));
  //     std::ostringstream oss;
  //     oss << "(" << boost::get(boost::edge_weight, this->m_graph, *it) << ", " << boost::get(boost::edge_weight2, this->m_graph, *it) << ")";
  //     interfaces_info.push_back(std::make_pair(oss.str(),
  // 					       typename CGAL::Cartesian<FT>::Point_3((interfaces.back().first.x() + interfaces.back().second.x())/2,
  // 										     (interfaces.back().first.y() + interfaces.back().second.y())/2,
  // 										     (interfaces.back().first.z() + interfaces.back().second.z())/2)
  // 					       )
  // 				);
  //   }
  
  // //Draw the centroids
  // viewer.set_graphics_color("blue");
  // viewer << std::make_pair("Identifiers", std::make_pair(centroids.begin(), centroids.end()));
      
  // //Draw the interfaces
  // viewer.set_graphics_color("red");
  // viewer << std::make_pair("Interfaces", std::make_pair(interfaces.begin(), interfaces.end()));
  // viewer.finalize_molecule();

  // //Draw interfaces info
  // viewer.set_graphics_color("blue");
  // viewer << std::make_pair("Interfaces Info", std::make_pair(interfaces_info.begin(), interfaces_info.end()));
  // viewer.finalize_molecule();
}

template <class ModuleTraits>
void
T_Space_filling_model_biochemical_interface_finder_module<ModuleTraits>::
report(const std::string& prefix)
{
  std::ofstream out((prefix + "_biochemical_interfaces_graph.dot").c_str());
  boost::write_graphviz(out, this->m_graph, 
			boost::make_label_writer(boost::get(boost::vertex_name, this->m_graph)),
			boost::make_label_writer(boost::get(boost::edge_name, this->m_graph)));
  out.close();

  std::ofstream out_xml((prefix + "_interfaces_graph.xml").c_str());
  boost::archive::xml_oarchive* xml = new boost::archive::xml_oarchive(out_xml);
  *xml  << boost::serialization::make_nvp("interfaces_graph", this->m_graph);
  delete xml;
  out_xml.close();

  if(Self::s_bif_viewer_name.compare("vmd") == 0)
    {
      std::ofstream* vmd_out = new std::ofstream((prefix + "_interfaces_graph.vmd").c_str());
      SBL::IO::VMD_viewer* vmd_viewer = new SBL::IO::VMD_viewer(*vmd_out);
      vmd_viewer->set_cloning(true);
      this->report_interfaces_graph(this->m_particles->begin(), this->m_particles->end(), *vmd_viewer);
      delete vmd_viewer;
      delete vmd_out;
    }
  else if(Self::s_bif_viewer_name.compare("pymol") == 0)
    {
      std::ofstream* pymol_out = new std::ofstream((prefix + "_interfaces_graph.py").c_str());
      SBL::IO::PyMOL_viewer* pymol_viewer = new SBL::IO::PyMOL_viewer(*pymol_out);
      this->report_interfaces_graph(this->m_particles->begin(), this->m_particles->end(), *pymol_viewer);
      delete pymol_viewer;
      delete pymol_out;

    }
}

template <class ModuleTraits>
void
T_Space_filling_model_biochemical_interface_finder_module<ModuleTraits>::
print(const Interfaces_graph& graph, std::ostream& out)const
{
  boost::write_graphviz(out, graph, 
			boost::make_label_writer(boost::get(boost::vertex_name, graph)),
			boost::make_label_writer(boost::get(boost::edge_name, graph)));
}

#endif
