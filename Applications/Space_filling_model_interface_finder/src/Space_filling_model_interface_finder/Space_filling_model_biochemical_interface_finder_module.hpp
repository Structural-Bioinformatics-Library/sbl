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

#ifndef _SBL_CSB_DISULFIDE_BONDS_FINDER_HPP_
#include <SBL/CSB/Disulfide_bonds_finder.hpp>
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

  typedef SBL::CSB::T_Salt_bridges_finder<Particle_traits>               Salt_bridges_finder;

  typedef SBL::CSB::T_Disulfide_bonds_finder<Particle_traits>            Disulfide_bonds_finder;
  
  //! Type of the partner's identifier.
  typedef typename Get_label_identifier::result_type                     Identifier_type;

  enum Bond_type
    {
      COVALENT_BOND,
      MISSING_BOND,
      SS_BOND,
      SALT_BRIDGE,
      NONE_BOND
    };

  enum Vertex_type
    {
      SUBDOMAIN_TYPE,
      GAP_TYPE,
      NONE_TYPE
    };

  struct Vertex_rep
  {
    std::string name;
    Vertex_type type;
    
    friend std::ostream& operator<<(std::ostream& out, const Vertex_rep& vr)
    {
      out << vr.name;
      return out;
    }
    
    friend class boost::serialization::access;
    template <class Archive>
    void serialize(Archive& ar, long unsigned int version)
    {
      ar & boost::serialization::make_nvp("name", this->name);
    }
  };


  struct Bond_rep
  {
    std::string name;
    char        chain_id_1;
    int         res_id_1;
    char        chain_id_2;
    int         res_id_2;
    
    friend std::ostream& operator<<(std::ostream& out, const Bond_rep& br)
    {
      out << br.name;
      return out;
    }
    
    friend class boost::serialization::access;
    template <class Archive>
    void serialize(Archive& ar, long unsigned int version)
    {
      ar & boost::serialization::make_nvp("name", this->name);
      ar & boost::serialization::make_nvp("chain_id_1",this->chain_id_1);
      ar & boost::serialization::make_nvp("res_id_1",this->res_id_1);
      ar & boost::serialization::make_nvp("chain_id_2",this->chain_id_2);
      ar & boost::serialization::make_nvp("res_id_2",this->res_id_2);
    }
  };

  struct Bond_rep_set
  {
    std::list<Bond_rep> bonds;
    
    friend std::ostream& operator<<(std::ostream& out, const Bond_rep_set& br)
    {
      out << br.bonds.size() << br.bonds.front();
      return out;
    }
    
    friend class boost::serialization::access;
    template <class Archive>
    void serialize(Archive& ar, long unsigned int version)
    {
      ar & boost::serialization::make_nvp("bonds", this->bonds);
    }
  };

  //! Attach the identifier of partners to the corresponding vertices in the interfaces graph.
  typedef boost::property
  <boost::vertex_index_t, int, boost::property<boost::vertex_name_t, Vertex_rep, boost::property<boost::vertex_index1_t, int, boost::property<boost::vertex_index2_t, int> > > > Vertex_properties;

  //! Attach two weights (the number of contacts and the number of connected components) to the edges of the interfaces graph.
  typedef boost::property
  <boost::edge_name_t, Bond_rep_set, boost::property<boost::edge_weight_t, Bond_type> > Edge_properties;

public:

  //! Representation of the interfaces graph, where vertices are labeled with an identifier, and edges are weighted with the number of c.c and the number of contacts.
  typedef boost::adjacency_list<boost::listS, boost::listS,
				boost::undirectedS,
				Vertex_properties, 
				Edge_properties>                   Interfaces_graph;

private:

  class Vertex_label_writer;

  class Edge_label_writer;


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

  //! Iterator over all the incdient edges of the Interfaces Graph.
  typedef typename boost::graph_traits<Interfaces_graph>::
  out_edge_iterator                                                   Interfaces_graph_out_edges_iterator; 


  typedef std::map<Identifier_type, unsigned>                     Id_to_nb_bonds_map;

  typedef std::map<int, Particle_type*>                           Resid_to_particle_map;
  
  typedef typename Resid_to_particle_map::iterator                Resid_to_particle_map_iterator;
  
  typedef std::map<char,  Resid_to_particle_map>                  Resid_to_particle_by_chain_map;
  
  typedef typename Resid_to_particle_by_chain_map::iterator             Resid_to_particle_by_chain_map_iterator;

  typedef std::map<int, std::string>                              Resid_to_id_map;
  
  typedef std::map<char,  Resid_to_id_map>                        Resid_to_id_by_chain_map;

  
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
  
  std::set<Identifier_type> m_forbidden_ids;

  unsigned              m_nb_total_covalent_bonds;

  unsigned              m_nb_total_ss_bonds;

  unsigned              m_nb_total_salt_bridges;

  static std::string    s_bif_viewer_name;

  static bool           s_internal;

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
  
  //Returns the first interval of missing residues, if any. Otherwise, returns a pair of zero.
  inline std::pair<int, int> get_first_missing_interval(Resid_to_particle_map& resid_to_particles)const;

  //Complete missing resids in the map.
  inline void complete_missing_resids(Resid_to_particle_map& resid_to_particles)const;

  //Sort all particles by increasing resid. If there are missing
  //residues, they are completed with NULL particles.
  template <class InputIterator>
  inline void sort_particles_by_resid(InputIterator begin, InputIterator end, Resid_to_particle_by_chain_map& sorted_particles)const;

  template <class InputIterator>
  inline void count_connexions_between_ids(InputIterator begin, InputIterator end, Id_to_nb_bonds_map& id_by_covalent_bonds)const;

  template <class InputIterator>
  inline void make_resid_by_id(InputIterator begin, InputIterator end, Id_to_nb_bonds_map& id_by_covalent_bonds, Resid_to_id_map& resid_to_id)const;
  
  template <class InputIterator, class MolecularViewer>
  inline void report_interfaces_graph(InputIterator begin, InputIterator end, MolecularViewer& viewer);

  //! Prints the graph on dot format into an output stream.
  inline void print(const Interfaces_graph& graph, std::ostream& out)const;

  //! @}
  
};//end class T_Space_filling_model_biochemical_interface_finder_module
  
//Implementation

//! Functor allowing to write two properties associated to a vertex into a dot file representing a graph.
template <class ModuleTraits>
class  T_Space_filling_model_biochemical_interface_finder_module<ModuleTraits>::
  Vertex_label_writer
{
  //Type

public:

  typedef Vertex_label_writer Self;

  //! \name Attributes
  //! @{

private:

  Interfaces_graph* m_graph;

  //! @}
  //! \name Constructors
  //! @{

public:

  inline Vertex_label_writer(Interfaces_graph* graph)
    : m_graph(graph)
  {
  }

  //! @}
  //! \name Functors
  //! @{

public:
    
  //! Write in the otuput stream the two properties associated to one graph item.
  template <class Vertex>
  inline void operator()(std::ostream& out, const Vertex& v)const 
  {
    out << "[label=\"" << boost::get(boost::vertex_name, *this->m_graph, v) << ", " << boost::get(boost::vertex_index1, *this->m_graph, v) - boost::get(boost::vertex_index2, *this->m_graph, v) << " / " << (boost::get(boost::vertex_index1, *this->m_graph, v)) << "\"]";
  }

  //! @}

};//end class  Vertex_label_writer

//! Functor allowing to write two properties associated to a vertex or an edge into a dot file representing a graph.
template <class ModuleTraits>
class  T_Space_filling_model_biochemical_interface_finder_module<ModuleTraits>::
  Edge_label_writer
{
  //Type

public:

  typedef Edge_label_writer Self;

  //! \name Attributes
  //! @{

private:

  Interfaces_graph* m_graph;

  //! @}
  //! \name Constructors
  //! @{

public:

  inline Edge_label_writer(Interfaces_graph* graph)
    : m_graph(graph)
  {
  }

  //! @}
  //! \name Functors
  //! @{

public:
    
  //! Write in the otuput stream the two properties associated to one graph item.
  template <class Edge>
  inline void operator()(std::ostream& out, const Edge& e)const 
  {
    if(boost::get(boost::edge_weight, *this->m_graph, e) == COVALENT_BOND || boost::get(boost::edge_weight, *this->m_graph, e) == MISSING_BOND)
      {
	int res1 = boost::get(boost::edge_name, *this->m_graph, e).bonds.front().res_id_1;
	int res2 = boost::get(boost::edge_name, *this->m_graph, e).bonds.front().res_id_2;
	if(res1 + 2 <= res2)
	  out << "[label=\"" << boost::get(boost::edge_name, *this->m_graph, e).bonds.front().res_id_1 + 1 << "-" <<boost::get(boost::edge_name, *this->m_graph, e).bonds.front().res_id_2 - 1 << "\", style=\"dashed\"]";
	else
	  out << "[label=\"\", style=\"dashed\"]";
	  
      }
    else
      out << "[label=\"(" << boost::get(boost::edge_name, *this->m_graph, e) << ")\"]";
  }

  //! @}

};//end class  Edge_label_writer

//!   \cond INTERNAL_PUBLIC_METHODS

template <class ModuleTraits>
std::string T_Space_filling_model_biochemical_interface_finder_module<ModuleTraits>::s_bif_viewer_name = "none";

template <class ModuleTraits>
bool T_Space_filling_model_biochemical_interface_finder_module<ModuleTraits>::s_internal = false;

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
  this->m_forbidden_ids.clear();
  this->m_nb_total_covalent_bonds = 0;
  this->m_nb_total_ss_bonds = 0;
  this->m_nb_total_salt_bridges = 0;

  //Step 1 : Classify the particles by increasing residue sequence
  //number, for each chain. If there are missing residues, chains are
  //completed.
  Resid_to_particle_by_chain_map sorted_particles;
  this->sort_particles_by_resid(this->m_particles->begin(),
				this->m_particles->end(),
				sorted_particles);

  //Step 2 : For each identifier, counts the number of connexions with
  //other identifiers. 
  Id_to_nb_bonds_map id_by_covalent_bonds;
  for(Resid_to_particle_by_chain_map_iterator it = sorted_particles.begin(); it != sorted_particles.end(); it++)
    this->count_connexions_between_ids(it->second.begin(), it->second.end(), id_by_covalent_bonds);

  //Step 3 : Creates the identifier map for each residue. If an
  //identifier has more than 2 connexions, it has to be split into
  //pieces in between different specified subdomains.
  Resid_to_id_by_chain_map resid_to_id;
  for(Resid_to_particle_by_chain_map_iterator it = sorted_particles.begin(); it != sorted_particles.end(); it++)
    {
      Resid_to_id_map map;
      this->make_resid_by_id(it->second.begin(), it->second.end(), id_by_covalent_bonds, map);
      resid_to_id.insert(std::make_pair(it->first, map));
    }
  
  //Step 4 : For all residues, take the identifier, make a vertex if
  //not existing, and make a map from the identifiers to the
  //vertices. Then, make the linear covalent bonds between successive
  //subdomains.
  std::map<std::string, Interfaces_graph_vertex> id_to_vertex;
  for(typename Resid_to_id_by_chain_map::const_iterator it = resid_to_id.begin(); it != resid_to_id.end(); it++)
    {
      bool is_first = true;
      Interfaces_graph_vertex last_v;
      for(typename Resid_to_id_map::const_iterator jt = it->second.begin(); jt != it->second.end(); jt++)
	if(id_to_vertex.find(jt->second) != id_to_vertex.end())
	  {
	    Interfaces_graph_vertex v = id_to_vertex[jt->second];
	    boost::get(boost::vertex_index1, this->m_graph, v)++;
	    
	    //If the resid is missing, add a missing residue.
	    if(sorted_particles.find(it->first)->second.find(jt->first)->second == NULL)
	      boost::get(boost::vertex_index2, this->m_graph, v)++;
	    //If it is not missing, compare original and new id to see if it is a gap or not
	    else
	      if(boost::get(boost::vertex_name, this->m_graph, v).type == NONE_TYPE)
		{
		  if(jt->second != this->m_identifier(*sorted_particles.find(it->first)->second.find(jt->first)->second))
		    boost::get(boost::vertex_name, this->m_graph, v).type = GAP_TYPE;
		  else
		    boost::get(boost::vertex_name, this->m_graph, v).type = SUBDOMAIN_TYPE;
		}
	  }
	else
	  {
	    Interfaces_graph_vertex v =  boost::add_vertex(this->m_graph);
	    boost::put(boost::vertex_index, this->m_graph, v, boost::num_vertices(this->m_graph)-1);
	    boost::get(boost::vertex_name, this->m_graph, v).name = jt->second;
	    boost::get(boost::vertex_name, this->m_graph, v).type = NONE_TYPE;
	    //number of residues
	    boost::put(boost::vertex_index1, this->m_graph, v, 1);
	    //number of missing residues
	    boost::put(boost::vertex_index2, this->m_graph, v, 0);
	    //If the resid is missing, add a missing residue.
	    if(sorted_particles.find(it->first)->second.find(jt->first)->second == NULL)
	      boost::get(boost::vertex_index2, this->m_graph, v)++;
	    //If it is not missing, compare original and new id to see if it is a gap or not
	    else
	      if(jt->second != this->m_identifier(*sorted_particles.find(it->first)->second.find(jt->first)->second))
		boost::get(boost::vertex_name, this->m_graph, v).type = GAP_TYPE;
	    else
		boost::get(boost::vertex_name, this->m_graph, v).type = SUBDOMAIN_TYPE;
		
	    id_to_vertex.insert(std::make_pair(jt->second,v));
	    
	    if(is_first)
	      {
		is_first = false;
		last_v = v;
	      }
	    else
	      {
		Interfaces_graph_edge e = boost::add_edge(last_v, v, this->m_graph).first;
		//If one of the resid is missing, add a missing bond
		//loop, or increments it.
		if(sorted_particles.find(it->first)->second.find(jt->first)->second == NULL ||
		   sorted_particles.find(it->first)->second.find(jt->first-1)->second == NULL)
		  {
		    boost::put(boost::edge_weight, this->m_graph, e, MISSING_BOND);
		    Bond_rep rep;
		    rep.name = "M";
		    rep.chain_id_1 = it->first;
		    rep.res_id_1 = jt->first-1;
		    rep.chain_id_2 = it->first;
		    rep.res_id_2 = jt->first;
		    boost::get(boost::edge_name, this->m_graph, e).bonds.push_back(rep);
		  }
		else
		  {
		    boost::put(boost::edge_weight, this->m_graph, e, COVALENT_BOND);
		    Bond_rep rep;
		    rep.name = "C";
		    rep.chain_id_1 = it->first;
		    rep.res_id_1 = jt->first-1;
		    rep.chain_id_2 = it->first;
		    rep.res_id_2 = jt->first;
		    boost::get(boost::edge_name, this->m_graph, e).bonds.push_back(rep);
		  }
		last_v = v;
		this->m_nb_total_covalent_bonds++;
	      }
	  }

    }

  //Step 5 : For each SSBOND, take the corresponding chains and find
  //the corresponding residues. Make an edge between the two found
  //vertices if they are different.
  Disulfide_bonds_finder ss_finder;
  ss_finder.add_residues(this->m_system->get_model(this->m_model_number).residues_begin(),
			 this->m_system->get_model(this->m_model_number).residues_end());
  ss_finder.find_disulfide_bonds();
  const typename Disulfide_bonds_finder::Disulfide_bonds& ss = ss_finder.get_disulfide_bonds();
  for(unsigned i = 0; i < ss.size(); i++)
    {
      this->m_nb_total_ss_bonds++;
      Identifier_type id1 = resid_to_id.find(ss[i].cys_one.chain)->second.find(ss[i].cys_one.resid)->second;
      Identifier_type id2 = resid_to_id.find(ss[i].cys_two.chain)->second.find(ss[i].cys_two.resid)->second;
	  
      if(!(Self::s_internal || id_to_vertex[id1] != id_to_vertex[id2]))
	continue;
	      
      Interfaces_graph_edge e;
      bool found = false;
      for(Interfaces_graph_out_edges_iterator jt = boost::out_edges(id_to_vertex[id1], this->m_graph).first; jt != boost::out_edges(id_to_vertex[id1], this->m_graph).second; jt++)
	if(id_to_vertex[id2] == boost::target(*jt, this->m_graph) && boost::get(boost::edge_weight, this->m_graph, *jt) == SS_BOND)
	  {
	    e = *jt;
	    found = true;
	    break;
	  }
      if(!found)
	{
	  e = boost::add_edge(id_to_vertex[id1], id_to_vertex[id2], this->m_graph).first;
	  boost::put(boost::edge_weight, this->m_graph, e, SS_BOND);
	}
      Bond_rep rep;
      rep.name = "S-S";
      rep.chain_id_1 = ss[i].cys_one.chain;
      rep.res_id_1 = ss[i].cys_one.resid;
      rep.chain_id_2 = ss[i].cys_two.chain;
      rep.res_id_2 = ss[i].cys_two.resid;
      boost::get(boost::edge_name, this->m_graph, e).bonds.push_back(rep);
    }
  
  //Step 6 : For each salt bridge, take the corresponding chains and
  //find the corresponding residues. Make an edge between the two
  //found vertices.
  Salt_bridges_finder finder;
  finder.add_residues(this->m_system->get_model(this->m_model_number).residues_begin(),
		      this->m_system->get_model(this->m_model_number).residues_end());
  finder.find_salt_bridges();
  const typename Salt_bridges_finder::Salt_bridges& sb = finder.get_salt_bridges();
  for(unsigned i = 0; i < sb.size(); i++)
    {
      this->m_nb_total_salt_bridges++;
      Identifier_type id1 = resid_to_id.find(sb[i].acidic_residue.chain)->second.find(sb[i].acidic_residue.resid)->second;
      Identifier_type id2 = resid_to_id.find(sb[i].basic_residue.chain)->second.find(sb[i].basic_residue.resid)->second;

      if(!(Self::s_internal || id_to_vertex[id1] != id_to_vertex[id2]))
	continue;
	      
      Interfaces_graph_edge e;
      bool found = false;
      for(Interfaces_graph_out_edges_iterator jt = boost::out_edges(id_to_vertex[id1], this->m_graph).first; jt != boost::out_edges(id_to_vertex[id1], this->m_graph).second; jt++)
	if(id_to_vertex[id2] == boost::target(*jt, this->m_graph) && boost::get(boost::edge_weight, this->m_graph, *jt) == SALT_BRIDGE)
	  {
	    e = *jt;
	    found = true;
	    break;
	  }
      if(!found)
	{
	  e = boost::add_edge(id_to_vertex[id1], id_to_vertex[id2], this->m_graph).first;
	  boost::put(boost::edge_weight, this->m_graph, e, SALT_BRIDGE);
	}
      Bond_rep rep;
      rep.name = "S-B";
      rep.chain_id_1 = sb[i].acidic_residue.chain;
      rep.res_id_1 = sb[i].acidic_residue.resid;
      rep.chain_id_2 = sb[i].basic_residue.chain;
      rep.res_id_2 = sb[i].basic_residue.resid;
      boost::get(boost::edge_name, this->m_graph, e).bonds.push_back(rep);
    }  
  
  //Step 7 : For each gap, if it has no S-S or S-B, remove it from the
  //graph (except for NTER and CTER ???).
  Interfaces_graph_vertices_iterator it = boost::vertices(this->m_graph).first;
  while(it != boost::vertices(this->m_graph).second)
    {
      if(boost::get(boost::vertex_name, this->m_graph, *it).type == GAP_TYPE)
	{
	  unsigned nb_cov= 0;
	  for(Interfaces_graph_out_edges_iterator jt = boost::out_edges(*it, this->m_graph).first;  jt != boost::out_edges(*it, this->m_graph).second; jt++)
	    if(boost::get(boost::edge_weight, this->m_graph, *jt) == COVALENT_BOND ||
	       boost::get(boost::edge_weight, this->m_graph, *jt) == MISSING_BOND )
	      nb_cov++;

	  unsigned nb_tot = boost::degree(*it, this->m_graph);

	  //Remove this vertex if it has exactly two incident subdomains
	  //and no other edge
	  if(nb_tot == nb_cov && nb_cov == 2)
	    {
	      Interfaces_graph_out_edges_iterator jt = boost::out_edges(*it, this->m_graph).first;
	      Interfaces_graph_vertex u = boost::target(*jt, this->m_graph);
	      Bond_rep& rep_u = boost::get(boost::edge_name, this->m_graph, *jt).bonds.front();
	      jt++;
	      Interfaces_graph_vertex v = boost::target(*jt, this->m_graph);
	      Bond_rep& rep_v = boost::get(boost::edge_name, this->m_graph, *jt).bonds.front();

	      boost::clear_vertex(*it, this->m_graph);
	      boost::remove_vertex(*it, this->m_graph);
	      Interfaces_graph_edge e = boost::add_edge(u, v, this->m_graph).first;
	      boost::put(boost::edge_weight, this->m_graph, e, MISSING_BOND);
	      Bond_rep rep;
	      rep.name = "M";
	      rep.chain_id_1 = rep_u.chain_id_1;
	      rep.res_id_1 = std::min(rep_u.res_id_1, rep_v.res_id_1);
	      rep.chain_id_2 = rep_u.chain_id_2;
	      rep.res_id_2 = std::max(rep_u.res_id_2, rep_v.res_id_2);
	      boost::get(boost::edge_name, this->m_graph, e).bonds.push_back(rep);
	      it = boost::vertices(this->m_graph).first;
	    }
	  else
	    it++;
	}
      else
	it++;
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
  unsigned nb_missing_bonds = 0;
  unsigned nb_salt_bridges = 0;
  for(Interfaces_graph_edges_iterator it = boost::edges(this->m_graph).first; it != boost::edges(this->m_graph).second; it++)
    switch(boost::get(boost::edge_weight, this->m_graph, *it))
      {
      case COVALENT_BOND : nb_cov_bonds+=boost::get(boost::edge_name, this->m_graph, *it).bonds.size();break;
      case SS_BOND : nb_ss_bonds+=boost::get(boost::edge_name, this->m_graph, *it).bonds.size();break;
      case SALT_BRIDGE : nb_salt_bridges+=boost::get(boost::edge_name, this->m_graph, *it).bonds.size();break;
      case MISSING_BOND :nb_missing_bonds+=boost::get(boost::edge_name, this->m_graph, *it).bonds.size(); break;
      case NONE_BOND : break;
      }
  out << "Found " << boost::num_edges(this->m_graph) << " biochemical interfaces : "<< std::endl;
  out << "-- " << nb_cov_bonds << " / " << this->m_nb_total_covalent_bonds << " covalent bonds (by pairs of residues)"<< std::endl;
  out << "-- " << nb_missing_bonds << " / " << this->m_nb_total_covalent_bonds << " missing covalent bonds (by pairs of residues)"<< std::endl;
  out << "-- " << nb_ss_bonds << " / " << this->m_nb_total_ss_bonds << " ss bonds"<< std::endl;
  out << "-- " << nb_salt_bridges << " / " << this->m_nb_total_salt_bridges << " salt bridges"<< std::endl;
  if(!this->m_forbidden_ids.empty())
    {
      out << "The following labels have been skipped : ";
      for(typename std::set<Identifier_type>::const_iterator it = this->m_forbidden_ids.begin(); it != this->m_forbidden_ids.end(); it++)
	out << *it << " ";
      out << std::endl;
    }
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
  boost::program_options::options_description options("Biochemichal Interfaces Finder");
  options.add_options()
    ("salt-distance",
     boost::program_options::value<double>(&Salt_bridges_finder::s_threshold)->default_value(4), "Distance threshold for salt bridges -- default 4 A.")
    ("salt-use-center-of-mass",
     boost::program_options::bool_switch(&Salt_bridges_finder::s_use_center_of_mass),
     "Use the center of mass for distance calculations.")
    ("internal",
     boost::program_options::bool_switch(&Self::s_internal)->implicit_value(true)->default_value(false), "Add also SS bonds and salt bridges within a vertex")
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
  if(Salt_bridges_finder::s_threshold != 4)
    {
      std::ostringstream oss;
      oss << Salt_bridges_finder::s_threshold;
      std::string v = oss.str();
      std::size_t i = v.find_first_of('.');
      if(i != std::string::npos)
	v = v.replace(i, 1, "dot");
      prefix += "_salt_distance_" + v + "_";
    }
  if(Salt_bridges_finder::s_use_center_of_mass)
    prefix += "_use_center_of_mass_";
  if(Self::s_internal)
    prefix += "_internal_";
  return prefix;
}

template <class ModuleTraits>
template <class InputIterator>
void
T_Space_filling_model_biochemical_interface_finder_module<ModuleTraits>::
count_connexions_between_ids(InputIterator begin, InputIterator end, Id_to_nb_bonds_map& id_by_covalent_bonds)const
{  
  if(begin == end)
    return;

  //Initialize the number of covalentbonds to 0 for all identifiers.
  for(InputIterator it = begin; it != end; it++)
    if(it->second != NULL)
      id_by_covalent_bonds[this->m_identifier(*it->second)] = 0;

  //Find the two first non missing residues
  InputIterator it = begin;
  while(it->second == NULL)
    it++;
  InputIterator next = it;
  if(next != end)
    do
      {
	next++;
      }
    while(next != end && next->second == NULL);

  //For each two consecutive non missing residues, if they are
  //different, count the connexion.
  while(next != end)
    {
      Identifier_type id1 = this->m_identifier(*it->second);
      Identifier_type id2 = this->m_identifier(*next->second);
	  
      if(id1 != id2)
	{
	  id_by_covalent_bonds[id1]++;
	  id_by_covalent_bonds[id2]++;
	}

      do
	{
	  it++;
	}
      while(it != end && it->second == NULL);

      next = it;
      if(next != end)
	do
	  {
	    next++;
	  }
	while(next != end && next->second == NULL);
    }
}

template <class ModuleTraits>
template <class InputIterator>
void
T_Space_filling_model_biochemical_interface_finder_module<ModuleTraits>::
make_resid_by_id(InputIterator begin, InputIterator end, Id_to_nb_bonds_map& id_by_covalent_bonds, Resid_to_id_map& resid_to_id)const
{
  //First, insert known ids with at most 2 connexions.
  for(InputIterator it = begin; it != end; it++)
    {
      if(it->second == NULL)
	continue;
      Identifier_type id = this->m_identifier(*it->second);
      unsigned n = id_by_covalent_bonds[id];
      if(n <= 2)
	resid_to_id.insert(std::make_pair(it->first, id));    
    }
  
  //Second, insert known ids with more than 2 connexions.

  //Find the first and last residues that has been recorded
  int first_resid = resid_to_id.begin()->first;
  int last_resid = resid_to_id.rbegin()->first;
  
  for(InputIterator it = begin; it != end; it++)
    {
      if(it->second == NULL)
	continue;
      
      Identifier_type id = this->m_identifier(*it->second);
      unsigned n = id_by_covalent_bonds[id];
      if(n > 2)
	{
	  //If the first residue with more than 2 connexions is before
	  //the first residue with at most 2 connexions, insert it as
	  //NTER
	  if(it->first < first_resid)
	    {
	      std::string new_id = id + "-NTER";
	      resid_to_id.insert(std::make_pair(it->first, new_id));
	    }
	  
	  //If the last residue with more than 2 connexions is after
	  //the last residue with at most 2 connexions, insert it as
	  //CTER
	  else if(it->first > last_resid)
	    {
	      std::string new_id = id + "-CTER";
	      resid_to_id.insert(std::make_pair(it->first, new_id));
	    }
	  
	  //Otherwise, find the ids before and after this residue, and
	  //make the new id as a composition of those
	  else
	    {
	      InputIterator last_it = it;
	      while(last_it != begin && (last_it->second == NULL || id_by_covalent_bonds[this->m_identifier(*last_it->second)] >2))
		{
		  last_it--;
		}
	      InputIterator next_it = it;
	      while(next_it != end && (next_it->second == NULL || id_by_covalent_bonds[this->m_identifier(*next_it->second)] >2))
		{
		  next_it++;
		}
	      assert(last_it != begin && next_it != end);
	      std::string new_id = this->m_identifier(*last_it->second) + "-" + this->m_identifier(*next_it->second);
	      resid_to_id.insert(std::make_pair(it->first, new_id));
	    }
	}
    }

  //Third, insert unknown residues with the last known residue, if any
  //(with the next known otherwise).
  std::string id = resid_to_id.begin()->second;
  for(InputIterator it = begin; it != end; it++)
    {
      if(it->second != NULL)
	id = resid_to_id[it->first];
      else
	resid_to_id.insert(std::make_pair(it->first, id));   
    }
}

template <class ModuleTraits>
std::pair<int, int>
T_Space_filling_model_biochemical_interface_finder_module<ModuleTraits>::
get_first_missing_interval(Resid_to_particle_map& resid_to_particles)const
{
  assert(!resid_to_particles.empty());
  
  Resid_to_particle_map_iterator it = resid_to_particles.begin();
  int end = it->first;
  if(1 < end)
    return std::make_pair(1, end);

  Resid_to_particle_map_iterator next = it;
  next++;

  while(next != resid_to_particles.end())
    {
      int begin = it->first;
      end = next->first;
      if(begin + 1 < end)
	return std::make_pair(begin+1, end);
      it++;
      next++;
    }
  return std::make_pair(0, 0);
}

template <class ModuleTraits>
void
T_Space_filling_model_biochemical_interface_finder_module<ModuleTraits>::
complete_missing_resids(Resid_to_particle_map& resid_to_particles)const
{
  std::pair<int, int> missing_resids(0, 0);
  do
    {
      missing_resids = this->get_first_missing_interval(resid_to_particles);
      for(int i = missing_resids.first; i < missing_resids.second; i++)
	resid_to_particles[i] = NULL;
    }
  while(missing_resids.first < missing_resids.second);
}

template <class ModuleTraits>
template <class InputIterator>
void
T_Space_filling_model_biochemical_interface_finder_module<ModuleTraits>::
sort_particles_by_resid(InputIterator begin, InputIterator end, Resid_to_particle_by_chain_map& sorted_particles)const
{
  for(InputIterator it = begin; it != end; it++)
    {
      if(it->atom_name().compare("CA") != 0)
	continue;
      
      char chain_id = it->chain_identifier();
      Resid_to_particle_map* chain;
      if(sorted_particles.find(chain_id) != sorted_particles.end())
	chain = &sorted_particles.find(chain_id)->second;
      else
	chain = &sorted_particles.insert(std::make_pair(chain_id, Resid_to_particle_map())).first->second;

      int res_id = it->residue_sequence_number();
      if(chain->find(res_id) == chain->end())
	chain->insert(std::make_pair(res_id, &*it));
    }

  //Complete with missing resids.
  for(Resid_to_particle_by_chain_map_iterator it = sorted_particles.begin();
      it != sorted_particles.end(); it++)
    this->complete_missing_resids(it->second);
}

template <class ModuleTraits>
template <class InputIterator, class MolecularViewer>
void
T_Space_filling_model_biochemical_interface_finder_module<ModuleTraits>::
report_interfaces_graph(InputIterator begin, InputIterator end, MolecularViewer& viewer)
{
  //Draw the SS bonds
  std::list<std::pair<typename CGAL::Cartesian<double>::Point_3, typename CGAL::Cartesian<double>::Point_3> > ss_bonds;

  for(Interfaces_graph_edges_iterator it = boost::edges(this->m_graph).first; it != boost::edges(this->m_graph).second; it++)
    if(boost::get(boost::edge_weight, this->m_graph, *it) == SS_BOND)
      {
	Bond_rep_set& br = boost::get(boost::edge_name, this->m_graph, *it);
	for(typename std::list<Bond_rep>::const_iterator jt = br.bonds.begin(); jt != br.bonds.end(); jt++)
	  {
	    //Find the sulfures for each residue.
	    Particle_type* p1 = NULL;
	    Particle_type* p2 = NULL;
	    for(unsigned i = 0; i < this->m_particles->size(); i++)
	      {
		if((*this->m_particles)[i].chain_identifier() == jt->chain_id_1 &&
		   (*this->m_particles)[i].residue_sequence_number() == jt->res_id_1 && 
		   (*this->m_particles)[i].element().compare("S") == 0)
		  p1 = &(*this->m_particles)[i]; 
		if((*this->m_particles)[i].chain_identifier() == jt->chain_id_2 &&
		   (*this->m_particles)[i].residue_sequence_number() == jt->res_id_2 && 
		   (*this->m_particles)[i].element().compare("S") == 0)
		  p2 = &(*this->m_particles)[i];
		if(p1 != NULL && p2 != NULL)
		  break;
	      }
	    ss_bonds.push_back(std::make_pair(typename CGAL::Cartesian<double>::Point_3(p1->x(), p1->y(), p1->z()),
					      typename CGAL::Cartesian<double>::Point_3(p2->x(), p2->y(), p2->z())));
	  }
      }
        
  viewer.set_graphics_color("red");
  viewer << std::make_pair("S-S", std::make_pair(ss_bonds.begin(), ss_bonds.end()));
  viewer.finalize_molecule();
  
  std::list<std::pair<typename CGAL::Cartesian<double>::Point_3, typename CGAL::Cartesian<double>::Point_3> > salt_bridges;
      
  for(Interfaces_graph_edges_iterator it = boost::edges(this->m_graph).first; it != boost::edges(this->m_graph).second; it++)
    if(boost::get(boost::edge_weight, this->m_graph, *it) == SALT_BRIDGE)
      {
	Bond_rep_set& br = boost::get(boost::edge_name, this->m_graph, *it);
	for(typename std::list<Bond_rep>::const_iterator jt = br.bonds.begin(); jt != br.bonds.end(); jt++)
	  {
	    //Find the sulfures for each residue.
	    Particle_type* p1 = NULL;
	    Particle_type* p2 = NULL;
	    for(unsigned i = 0; i < this->m_particles->size(); i++)
	      {
		if((*this->m_particles)[i].chain_identifier() == jt->chain_id_1 &&
		   (*this->m_particles)[i].residue_sequence_number() == jt->res_id_1 && 
		   ((*this->m_particles)[i].atom_name().compare("OD2") == 0 ||
		    (*this->m_particles)[i].atom_name().compare("OE2") == 0))
		  p1 = &(*this->m_particles)[i]; 
		if((*this->m_particles)[i].chain_identifier() == jt->chain_id_2 &&
		   (*this->m_particles)[i].residue_sequence_number() == jt->res_id_2 &&  
		   ((*this->m_particles)[i].atom_name().compare("NH1") == 0 ||
		    (*this->m_particles)[i].atom_name().compare("NZ") == 0 ||
		    (*this->m_particles)[i].atom_name().compare("ND1") == 0))
		  p2 = &(*this->m_particles)[i];
		if(p1 != NULL && p2 != NULL)
		  break;
	      }
	    salt_bridges.push_back(std::make_pair(typename CGAL::Cartesian<double>::Point_3(p1->x(), p1->y(), p1->z()),
						  typename CGAL::Cartesian<double>::Point_3(p2->x(), p2->y(), p2->z())));
	  }
      }
  viewer.set_graphics_color("blue");
  viewer << std::make_pair("S-B", std::make_pair(salt_bridges.begin(), salt_bridges.end()));
  viewer.finalize_molecule();

}

template <class ModuleTraits>
void
T_Space_filling_model_biochemical_interface_finder_module<ModuleTraits>::
report(const std::string& prefix)
{
  std::ofstream out((prefix + "_biochemical_interfaces_graph.dot").c_str());
  boost::write_graphviz(out, this->m_graph, 
  			Vertex_label_writer(&this->m_graph),
  			Edge_label_writer(&this->m_graph));
  out.close();

  std::ofstream out_xml((prefix + "_biochemical_interfaces_graph.xml").c_str());
  boost::archive::xml_oarchive* xml = new boost::archive::xml_oarchive(out_xml);
  *xml  << boost::serialization::make_nvp("interfaces_graph", this->m_graph);
  delete xml;
  out_xml.close();

  if(Self::s_bif_viewer_name.compare("vmd") == 0)
    {
      std::ofstream* vmd_out = new std::ofstream((prefix + "_biochemical_interfaces_graph.vmd").c_str());
      SBL::IO::VMD_viewer* vmd_viewer = new SBL::IO::VMD_viewer(*vmd_out);
      vmd_viewer->set_cloning(true);
      this->report_interfaces_graph(this->m_particles->begin(), this->m_particles->end(), *vmd_viewer);
      delete vmd_viewer;
      delete vmd_out;
    }
  else if(Self::s_bif_viewer_name.compare("pymol") == 0)
    {
      std::ofstream* pymol_out = new std::ofstream((prefix + "_biochemical_interfaces_graph.py").c_str());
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
  			Vertex_label_writer(&this->m_graph),
  			Edge_label_writer(&this->m_graph));

}

#endif
