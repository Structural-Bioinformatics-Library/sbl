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
#ifndef _SBL_CSB_TERTIARY_QUATERNARY_STRUCTURE_ANNOTATOR_HPP_
#define _SBL_CSB_TERTIARY_QUATERNARY_STRUCTURE_ANNOTATOR_HPP_

/**
\file Tertiary_quaternary_structure_annotator.hpp
   \brief  Builds a graph representing the biochemical interactions between units of a protein.
   \author  Frederic Cazals and Tom Dreyfus
   \details 
   <b>Namespace</b>: CSB\n

   <b>Dependency level</b>: ??\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :

 */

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

#ifndef _SBL_CSB_SALT_BRIDGES_FINDER_HPP_
#include <SBL/CSB/Salt_bridges_finder.hpp>
#endif

#ifndef _SBL_CSB_DISULFIDE_BONDS_FINDER_HPP_
#include <SBL/CSB/Disulfide_bonds_finder.hpp>
#endif

namespace SBL
{
  namespace CSB
  {
 
    //List of classes
    template <class ParticleTraits, class MolecularSystemLabelTraits> 
    class T_Tertiary_quaternary_structure_annotator; 

    /**
       \sbl_add_package_main_class{Tertiary_quaternary_structure_annotator, T_Tertiary_quaternary_structure_annotator,
       Builds a graph representing the biochemical interactions between units of a protein.,

       \details Vertices are the units of the protein. Units are
       determined by the labels attached to all input particles. Edges link vertices if :

       \li the units are sequentially linked in the input structure\,

       \li there is a disulfide bridge or a salt bridge between the two
       units.


       When bridges involve gaps between the units\, the gap is added as a
       vertex. Annotations are added to the vertices and edges :

       \li for vertices\, the total number of residues in the unit / gap\,
       with the number of input residues in the unit / gap.

       \li for sequential edges\, if there is a gap that is not
       represented by a vertex\, the interval of residues defining the
       gap.

       \li for bridge edges\, the nature of the bridges (S-S or S-B) and
       the number of bridges between the two involved units.

       \tparam ParticleTraits Traits class defining geometric
       particle types endowed with labels.

       \tparam MolecularSystemLabelTraits Traits class defining a
       functor associating a label to a particle.

    }
    */
    template <class ParticleTraits, class MolecularSystemLabelTraits>
    class T_Tertiary_quaternary_structure_annotator
    {
      //Types

    public:

      typedef T_Tertiary_quaternary_structure_annotator<ParticleTraits, MolecularSystemLabelTraits> Self;

      //! Representation of a molecular system of a protein in ESBTL.
      typedef typename ParticleTraits::Molecular_system                                             Molecular_system;

      //Representation of a geometric model of a system of a protein
      //in ESBTL.
      typedef typename Molecular_system::Model                                                      Molecular_model;

      //! Functor returning the unit identifier associated to an atom.
      typedef typename MolecularSystemLabelTraits::Primitive_label_classifier                       Primitive_label_classifier;

    public:

      typedef SBL::CSB::T_Salt_bridges_finder<ParticleTraits>                                       Salt_bridges_finder;
      typedef SBL::CSB::T_Disulfide_bonds_finder<ParticleTraits>                                    Disulfide_bonds_finder;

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
	char        ins_code_1;
	char        chain_id_2;
	int         res_id_2;
	char        ins_code_2;
    
	friend std::ostream& operator<<(std::ostream& out, const Bond_rep& br)
	{
	  out << br.name;
	  return out;
	}
    
	friend class boost::serialization::access;
	template <class Archive>
	void serialize(Archive& ar, long unsigned int version)
	{
	  // nb: we convert all chars to string to force the serialization
	  std::string s;
	  
	  ar & boost::serialization::make_nvp("name", this->name);

	  s = this->chain_id_1;
	  ar & boost::serialization::make_nvp("chain_id_1", s); // was: this->chain_id_1);
	  
	  ar & boost::serialization::make_nvp("res_id_1",this->res_id_1);

	  s = this->ins_code_1;
	  ar & boost::serialization::make_nvp("ins_code_1", s);

	  s = this->chain_id_2;
	  ar & boost::serialization::make_nvp("chain_id_2", s); // was: this->chain_id_2);
	  
	  ar & boost::serialization::make_nvp("res_id_2",this->res_id_2);

	  s = this->ins_code_2;
	  ar & boost::serialization::make_nvp("ins_code_2", s);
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
      /*
      typedef boost::property
      <boost::vertex_index_t, int, boost::property<boost::vertex_name_t, Vertex_rep, boost::property<boost::vertex_index1_t, int, boost::property<boost::vertex_index2_t, int> > > > Vertex_properties;
      */
      typedef boost::property<boost::vertex_index_t, int, // num_vertices -1; see below: boost::add_vertex(G)
			 boost::property<boost::vertex_name_t, Vertex_rep,  // chainid
					 boost::property<boost::vertex_index1_t, int, // num residues in the chain
					 boost::property<boost::vertex_index2_t, int> > > > Vertex_properties; // num of missing residues in that chain


      //! Attach two weights (the number of contacts and the number of connected components) to the edges of the interfaces graph.
      typedef boost::property
      <boost::edge_name_t, Bond_rep_set, boost::property<boost::edge_weight_t, Bond_type> > Edge_properties;

    public:

      //! Representation of the interfaces graph, where vertices are labeled with an identifier, and edges are weighted with the number of c.c and the number of contacts.
      typedef boost::adjacency_list<boost::listS, boost::listS,
				    boost::undirectedS,
				    Vertex_properties, 
				    Edge_properties>                  Interfaces_graph;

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
      out_edge_iterator                                               Interfaces_graph_out_edges_iterator; 

      typedef std::map<std::string, unsigned>                         Id_to_nb_bonds_map;

      //The res id is composed by the resid itself and the insertion code
      typedef std::map<std::pair<int ,char>, std::string>                      Resid_to_identifier_map;
  
      typedef typename Resid_to_identifier_map::iterator              Resid_to_identifier_map_iterator;
  
      typedef std::map<char,  Resid_to_identifier_map>                Resid_to_identifier_by_chain_map;
  
      typedef typename Resid_to_identifier_by_chain_map::iterator     Resid_to_identifier_by_chain_map_iterator;

      //The res id is composed by the resid itself and the insertion code
      typedef std::map<std::pair<int, char>, std::string>                      Resid_to_id_map;
  
      typedef std::map<char,  Resid_to_id_map>                        Resid_to_id_by_chain_map;
  
      //! \cond INTERNAL_PUBLIC_METHODS


      //! \name Constructors
      //! @{
    
    public:

      //! Default construction of the functor.
      inline T_Tertiary_quaternary_structure_annotator(void);



      //! @}

      //! \endcond

      //! \name Functor
      //! @{
    
    public:

      inline Interfaces_graph operator()(const Molecular_model& model, bool internal = false)const;

      //! @}
      //! \name Internal Methods
      //! @{

    private:

      //Converts the concataned resid / inscode into an int representing the resid itself.
      inline int to_resid(const std::pair<int, char>& resid_inscode)const;

      //Converts the concataned resid / inscode into a char representing the insertion code itself.
      inline char to_inscode(const std::pair<int, char>& resid_inscode)const;
      
      //Converts a resid with an inscode into a concataned string
      inline std::pair<int, char> to_resid_inscode(int res_id, char ins_code = ' ')const;
  
      //Complete missing resids in the map.
      inline void complete_missing_resids(Resid_to_identifier_map& resid_to_identifiers)const;

      //Sort all particles by increasing resid. If there are missing
      //residues, they are completed with NULL strings.
      template <class InputIterator>
      inline void sort_particles_by_resid(InputIterator begin, InputIterator end, Resid_to_identifier_by_chain_map& sorted_particles)const;

      template <class InputIterator>
      inline void count_connexions_between_ids(InputIterator begin, InputIterator end, Id_to_nb_bonds_map& id_by_covalent_bonds)const;

      template <class InputIterator>
      inline void make_resid_by_id(InputIterator begin, InputIterator end, Id_to_nb_bonds_map& id_by_covalent_bonds, Resid_to_id_map& resid_to_id)const;
  
    public:
  
      //! Prints the graph on dot format into an output stream.
      static inline void print(const Interfaces_graph& G, std::ostream& out);

      //! @}
  
    };//end class T_Tertiary_quaternary_structure_annotator
  
    //Implementation

    //! Functor allowing to write two properties associated to a vertex into a dot file representing a graph.
    template <class ParticleTraits, class MolecularSystemLabelTraits>
    class  T_Tertiary_quaternary_structure_annotator<ParticleTraits, MolecularSystemLabelTraits>::
      Vertex_label_writer
    {
      //Type

    public:

      typedef Vertex_label_writer Self;

      //! \name Attributes
      //! @{

    private:

      const Interfaces_graph* m_graph;

      //! @}
      //! \name Constructors
      //! @{

    public:

      inline Vertex_label_writer(const Interfaces_graph* graph)
	: m_graph(graph)
      {
      }

      //! @}
      //! \name Functors
      //! @{

    public:
    
      //! Write in the output stream the two properties associated to one graph item.
      template <class Vertex>
      inline void operator()(std::ostream& out, const Vertex& v)const 
      {
	out << "[label=\"" << boost::get(boost::vertex_name, *this->m_graph, v) << ", " 
	    << boost::get(boost::vertex_index1, *this->m_graph, v) - boost::get(boost::vertex_index2, *this->m_graph, v) << " / " << (boost::get(boost::vertex_index1, *this->m_graph, v)) << "\"]";
      }

      //! @}

    };//end class  Vertex_label_writer

    //! Functor allowing to write two properties associated to a vertex or an edge into a dot file representing a graph.
    template <class ParticleTraits, class MolecularSystemLabelTraits>
    class  T_Tertiary_quaternary_structure_annotator<ParticleTraits, MolecularSystemLabelTraits>::
      Edge_label_writer
    {
      //Type

    public:

      typedef Edge_label_writer Self;

      //! \name Attributes
      //! @{

    private:

      const Interfaces_graph* m_graph;

      //! @}
      //! \name Constructors
      //! @{

    public:

      inline Edge_label_writer(const Interfaces_graph* graph)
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
	  {
	    out << "[label=\"(" << boost::get(boost::edge_name, *this->m_graph, e) << ")\"]";
	  }
      }

      //! @}

    };//end class  Edge_label_writer

    //!   \cond INTERNAL_PUBLIC_METHODS

    template <class ParticleTraits, class MolecularSystemLabelTraits>
    T_Tertiary_quaternary_structure_annotator<ParticleTraits, MolecularSystemLabelTraits>::
    T_Tertiary_quaternary_structure_annotator(void)
    {
    }

    //!   \endcond

    template <class ParticleTraits, class MolecularSystemLabelTraits>
    typename T_Tertiary_quaternary_structure_annotator<ParticleTraits, MolecularSystemLabelTraits>::Interfaces_graph
    T_Tertiary_quaternary_structure_annotator<ParticleTraits, MolecularSystemLabelTraits>::
    operator()(const Molecular_model& model, bool internal)const
    {
      Interfaces_graph G;
      
      //Step 1 : Classify the particles by increasing residue sequence
      //number, for each chain. If there are missing residues, chains are
      //completed.
      Resid_to_identifier_by_chain_map sorted_particles;
      this->sort_particles_by_resid(model.atoms_begin(),
				    model.atoms_end(),
				    sorted_particles);

      //Step 2 : For each identifier, counts the number of connexions with
      //other identifiers. 
      Id_to_nb_bonds_map id_by_covalent_bonds;
      for(Resid_to_identifier_by_chain_map_iterator it = sorted_particles.begin(); it != sorted_particles.end(); it++)
	this->count_connexions_between_ids(it->second.begin(), it->second.end(), id_by_covalent_bonds);

      //Step 3 : Creates the identifier map for each residue. If an
      //identifier has more than 2 connexions, it has to be split into
      //pieces in between different specified subdomains.
      Resid_to_id_by_chain_map resid_to_id;
      // xfc: check this is sorted_particles !!!
      for(Resid_to_identifier_by_chain_map_iterator it = sorted_particles.begin(); it != sorted_particles.end(); it++)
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
      // xfc: chain case: process chains sequentially; domains case: 
      for(typename Resid_to_id_by_chain_map::const_iterator it = resid_to_id.begin(); it != resid_to_id.end(); it++)
	{
	  bool is_first = true;
	  Interfaces_graph_vertex last_v;
	  // jt: iter over residues of the chain/id
	  for(typename Resid_to_id_map::const_iterator jt = it->second.begin(); jt != it->second.end(); jt++)
	    if(jt->second.compare("") != 0) // exple: jt:  {first = {first = 1, second = 32 ' '}, second = "A"}

	      { // jt->second ie chain not registered yet: init step, see below
		if(id_to_vertex.find(jt->second) != id_to_vertex.end())
		  {
		    Interfaces_graph_vertex v = id_to_vertex[jt->second];
		    boost::get(boost::vertex_index1, G, v)++;
	    
		    //If the resid is missing, add a missing residue.
		    if(sorted_particles.find(it->first)->second.find(jt->first)->second.compare("") == 0)
		      boost::get(boost::vertex_index2, G, v)++;
		    //If it is not missing, compare original and new id to see if it is a gap or not
		    else
		      if(boost::get(boost::vertex_name, G, v).type == NONE_TYPE)
			{
			  if(jt->second != sorted_particles.find(it->first)->second.find(jt->first)->second)
			    boost::get(boost::vertex_name, G, v).type = GAP_TYPE;
			  else
			    boost::get(boost::vertex_name, G, v).type = SUBDOMAIN_TYPE;
			}
		  }
		else // init step: create node v and initialize it
		  {
		    Interfaces_graph_vertex v =  boost::add_vertex(G);
		    boost::put(boost::vertex_index, G, v, boost::num_vertices(G)-1);
		    boost::get(boost::vertex_name, G, v).name = jt->second;
		    boost::get(boost::vertex_name, G, v).type = NONE_TYPE;
		    //number of residues
		    boost::put(boost::vertex_index1, G, v, 1);
		    //number of missing residues
		    boost::put(boost::vertex_index2, G, v, 0);
		    //If the resid is missing, add a missing residue.
		    if(sorted_particles.find(it->first)->second.find(jt->first)->second.compare("") == 0)
		      boost::get(boost::vertex_index2, G, v)++;
		    //If it is not missing, compare original and new id to see if it is a gap or not
		    else
		      if(jt->second != sorted_particles.find(it->first)->second.find(jt->first)->second)
			boost::get(boost::vertex_name, G, v).type = GAP_TYPE;
		      else
			boost::get(boost::vertex_name, G, v).type = SUBDOMAIN_TYPE;
		
		    id_to_vertex.insert(std::make_pair(jt->second,v));
	    
		    if(is_first)
		      {
			is_first = false;
			last_v = v;
		      }
		    else
		      {
			Interfaces_graph_edge e = boost::add_edge(last_v, v, G).first;
			//If one of the resid is missing, add a missing bond
			//loop, or increments it.
			typename Resid_to_id_map::const_iterator kt = jt; kt--;
			if(sorted_particles.find(it->first)->second.find(jt->first)->second.compare("") == 0 ||
			   sorted_particles.find(it->first)->second.find(kt->first)->second.compare("") == 0)
			  {
			    boost::put(boost::edge_weight, G, e, MISSING_BOND);
			    Bond_rep rep;
			    rep.name = "M";
			    rep.chain_id_1 = it->first;
			    rep.res_id_1 = this->to_resid(kt->first);
			    rep.ins_code_1 = this->to_inscode(kt->first);
			    rep.chain_id_2 = it->first;
			    rep.res_id_2 = this->to_resid(jt->first);
			    rep.ins_code_2 = this->to_inscode(jt->first);
			    boost::get(boost::edge_name, G, e).bonds.push_back(rep);
			  }
			else
			  {
			    boost::put(boost::edge_weight, G, e, COVALENT_BOND);
			    Bond_rep rep;
			    rep.name = "C";
			    rep.chain_id_1 = it->first;
			    rep.res_id_1 = this->to_resid(kt->first);
			    rep.ins_code_1 = this->to_inscode(kt->first);
			    rep.chain_id_2 = it->first;
			    rep.res_id_2 = this->to_resid(jt->first);
			    rep.ins_code_2 = this->to_inscode(jt->first);
			    boost::get(boost::edge_name, G, e).bonds.push_back(rep);
			  }
			last_v = v;
		      }
		  }
	      }

	}

      //Step 5 : For each SSBOND, take the corresponding chains and find
      //the corresponding residues. Make an edge between the two found
      //vertices if they are different.
      Disulfide_bonds_finder ss_finder;
      ss_finder.add_residues(model.residues_begin(),
			     model.residues_end());
      ss_finder.find_disulfide_bonds();
      const typename Disulfide_bonds_finder::Disulfide_bonds& ss = ss_finder.get_disulfide_bonds();
      for(unsigned i = 0; i < ss.size(); i++)
	{
	  std::string id1 = resid_to_id.find(ss[i].cys_one.chain)->second.find(this->to_resid_inscode(ss[i].cys_one.resid, ss[i].cys_one.inscode))->second;
	  std::string id2 = resid_to_id.find(ss[i].cys_two.chain)->second.find(this->to_resid_inscode(ss[i].cys_two.resid, ss[i].cys_two.inscode))->second;
	  
	  if(!(internal || id_to_vertex[id1] != id_to_vertex[id2]))
	    continue;
	      
	  Interfaces_graph_edge e;
	  bool found = false;
	  for(Interfaces_graph_out_edges_iterator jt = boost::out_edges(id_to_vertex[id1], G).first; jt != boost::out_edges(id_to_vertex[id1], G).second; jt++)
	    if(id_to_vertex[id2] == boost::target(*jt, G) && boost::get(boost::edge_weight, G, *jt) == SS_BOND)
	      {
		e = *jt;
		found = true;
		break;
	      }
	  if(!found)
	    {
	      e = boost::add_edge(id_to_vertex[id1], id_to_vertex[id2], G).first;
	      boost::put(boost::edge_weight, G, e, SS_BOND);
	    }
	  Bond_rep rep;
	  rep.name = "S-S";
	  rep.chain_id_1 = ss[i].cys_one.chain;
	  rep.res_id_1 = ss[i].cys_one.resid;
	  rep.ins_code_1 = ss[i].cys_one.inscode;
	  rep.chain_id_2 = ss[i].cys_two.chain;
	  rep.res_id_2 = ss[i].cys_two.resid;
	  rep.ins_code_2 = ss[i].cys_two.inscode;
	  boost::get(boost::edge_name, G, e).bonds.push_back(rep);
	}
  
      //Step 6 : For each salt bridge, take the corresponding chains and
      //find the corresponding residues. Make an edge between the two
      //found vertices.
      Salt_bridges_finder finder;
      finder.add_residues(model.residues_begin(),
			  model.residues_end());
      finder.find_salt_bridges();
      const typename Salt_bridges_finder::Salt_bridges& sb = finder.get_salt_bridges();
      for(unsigned i = 0; i < sb.size(); i++)
	{
	  Resid_to_identifier_map* chaina = &resid_to_id.find(sb[i].acidic_residue.chain)->second;
	  Resid_to_identifier_map* chainb = &resid_to_id.find(sb[i].basic_residue.chain)->second;
	  if(chaina->find(this->to_resid_inscode(sb[i].acidic_residue.resid, sb[i].acidic_residue.inscode)) == chaina->end() ||
	     chainb->find(this->to_resid_inscode(sb[i].basic_residue.resid, sb[i].basic_residue.inscode)) == chainb->end())
	    continue;
	  std::string id1 = chaina->find(this->to_resid_inscode(sb[i].acidic_residue.resid, sb[i].acidic_residue.inscode))->second;
	  std::string id2 = chainb->find(this->to_resid_inscode(sb[i].basic_residue.resid, sb[i].basic_residue.inscode))->second;

	  if(!(internal || id_to_vertex[id1] != id_to_vertex[id2]))
	    continue;
	      
	  Interfaces_graph_edge e;
	  bool found = false;
	  for(Interfaces_graph_out_edges_iterator jt = boost::out_edges(id_to_vertex[id1], G).first; jt != boost::out_edges(id_to_vertex[id1], G).second; jt++)
	    if(id_to_vertex[id2] == boost::target(*jt, G) && boost::get(boost::edge_weight, G, *jt) == SALT_BRIDGE)
	      {
		e = *jt;
		found = true;
		break;
	      }
	  if(!found)
	    {
	      e = boost::add_edge(id_to_vertex[id1], id_to_vertex[id2], G).first;
	      boost::put(boost::edge_weight, G, e, SALT_BRIDGE);
	    }
	  Bond_rep rep;
	  rep.name = "S-B";
	  rep.chain_id_1 = sb[i].acidic_residue.chain;
	  rep.res_id_1 = sb[i].acidic_residue.resid;
	  rep.ins_code_1 = sb[i].acidic_residue.inscode;
	  rep.chain_id_2 = sb[i].basic_residue.chain;
	  rep.res_id_2 = sb[i].basic_residue.resid;
	  rep.ins_code_2 = sb[i].basic_residue.inscode;
	  boost::get(boost::edge_name, G, e).bonds.push_back(rep);
	}  
  
      //Step 7 : For each gap, if it has no S-S or S-B, remove it from the
      //graph (except for NTER and CTER ???).
      Interfaces_graph_vertices_iterator it = boost::vertices(G).first;
      while(it != boost::vertices(G).second)
	{
	  if(boost::get(boost::vertex_name, G, *it).type == GAP_TYPE)
	    {
	      unsigned nb_cov= 0;
	      for(Interfaces_graph_out_edges_iterator jt = boost::out_edges(*it, G).first;  jt != boost::out_edges(*it, G).second; jt++)
		if(boost::get(boost::edge_weight, G, *jt) == COVALENT_BOND ||
		   boost::get(boost::edge_weight, G, *jt) == MISSING_BOND )
		  nb_cov++;

	      unsigned nb_tot = boost::degree(*it, G);

	      //Remove this vertex if it has exactly two incident subdomains
	      //and no other edge
	      if(nb_tot == nb_cov && nb_cov == 2)
		{
		  Interfaces_graph_out_edges_iterator jt = boost::out_edges(*it, G).first;
		  Interfaces_graph_vertex u = boost::target(*jt, G);
		  Bond_rep& rep_u = boost::get(boost::edge_name, G, *jt).bonds.front();
		  jt++;
		  Interfaces_graph_vertex v = boost::target(*jt, G);
		  Bond_rep& rep_v = boost::get(boost::edge_name, G, *jt).bonds.front();

		  boost::clear_vertex(*it, G);
		  boost::remove_vertex(*it, G);
		  Interfaces_graph_edge e = boost::add_edge(u, v, G).first;
		  boost::put(boost::edge_weight, G, e, MISSING_BOND);
		  Bond_rep rep;
		  rep.name = "M";
		  rep.chain_id_1 = rep_u.chain_id_1;
		  if(rep_u.res_id_1 < rep_v.res_id_1){
		    rep.res_id_1 = rep_u.res_id_1;
		    rep.ins_code_1 = rep_u.ins_code_1;
		  }
		  else{
		    rep.res_id_1 = rep_v.res_id_1;
		    rep.ins_code_1 = rep_v.ins_code_1;
		  }
		  rep.chain_id_2 = rep_u.chain_id_2;
		  if(rep_u.res_id_2 < rep_v.res_id_2){
		    rep.res_id_2 = rep_v.res_id_2;
		    rep.ins_code_2 = rep_v.ins_code_2;
		  }
		  else{
		    rep.res_id_2 = rep_u.res_id_2;
		    rep.ins_code_2 = rep_u.ins_code_2;
		  }
		  boost::get(boost::edge_name, G, e).bonds.push_back(rep);
		  it = boost::vertices(G).first;
		}
	      else
		it++;
	    }
	  else
	    {
	      it++;
	    }
	}
      return G;
    }

    
    template <class ParticleTraits, class MolecularSystemLabelTraits>
    int
    T_Tertiary_quaternary_structure_annotator<ParticleTraits, MolecularSystemLabelTraits>::
    to_resid(const std::pair<int, char>& resid_inscode)const
    {
      return resid_inscode.first;
    }
    
    template <class ParticleTraits, class MolecularSystemLabelTraits>
    char
    T_Tertiary_quaternary_structure_annotator<ParticleTraits, MolecularSystemLabelTraits>::
    to_inscode(const std::pair<int, char>& resid_inscode)const
    {
      return resid_inscode.second;
    }
    
    template <class ParticleTraits, class MolecularSystemLabelTraits>
    std::pair<int, char>
    T_Tertiary_quaternary_structure_annotator<ParticleTraits, MolecularSystemLabelTraits>::
    to_resid_inscode(int res_id, char ins_code)const
    {
      return std::make_pair(res_id, ins_code);
    }
    
    template <class ParticleTraits, class MolecularSystemLabelTraits>
    template <class InputIterator>
    void
    T_Tertiary_quaternary_structure_annotator<ParticleTraits, MolecularSystemLabelTraits>::
    count_connexions_between_ids(InputIterator begin, InputIterator end, Id_to_nb_bonds_map& id_by_covalent_bonds)const
    {  
      if(begin == end)
	return;
      //Initialize the number of covalentbonds to 0 for all identifiers.
      for(InputIterator it = begin; it != end; it++)
	if(it->second.compare("") != 0)
	  id_by_covalent_bonds[it->second] = 0;

      //Find the two first non missing residues
      InputIterator it = begin;
      while(it != end && it->second.compare("") == 0)
	it++;
      InputIterator next = it;
      if(next != end)
	do
	  {
	    next++;
	  }
	while(next != end && next->second.compare("") == 0);

      //For each two consecutive non missing residues, if they are
      //different, count the connexion.
      while(next != end)
	{
	  std::string id1 = it->second;
	  std::string id2 = next->second;
	  
	  if(id1 != id2)
	    {
	      id_by_covalent_bonds[id1]++;
	      id_by_covalent_bonds[id2]++;
	    }

	  do
	    {
	      it++;
	    }
	  while(it != end && it->second.compare("") == 0);

	  next = it;
	  if(next != end)
	    do
	      {
		next++;
	      }
	    while(next != end && next->second.compare("") == 0);
	}
    }

    template <class ParticleTraits, class MolecularSystemLabelTraits>
    template <class InputIterator>
    void
    T_Tertiary_quaternary_structure_annotator<ParticleTraits, MolecularSystemLabelTraits>::
    make_resid_by_id(InputIterator begin, InputIterator end, Id_to_nb_bonds_map& id_by_covalent_bonds, Resid_to_id_map& resid_to_id)const
    {
      //First, insert known ids with at most 2 connexions.
      for(InputIterator it = begin; it != end; it++)
	{
	  if(it->second.compare("") == 0)
	    continue;
	  std::string id = it->second;
	  unsigned n = id_by_covalent_bonds[id];
	  if(n <= 2)
	    resid_to_id.insert(std::make_pair(it->first, id));    
	}

      if(resid_to_id.empty())
	return;
      
      //Second, insert known ids with more than 2 connexions.

      //Find the first and last residues that has been recorded
      std::pair<int, char> first_resid = resid_to_id.begin()->first;
      std::pair<int, char> last_resid = resid_to_id.rbegin()->first;
  
      for(InputIterator it = begin; it != end; it++)
	{
	  if(it->second.compare("") == 0)
	    continue;
      
	  std::string id = it->second;
	  unsigned n = id_by_covalent_bonds[id];
	  if(n > 2)
	    {
	      //If the first residue with more than 2 connexions is before
	      //the first residue with at most 2 connexions, insert it as
	      //NTER
	      if(this->to_resid(it->first) < this->to_resid(first_resid))
		{
		  std::string new_id = id + "-NTER";
		  resid_to_id.insert(std::make_pair(it->first, new_id));
		}
	  
	      //If the last residue with more than 2 connexions is after
	      //the last residue with at most 2 connexions, insert it as
	      //CTER
	      else if(this->to_resid(it->first) > this->to_resid(last_resid))
		{
		  std::string new_id = id + "-CTER";
		  resid_to_id.insert(std::make_pair(it->first, new_id));
		}
	  
	      //Otherwise, find the ids before and after this residue, and
	      //make the new id as a composition of those
	      else
		{
		  InputIterator last_it = it;
		  while(last_it != begin && (last_it->second.compare("") == 0 || id_by_covalent_bonds[last_it->second] >2))
		    {
		      last_it--;
		    }
		  InputIterator next_it = it;
		  while(next_it != end && (next_it->second.compare("") == 0 || id_by_covalent_bonds[next_it->second] >2))
		    {
		      next_it++;
		    }
		  assert(last_it != begin && next_it != end);
		  std::string new_id = last_it->second + "-" + next_it->second;
		  resid_to_id.insert(std::make_pair(it->first, new_id));
		}
	    }
	}

      //Third, insert unknown residues with the last known residue, if any
      //(with the next known otherwise).
      std::string id = resid_to_id.begin()->second;
      for(InputIterator it = begin; it != end; it++)
	{
	  if(it->second.compare("") != 0)
	    id = resid_to_id[it->first];
	  else
	    resid_to_id.insert(std::make_pair(it->first, id));   
	}
    }

    template <class ParticleTraits, class MolecularSystemLabelTraits>
    void
    T_Tertiary_quaternary_structure_annotator<ParticleTraits, MolecularSystemLabelTraits>::
    complete_missing_resids(Resid_to_identifier_map& resid_to_identifiers)const
    {
      if(resid_to_identifiers.empty())
	return;
      
      Resid_to_identifier_map_iterator it = resid_to_identifiers.begin();
      int resid = this->to_resid(it->first);
      for(int i = 1; i < resid; i++)
	{
	  std::pair<int, char> id = this->to_resid_inscode(i);
	  resid_to_identifiers[id] = "";
	}

      Resid_to_identifier_map_iterator next = it;
      next++;
      for(; next != resid_to_identifiers.end(); it++, next++)
	{
	  int resid1 = this->to_resid(it->first);
	  int resid2 = this->to_resid(next->first);
	  for(int i = resid1 + 1; i < resid2; i++)
	    {
	      std::pair<int, char> id = this->to_resid_inscode(i);
	      resid_to_identifiers[id] = "";
	    }	  
	}
    }

    // For each chain, classify the residues by incresing res. sequence number
    template <class ParticleTraits, class MolecularSystemLabelTraits>
    template <class InputIterator>
    void
    T_Tertiary_quaternary_structure_annotator<ParticleTraits, MolecularSystemLabelTraits>::
    sort_particles_by_resid(InputIterator begin, InputIterator end, Resid_to_identifier_by_chain_map& sorted_particles)const
    {
      Primitive_label_classifier classifier;
      
      for(InputIterator it = begin; it != end; it++)
	{
	  if(it->atom_name().compare("CA") != 0)
	    continue;
      
	  char chain_id = it->chain_identifier();
	  Resid_to_identifier_map* chain;
	  if(sorted_particles.find(chain_id) != sorted_particles.end())
	    chain = &sorted_particles.find(chain_id)->second;
	  else
	    // insert returns the pair ( iterator to the inserted element, bool stating whethre insertion took place)
	    // thus, we recover the map associated to the key chain_id
	    chain = &sorted_particles.insert( std::make_pair(chain_id, Resid_to_identifier_map()) ).first->second;
	  
	  // xfc bug in release mode : the map chain seems corrupted
	  std::pair<int, char> res_id = this->to_resid_inscode(it->residue_sequence_number(), it->insertion_code());
	  if(chain->find(res_id) == chain->end())
	    {
	      if(classifier(*it).first)
	       	chain->insert(std::make_pair(res_id, MolecularSystemLabelTraits::to_string(classifier(*it).second)));
	      else
	       	chain->insert(std::make_pair(res_id, ""));
	    }
	}

      //Complete with missing resids.
      for(Resid_to_identifier_by_chain_map_iterator it = sorted_particles.begin();
	  it != sorted_particles.end(); it++)
	this->complete_missing_resids(it->second);
    }

    template <class ParticleTraits, class MolecularSystemLabelTraits>
    void
    T_Tertiary_quaternary_structure_annotator<ParticleTraits, MolecularSystemLabelTraits>::
    print(const Interfaces_graph& G, std::ostream& out)
    {
      boost::write_graphviz(out, G, 
			    Vertex_label_writer(&G),
			    Edge_label_writer(&G));

    }

  }//end namespace CSB
}//end namespace SBL

#endif
