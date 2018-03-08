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
//                 Romain Tetley <romain.tetley@inria.fr>
//                
//                
#ifndef _MOTIF_DISTANCE_COMPUTER_HPP_
#define _MOTIF_DISTANCE_COMPUTER_HPP_

#ifndef _BOOST_GRAPH_ADJACENCY_LIST_HPP_
#define _BOOST_GRAPH_ADJACENCY_LIST_HPP_
#include <boost/graph/adjacency_list.hpp>
#endif

#ifndef _BOOST_GRAPH_GRAPH_TRAITS_HPP_
#define _BOOST_GRAPH_GRAPH_TRAITS_HPP_
#include <boost/graph/graph_traits.hpp>
#endif

#ifndef _BOOST_GRAPH_CONNECTED_COMPONENTS_HPP_
#define _BOOST_GRAPH_CONNECTED_COMPONENTS_HPP_
#include <boost/graph/connected_components.hpp>
#endif

#ifndef _BOOST_ITERATOR_INDIRECT_ITERATOR_HPP_
#define _BOOST_ITERATOR_INDIRECT_ITERATOR_HPP_
#include <boost/iterator/indirect_iterator.hpp>
#endif

#include <algorithm>

/**
   \file Motif_distance_computer.hpp

   \brief From a set of structural motifs, the class defined in this file computes a distance measure
   giving insights on the structural similarity of two protein structures.

   \author Frederic Cazals and Romain Tetley

   \details 

   <b>Namespace</b>: CSB\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :

 */

namespace SBL
{

  namespace CSB
  {

    //List of classes
    template <class Structure, class MolecularDistance> class T_Motif_distance_computer;

    template <class Structure, class MolecularDistance>
    class T_Motif_distance_computer
    {

      //Types

    public:

      typedef MolecularDistance                                                     Molecular_distance;

      typedef T_Motif_distance_computer<Structure, Molecular_distance>              Self;

      typedef std::pair<int, int>                                                   Aligned_pair;

      typedef double                                                                Score_type;

      typedef std::pair<Score_type, Aligned_pair>                                   Seed_pair;

      typedef std::vector<Seed_pair>                                                Seed_type;

      typedef typename std::vector<Seed_type>::iterator                             Seed_iterator;

    public:

      //! \brief Representation of a molecular residue.
      //! \details Must provide access to all residue information, notably an iterator over its atoms
      //! and all the usual information (i.e. residue name, sequence number...)
      typedef typename Structure::value_type                                        Residue;


      typedef typename Molecular_distance::Point                                    Conformation;

      //! \brief Vertex property for the motif graph
      //! \details Contains a part identifier (to determine which structure the
      //! motif is from) as well as a Structure (containing the structural motif associated
      //! with the vertex).
      struct Vertex_property
      {
        // The part identifiers the structure the motif belongs to.
        unsigned part;

        // The structural motif itself
        Structure* structural_motif;
      };

      //! \brief The weight for the motif graph edges
      //! \details An integer which represents the size of the intersection between two different motifs
      typedef boost::property<boost::edge_weight_t, int>                            Edge_weight_property;

      //! \brief The so called Motif_graph.
      //! \details Implemented with boost graph. The Motif_graph is a 2-colored edge weighted graph.
      //! Each color represents a structure. The edge weights correspond to the size of the intersection
      //! between two motifs.
      typedef boost::adjacency_list<boost::vecS,
                                    boost::vecS,
                                    boost::undirectedS,
                                    Vertex_property,
                                    Edge_weight_property>                           Motif_graph;

      //Graph types
      typedef typename boost::graph_traits<Motif_graph>::vertex_descriptor          Motif_graph_vertex;

      typedef typename boost::graph_traits<Motif_graph>::edge_descriptor            Motif_graph_edge;

      typedef typename boost::property_map<Motif_graph,
                                           boost::edge_weight_t>::type              Edge_weight_map;

      //! \brief A part of a motif graph.
      //! \details Here we refer to the set of vertices associated to a color (or one of
      //! the two structures) as a graph part. 
      typedef std::vector<Motif_graph_vertex>                                       Motif_graph_part;

      //! \brief A map keeping track of the motif pairings
      //! \details We use this structure to ease the access of pairs of motifs which were
      //! found together.
      typedef std::map<Motif_graph_vertex, Motif_graph_vertex>                      Motif_pairings;


      struct Component_statistics
      {
        //! The lRMSD of the connected component
        double component_lrmsd;

        //! The number of edges of the connected component
        unsigned component_num_edges;

        //! The residues of the first structure involved in this component
        std::set<unsigned> residues_one;

        //! The residues of the second structure involved in this component
        std::set<unsigned> residues_two;

        template <class Archive>
        inline void serialize(Archive& ar, const unsigned BOOST_PFTO int version)const
        {
          ar & boost::serialization::make_nvp("lrmsd", this->component_lrmsd);
          ar & boost::serialization::make_nvp("num_edges", this->component_num_edges);
          ar & boost::serialization::make_nvp("first_residue_set", this->residues_one);
          ar & boost::serialization::make_nvp("second_residue_set", this->residues_two);
        };

      };

      //! @}
      //! \name Attributes
      //! @{

    private:

      //! The motif graph.
      Motif_graph                                                                   m_motif_graph;

      //! The first part of the graph
      Motif_graph_part                                                              m_part_one;

      //! The second part of the graph
      Motif_graph_part                                                              m_part_two;

      //! The motif pairings
      Motif_pairings                                                                m_pairings;

      //! The seeds
      std::vector<Seed_type>                                                        m_seeds;

      //! Begin index of each connected component
      std::vector<unsigned>                                                         m_seed_connected_components;

      //! Record the number of connected components
      unsigned                                                                      m_num_components;

      //! Record component statistics
      std::vector<Component_statistics>                                             m_component_statistics;

      //! \cond INTERNAL_PUBLIC_METHODS

      //! @}
      //! \name Constructors / Destructors
      //! @{
  
    public:

      inline T_Motif_distance_computer(void) {};
  
      //! \endcond

      //! @}
      //! \name Input Accessors
      //! @{

      //! @}
      //! \name Internal Methods
      //! @{

    public:

      inline double operator()(const Structure& struct_1, const Structure& struct_2); 

      inline Seed_iterator seeds_begin() {return this->m_seeds.begin(); };

      inline Seed_iterator seeds_end() {return this->m_seeds.end(); };

      inline Seed_iterator seeds_begin(unsigned i) {return (this->m_seeds.begin() + this->m_seed_connected_components[i]); };

      inline Seed_iterator seeds_end(unsigned i) {if(i < this->m_num_components - 1) return (this->m_seeds.begin() + this->m_seed_connected_components[i+1]); else return this->m_seeds.end(); };

      inline unsigned get_num_seeds() {return this->m_seeds.size(); };

      inline unsigned get_num_components() {return this->m_num_components; }

      inline void statistics(std::ostream& out);

      inline void add_structural_motif(Structure* motif_one, Structure* motif_two);

      inline double compute_distance(void);

      template <class Archive>
      inline void serialize(Archive& ar, const unsigned BOOST_PFTO int version);

    private:

      inline void get_component(const std::vector<unsigned>& components, std::vector<Motif_graph_vertex> & component, unsigned component_index, unsigned graph_part) const;

      template <class InputIterator, class OutputIterator>
      inline OutputIterator copy_coordinates(InputIterator begin, InputIterator end, OutputIterator out) const;

      inline unsigned compute_weight(const Structure& first_motif, const Structure& second_motif) const;


      //! @}

    };// end class T_Motif_distance_computer

    //Implementaion


    
    template <class Structure, class MolecularDistance>
    double
    T_Motif_distance_computer<Structure, MolecularDistance>::
    operator()(const Structure& struct_1, const Structure& struct_2)
    {
      //these maps are required to get the position in the structure from the residue sequence number of
      //a residue. 
      std::map<unsigned, unsigned> resid_to_index_map_1, resid_to_index_map_2;

      for(std::size_t i = 0; i < struct_1.size(); i++)
        resid_to_index_map_1[struct_1[i].residue_sequence_number()] = i;

      for(std::size_t j = 0; j < struct_2.size(); j++)
        resid_to_index_map_2[struct_2[j].residue_sequence_number()] = j;

      //We will go through all the graph components
      unsigned num_vertices = boost::num_vertices(this->m_motif_graph);
      std::vector<unsigned> components(num_vertices);
      boost::connected_components(this->m_motif_graph, &components[0]);

      // solve each connected components individually
      for(unsigned i = 0; i < this->m_num_components; i++)
        {
          //record pointers to the seed in the connected component
          std::vector<Seed_type*> seed_component;

          //get the graph cc
          std::vector<Motif_graph_vertex> component;
          this->get_component(components, component, i, 1);

          //record the position of the connceted component
          this->m_seed_connected_components.push_back(this->m_seeds.size());

          for(typename std::vector<Motif_graph_vertex>::iterator v_it = component.begin();
              v_it != component.end();
              v_it++)
            {

              Motif_graph_vertex u = *v_it;
              Motif_graph_vertex v = this->m_pairings[u];

              //initialize the seed 
              this->m_seeds.push_back(Seed_type());


              //get the associated motifs
              Structure* s1;
              Structure* s2;
              s1 = this->m_motif_graph[u].structural_motif;
              s2 = this->m_motif_graph[v].structural_motif;
              assert(s1->size() == s2->size());

              //record the seed
              for(std::size_t k = 0; k < s1->size(); k++)
                {
                  //get the indices in the full structures
                  unsigned i = resid_to_index_map_1.at((*s1)[k].residue_sequence_number());
                  unsigned j = resid_to_index_map_2.at((*s2)[k].residue_sequence_number());
                  Aligned_pair ij = std::make_pair(i, j);
                  this->m_seeds.back().push_back(std::make_pair(1, ij));
                }
            }
        }

    }


    template <class Structure, class MolecularDistance>
    void
    T_Motif_distance_computer<Structure, MolecularDistance>::
    add_structural_motif(Structure* motif_one, Structure* motif_two)
    {
      //add a vertex for each part of the motif (one for each structure)
      Motif_graph_vertex u = boost::add_vertex(this->m_motif_graph);
      Motif_graph_vertex v = boost::add_vertex(this->m_motif_graph);
      
      //assign the correct parts to each vertex (1 -> first structure, 2 -> second structure)
      this->m_motif_graph[u].part = 1; 
      this->m_motif_graph[v].part = 2;
      
      //add the motifs
      this->m_motif_graph[u].structural_motif = motif_one;
      this->m_motif_graph[v].structural_motif = motif_two;
      
      //compute the motif edge weights (with other vertices in the same parts)
      for(typename Motif_graph_part::iterator it = this->m_part_one.begin();
          it != this->m_part_one.end(); it++)
        {
          unsigned weight = this->compute_weight(*motif_one, *(this->m_motif_graph[*it].structural_motif));
          if(weight > 0)
            boost::add_edge(u, *it, weight, this->m_motif_graph);
        }

      //compute the motif edge weights (with other vertices in the same parts)
      for(typename Motif_graph_part::iterator it = this->m_part_two.begin();
          it != this->m_part_two.end(); it++)
        {
          unsigned weight = this->compute_weight(*motif_two, *(this->m_motif_graph[*it].structural_motif));
          if(weight > 0)
            boost::add_edge(v, *it, weight, this->m_motif_graph);
        }

      //add the edge between the two parts of the same motif
      boost::add_edge(u, v, motif_one->size(), this->m_motif_graph);
      
      //add the vertices to their respective graph parts
      this->m_part_one.push_back(u);
      this->m_part_two.push_back(v);
      
      //add the pairing (for easy access later on)
      this->m_pairings[u] = v;
    }

    template <class Structure, class MolecularDistance>
    unsigned
    T_Motif_distance_computer<Structure, MolecularDistance>::
    compute_weight(const Structure& first_motif, const Structure& second_motif) const
    {
      unsigned intersection = 0;
      for(typename Structure::const_iterator it = first_motif.begin(); it != first_motif.end(); it++)
        for(typename Structure::const_iterator jt = second_motif.begin(); jt != second_motif.end(); jt++)
          if(it->residue_sequence_number() == jt->residue_sequence_number())
            {
              intersection++;
              break;
            }
      return intersection;
    }

    
    template <class Structure, class MolecularDistance>
    double
    T_Motif_distance_computer<Structure, MolecularDistance>::
    compute_distance() 
    {
      unsigned num_vertices = boost::num_vertices(this->m_motif_graph);
      std::vector<unsigned> components(num_vertices);
      this->m_num_components = boost::connected_components(this->m_motif_graph, &components[0]);
      //The amount of residue pairs corresponds to the number of edges in the "flow" graph
      unsigned total_num_edges = 0;
      //initialize the distance
      double distance;
      //The molecular distance computer (typically lRMSD)
      Molecular_distance distance_computer;

      // solve each connected components individually
      for(unsigned i = 0; i < this->m_num_components; i++)
        {
          //get the graph cc
          std::vector<Motif_graph_vertex> component;
          //prepare the conformations for the lRMSD computation
          std::vector<Conformation> conformations;
          //Atom coordinates
          std::vector<double> coord_one, coord_two;

          //Get the connected component and build a spanning tree
          // For the moment we operate under the principle that all vertices of a connected
          // component should be taken... If U is paired to V, U' is paired to V', 
          // U is connected to U' but V is not connected to V' we still consider all these vertices
          // in the comparison
          this->get_component(components, component, i, 1);

          //To track component statistics
          this->m_component_statistics.push_back(Component_statistics());

          //To track redundant edges
          std::set<std::pair<unsigned, unsigned> > alignment_edges; 

          //we need the local amount of edges
          //(to reverse a part of the lRMSD computation)
          unsigned num_edges = 0;
          for(typename std::vector<Motif_graph_vertex>::iterator v_it = component.begin();
              v_it != component.end();
              v_it++)
            {
              Motif_graph_vertex u = *v_it;
              Motif_graph_vertex v = this->m_pairings[u];

              // record the coordinates of involved residues but avoid edge rendundancies
              for(std::size_t i = 0; i < (this->m_motif_graph[u].structural_motif)->size(); i++)
                {
                  std::pair<unsigned, unsigned> aligned_pair = std::make_pair((*this->m_motif_graph[u].structural_motif)[i].residue_sequence_number(),
                                                                              (*this->m_motif_graph[v].structural_motif)[i].residue_sequence_number());

                  if(alignment_edges.find(aligned_pair) != alignment_edges.end())
                    continue;

                  //update the number of edges
                  num_edges++;

                  //track the edge
                  alignment_edges.insert(aligned_pair);

                  //update conformations
                  coord_one.push_back((*this->m_motif_graph[u].structural_motif)[i].x());
                  coord_one.push_back((*this->m_motif_graph[u].structural_motif)[i].y());
                  coord_one.push_back((*this->m_motif_graph[u].structural_motif)[i].z());

                  coord_two.push_back((*this->m_motif_graph[v].structural_motif)[i].x());
                  coord_two.push_back((*this->m_motif_graph[v].structural_motif)[i].y());
                  coord_two.push_back((*this->m_motif_graph[v].structural_motif)[i].z());

                  //update statistics
                  (this->m_component_statistics.back().residues_one).insert(aligned_pair.first);
                  (this->m_component_statistics.back().residues_two).insert(aligned_pair.second);
                }

              // this->copy_coordinates((this->m_motif_graph[u].structural_motif)->begin(),
              //                        (this->m_motif_graph[u].structural_motif)->end(),
              //                        std::back_inserter(coord_one));
              // this->copy_coordinates((this->m_motif_graph[v].structural_motif)->begin(),
              //                        (this->m_motif_graph[v].structural_motif)->end(),
              //                        std::back_inserter(coord_two));

              //update the residues for component statistics
              // for(typename Structure::iterator s_it = (this->m_motif_graph[u].structural_motif)->begin();
              //     s_it != (this->m_motif_graph[u].structural_motif)->end();
              //     s_it++)
              //   (this->m_component_statistics.back().residues_one).insert(s_it->residue_sequence_number());

              // for(typename Structure::iterator s_it = (this->m_motif_graph[v].structural_motif)->begin();
              //     s_it != (this->m_motif_graph[v].structural_motif)->end();
              //     s_it++)
              //   (this->m_component_statistics.back().residues_two).insert(s_it->residue_sequence_number());

              //update number of edges
              //num_edges += (this->m_motif_graph[u].structural_motif)->size();
            }
          total_num_edges += num_edges;

          //ready the conformations
          conformations.push_back(Conformation(coord_one.size(), coord_one.begin(), coord_one.end()));
          conformations.push_back(Conformation(coord_two.size(), coord_two.begin(), coord_two.end()));

          //compute the part of the distance
          double lrmsd = distance_computer(conformations[0], conformations[1]);
          distance += (lrmsd * lrmsd * num_edges);

          //record component statistics
          this->m_component_statistics.back().component_lrmsd = lrmsd;
          this->m_component_statistics.back().component_num_edges = num_edges;
        }

            //return the final distance
      return std::sqrt(distance / total_num_edges);
    }

    template <class Structure, class MolecularDistance>
    void
    T_Motif_distance_computer<Structure, MolecularDistance>::
    get_component(const std::vector<unsigned>& components, std::vector<Motif_graph_vertex>& component, unsigned component_index, unsigned graph_part) const
    {
      typename boost::graph_traits <Motif_graph>::vertex_iterator vi, vend;
      boost::tie(vi, vend) = boost::vertices(this->m_motif_graph);

      for(; vi != vend; vi++)
        if(components[*vi] == component_index & this->m_motif_graph[*vi].part == graph_part)
          component.push_back(*vi);
    }

    template <class Structure, class MolecularDistance>
    template <class InputIterator, class OutputIterator>
    OutputIterator
    T_Motif_distance_computer<Structure, MolecularDistance>::
    copy_coordinates(InputIterator begin,
                     InputIterator end,
                     OutputIterator out) const
    {
      for(InputIterator it = begin; it != end; it++)
        {
          *out = it->x();
          out++;
          *out = it->y();
          out++;
          *out = it->z();
          out++;
        }
      return out;
    };

    template <class Structure, class MolecularDistance>
    template <class Archive>
    void 
    T_Motif_distance_computer<Structure, MolecularDistance>::
    serialize(Archive& ar, const unsigned BOOST_PFTO int version)
    {
      ar & boost::serialization::make_nvp("num_components", this->m_num_components);
      for(typename std::vector<Component_statistics>::iterator it = this->m_component_statistics.begin();
          it != this->m_component_statistics.end();
          it++)
        ar & boost::serialization::make_nvp("component", *it);
    };


  }//end namespace Modules

}//end namespace SBL





#endif
