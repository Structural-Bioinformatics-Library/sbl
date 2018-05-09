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
//                 Romain Tetley <romain.tetley@inria.fr>
//                
//                
#ifndef _SBL_CSB_FILTRATION_GRAPH_CD_HPP_
#define _SBL_CSB_FILTRATION_GRAPH_CD_HPP_

#ifndef _SBL_CADS_UNION_FIND_HPP_
#include <SBL/CADS/Union_find.hpp>
#endif

/**
   \file Filtration_graph_CD.hpp

   \brief  A class which builds a CD filtration graph from an input ordered set of residue pairs.

   \author Frederic Cazals, Tom Dreyfus and Romain Tetley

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
    template <class Structure> class T_Filtration_graph_CD;

    /**
       \sbl_add_package_internal_class{Structural_motifs,
       \class T_Filtration_graph_CD
     
       \brief Build and represent the filtration of a structure based on the c-alpha rank order.

       \details Build and represent the filtration of a structure based on the c-alpha rank order.
       }
    */
    template <class Structure>
    class T_Filtration_graph_CD
    {

      //Types

    public:

      typedef T_Filtration_graph_CD<Structure>                                         Self;

      //! \brief Representation of a molecular residue.
      //! \details Must provide access to all residue information, notably an iterator over its atoms
      //! and all the usual information (i.e. residue name, sequence number...)
      typedef typename Structure::value_type                                           Residue;

      typedef typename Residue::Atoms_iterator                                         Atoms_iterator;

      // Vertex property for the graph used to represent the contact history map
      typedef boost::property<boost::vertex_name_t, double, Residue>                   Vertex_property;

      // The weights correspond to the rank of the processed edge (in the score ordering)
      typedef boost::property<boost::edge_weight_t, unsigned>                          Edge_weight_property;

      //! Graph used to represent the contact history map
      typedef boost::adjacency_list<boost::vecS, 
                                    boost::vecS, 
                                    boost::undirectedS, 
                                    Vertex_property,
                                    Edge_weight_property>                              Filtration_graph;

      typedef typename boost::graph_traits<Filtration_graph>::vertex_descriptor        Filtration_graph_vertex;

      typedef typename std::map<unsigned, Filtration_graph_vertex>                     Resnum_to_graph_vertices_map;

      typedef SBL::CADS::Union_find_default                                            Union_find;

      typedef typename std::pair<unsigned, unsigned>                                   Residue_pair;

      //Residue pairs of the first structure ordered according to their distance difference score
      typedef std::vector<std::pair<double, Residue_pair> >                            Ordered_residue_pairs;

      //! @}
      //! \name Attributes
      //! @{

    private:

      //! The processed structure
      Structure*                                                        m_struct;

      //! The Rigid components graph
      Filtration_graph*                                              m_filtration_graph;

      //! The ordered residue pairs (to add edges in the graph in the correct order)
      Ordered_residue_pairs                                             m_ordered_residue_pairs;

      //! The union find to keep track of the connected components and know when to stop building the graph
      Union_find                                                        m_union_find;

      //! \cond INTERNAL_PUBLIC_METHODS

      //! @}
      //! \name Constructors / Destructors
      //! @{
  
    public:
  
      //! Constructs the module with default parameters, and no input / output..
      inline T_Filtration_graph_CD(void);
  
      //! Constructs the module by cloning the parameters but not the input / output.
      inline T_Filtration_graph_CD(const Self& other);

      //! Destructor
      inline ~T_Filtration_graph_CD(void);
  
      //! \endcond

      //! @}
      //! \name Input Accessors
      //! @{

      inline Structure*& get_structure(void) {return this->m_struct; }

      inline Ordered_residue_pairs& get_ordered_residue_pairs(void) {return this->m_ordered_residue_pairs; }

      inline bool is_ready(void)const {return !this->m_ordered_residue_pairs.empty(); }

      //! @}
      //! \name Output Accessors
      //! @{

      inline Filtration_graph*& get_graph(void) {return this->m_filtration_graph; }

      //! @}
      //! \name Internal Methods
      //! @{

      inline void statistics(std::ostream& out);

      inline void build_graph(bool use_scores);

    };//end class T_Filtration_graph_CD_module

    //Implementation

    //! \cond INTERNAL_PUBLIC_METHODS

    template <class Structure>
    T_Filtration_graph_CD<Structure>::
    T_Filtration_graph_CD(void)
    {
      this->m_filtration_graph = new Filtration_graph();
    };

    template <class Structure>
    T_Filtration_graph_CD<Structure>::
    T_Filtration_graph_CD(const Self& other)
    {
      this->m_filtration_graph = new Filtration_graph();
    };

    template <class Structure>
    T_Filtration_graph_CD<Structure>::
    ~T_Filtration_graph_CD(void)
    {
      delete this->m_filtration_graph;
    };

    //! \endcond
    
    template <class Structure>
    void
    T_Filtration_graph_CD<Structure>::
    statistics(std::ostream& out)
    {
      out << "Number of residues: " << m_struct->size() << std::endl;
      out << "Number of contacts: " << boost::num_edges(*m_filtration_graph) << std::endl;
    };

    template <class Structure>
    void
    T_Filtration_graph_CD<Structure>::
    build_graph(bool use_scores){

      assert(!this->m_ordered_residue_pairs.empty());

      Resnum_to_graph_vertices_map vertices_map;

      //add one set and one vertex for each residue in the structure
      for(typename Structure::iterator r_it = this->m_struct->begin(); r_it != this->m_struct->end(); r_it++)
        {
          Filtration_graph_vertex v = boost::add_vertex(*this->m_filtration_graph);
          this->m_union_find.make_set();

          //store the residue as a vertex property and keep track of its corresponding vertex (with the resnum map)
          (*this->m_filtration_graph)[v] = *r_it;
          vertices_map[r_it->residue_sequence_number()] = v;
        }

      unsigned score_rank = 1;
      for(std::size_t index = 0; index < this->m_ordered_residue_pairs.size(); index ++){

        //all the rigid components are now connected in the union find, break
        if(this->m_union_find.get_number_of_independent_sets() == 1)
          break;

        //Here i and j are the residue sequence numbers of their corresponding residues
        int i = this->m_ordered_residue_pairs[index].second.first;
        int j = this->m_ordered_residue_pairs[index].second.second;
        double score = this->m_ordered_residue_pairs[index].first;

        //they should of course be different (since the ordering is based on pairwise distances)
        assert(i != j);

        //get the corresonding vertices
        Filtration_graph_vertex u = vertices_map.at(i);
        Filtration_graph_vertex v = vertices_map.at(j);

        //the edge should not have already been added!
        assert(!boost::edge(u, v, *this->m_filtration_graph).second);

        //we add the corresponding edge with the current score rank as an edge weight
        //unless the two current edges are already in the same set...
        if(this->m_union_find.find_set(this->m_union_find[u]) == this->m_union_find.find_set(this->m_union_find[v]))
          continue;

        if(use_scores)
          boost::add_edge(u, v, score, *this->m_filtration_graph);
        else
          boost::add_edge(u, v, score_rank, *this->m_filtration_graph);

        //we do a union of the corresponding sets
        this->m_union_find.union_sets(this->m_union_find[u], this->m_union_find[v]);
        score_rank++;
      }
    };

  }//end namespace CSB
}//end namespace SBL




#endif
