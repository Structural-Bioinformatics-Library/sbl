// Copyright (c) 2008-2016 Inria Sophia Antipolis - Méditerranée (France).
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
#ifndef  _SBL_CADS_EARTH_MOVER_DISTANCE_VERTICES_ACCESSOR_GRAPH_HPP_
#define  _SBL_CADS_EARTH_MOVER_DISTANCE_VERTICES_ACCESSOR_GRAPH_HPP_

/**
   \file Earth_mover_distance_vertices_accessor_graph.hpp

   \brief EMD vertices accessor where the container is a boost graph of pairs (point, mass)

   \author Frederic Cazals and Tom Dreyfus
*/


#include <vector>
#include <boost/graph/adjacency_list.hpp>
#include <boost/graph/graph_traits.hpp>

namespace SBL
{
  namespace CADS
  {  
    
    //List of classes
    template <class VertexType, class MassType> class T_Earth_mover_distance_vertices_accessor_graph;

    /**
       \sbl_add_package_main_class{Earth_mover_distance,T_Earth_mover_distance_vertices_accessor_graph,
       Accessors for weighted vertices stored in a boost graph,

       \details 

       Accessors for weighted vertices stored in a boost graph.
       
       \tparam VertexType Representation of a vertex in the algorithm (e.g a 2D point in a geometrical case)

       \tparam MassType Representation of the number type used for the weight of the vertex.

       }
    */
    template <class VertexType, class MassType>
    class T_Earth_mover_distance_vertices_accessor_graph
    {
    public:

      typedef T_Earth_mover_distance_vertices_accessor_graph<VertexType, MassType> Self;

      typedef std::pair<VertexType, MassType>                      Weighted_vertex;

      typedef boost::adjacency_list<boost::vecS, boost::vecS,
				    boost::undirectedS,
				    Weighted_vertex>               Vertices_container;
  
      typedef VertexType                                           Vertex_value;

      typedef MassType                                             FT;

      typedef boost::graph_traits<Vertices_container>              Graph_traits;
      
      typedef typename Graph_traits::vertex_descriptor             Vertex_rep;
  
      typedef typename Graph_traits::vertex_iterator               Vertices_iterator;
      
      typedef typename Graph_traits::adjacency_iterator            Adjacent_vertices_iterator;

      typedef unsigned                                             Index_type;
  
      static inline unsigned get_number_of_vertices(const Vertices_container& C){return boost::num_vertices(C);}
  
      static inline unsigned get_number_of_edges(const Vertices_container& C){return boost::num_edges(C);}
  
      static inline Vertices_iterator vertices_begin(const Vertices_container& C){return boost::vertices(C).first;}
  
      static inline Vertices_iterator vertices_end(const Vertices_container& C){return boost::vertices(C).second;}
  
      static inline Adjacent_vertices_iterator vertices_begin(const Vertices_container& C, Vertex_rep v){return boost::adjacent_vertices(v, C).first;}
  
      static inline Adjacent_vertices_iterator vertices_end(const Vertices_container& C, Vertex_rep v){return boost::adjacent_vertices(v, C).second;}
  
      static inline bool are_adjacent(const Vertices_container& C, Vertex_rep u, Vertex_rep v){return boost::edge(u, v, C).second;}
      
      static inline Index_type get_index(const Vertices_container& C, Vertex_rep v){return v;}
  
      static inline Vertex_rep get_rep(const Vertices_container& C, Index_type i){return i;}
  
      static inline const Vertex_value& get_value(const Vertices_container& C, Vertex_rep v){return C[v].first;}

      static inline void set_mass(Vertices_container& C, Vertex_rep v, const FT& mass){C[v].second = mass;}

      //WARNING : get_mass here represents the static mass and cannot
      //be moved, as opposed to the old implementation. In future
      //implementation, the moving mass is stored internally to the
      //algorithm.
      static inline const FT& get_mass(const Vertices_container& C, Vertex_rep v){return C[v].second;}  
    };//end class T_Earth_mover_distance_vertices_accessor_graph
  
  }//end namespace CADS

}//end namespace SBL


#endif
