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
#ifndef _SBL_GT_BETTI_NUMBERS_1_HPP_
#define _SBL_GT_BETTI_NUMBERS_1_HPP_

/** \file Betti_numbers_1.hpp
   \brief Compute the Betti numbers of a Graph.
   \author Tom Dreyfus
   \details 
   <b>Namespace</b>: GT\n

   <b>Dependency level</b>: 1\n
 
   <b>Dependency list</b> :

   \li SBL/CADS/Union_find.hpp
 
   <b>External Dependency list</b> : None

*/

#ifndef _STL_ASSERT_H_
#define _STL_ASSERT_H_
#include <assert.h>
#endif

#ifndef _STL_UTILITY_
#define _STL_UTILITY_
#include <utility>
#endif

#ifndef _BOOST_GRAPH_ADJACENCY_LIST_HPP_
#define _BOOST_GRAPH_ADJACENCY_LIST_HPP_
#include <boost/graph/adjacency_list.hpp>
#endif

#ifndef _BOOST_TUPLE_TUPLE_HPP_
#define _BOOST_TUPLE_TUPLE_HPP_
#include <boost/tuple/tuple.hpp>
#endif

#ifndef _SBL_CADS_UNION_FIND_HPP_
#include <SBL/CADS/Union_find.hpp>
#endif

namespace SBL
{
  
  namespace GT
  {

    //List of classes
    template <class GraphType>  class T_Betti_numbers_1;
    
    /**
       \sbl_add_package_main_class{Betti_numbers, T_Betti_numbers_1,
       Compute the Betti numbers of a Graph.,

       \tparam GraphType A Model of a Boost graph.
       }
     
    */
    template<class GraphType>
    class T_Betti_numbers_1
    {
      
    public:

      typedef T_Betti_numbers_1 <GraphType>            Self;

      //! Boost tuple (Betti_0, Betti_1)
      typedef boost::tuple<unsigned, unsigned>         result_type;

    private:

      typedef SBL::CADS::Union_find_default            Union_find;

      typedef boost::graph_traits<GraphType>           Graph_traits;

      typedef typename Graph_traits::vertex_iterator   Vertices_iterator;

      typedef typename Graph_traits::edge_iterator     Edges_iterator;

      //! \name Functors
      //! @{

    public:

      //! \brief Returns the Betti numbers of G as a tuple.
      inline result_type operator()(const GraphType& G)const;

      //! @}
    
    };//end class T_Betti_numbers_1
    
    //Implementation

    template <class GraphType>  
    typename T_Betti_numbers_1<GraphType>::result_type
    T_Betti_numbers_1<GraphType>::operator()(const GraphType& G)const
    {
      result_type res(0, 0);
      
      std::map<typename boost::graph_traits<GraphType>::vertex_descriptor, unsigned> indices;
      Union_find union_find;
      
      Vertices_iterator vitb = boost::vertices(G).first,  vite = boost::vertices(G).second;
      Edges_iterator eitb = boost::edges(G).first,  eite = boost::edges(G).second;

      /*
      unsigned num_vertices = boost::num_vertices(G); // or std::distance(vitb, vite);
      unsigned num_edges = boost::num_edges(G); // or std::distance(eitb, eite);
      std::cerr << "\nNum vertices and edges:" << num_vertices << " " << num_edges << "\n";
      */

      for(; vitb != vite; vitb++)
	indices[*vitb] = union_find.make_set()->get_union_find_index();

      for(; eitb != eite; eitb++)
	if(union_find.find_set(union_find[indices[boost::source(*eitb, G)] ]) == 
	   union_find.find_set(union_find[indices[boost::target(*eitb, G)] ]))
	  res.get<1>()++;
	else
	  union_find.union_sets(union_find[indices[boost::source(*eitb, G)] ], 
				union_find[indices[boost::target(*eitb, G)] ]);
      
      res.get<0>() = union_find.get_number_of_independent_sets();
      return res;
    }

  }//end namespace GT

}//end namespace SBL

#endif
