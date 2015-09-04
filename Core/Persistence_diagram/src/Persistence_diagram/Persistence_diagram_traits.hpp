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
#ifndef _PERSISTENCE_DIAGRAM_TRAITS_HPP_
#define _PERSISTENCE_DIAGRAM_TRAITS_HPP_

#ifndef _STL_UTILITY_
#define _STL_UTILITY_
#include <utility>
#endif

#ifndef _SBL_IO_DISCONNECTIVITY_FOREST_VIEWER_EPS_HPP_
#include <SBL/IO/Disconnectivity_forest_viewer_eps.hpp>
#endif

#ifndef _SBL_IO_DISCONNECTIVITY_FOREST_EMBEDDER_HPP_
#include <SBL/IO/Disconnectivity_forest_embedder.hpp>
#endif

//List of classes
template <class NumberType, class IndexType, template <class G> class TDisconnectivityForestEmbedder,
	  template <class G, class DisconnectivityForestEmbedder> class TDisconnectivityForestViewer>
struct T_Persistence_diagram_traits;

template <class NumberType, class IndexType,
	  template <class G> class TDisconnectivityForestEmbedder = SBL::IO::T_Disconnectivity_forest_embedder,
	  template <class G, class DisconnectivityForestEmbedder> class TDisconnectivityForestViewer = SBL::IO::T_Disconnectivity_forest_viewer_eps>
struct T_Persistence_diagram_traits
{

  typedef IndexType                                                          Index_type;

  typedef NumberType                                                         FT;

  typedef std::pair<Index_type, Index_type>                                  Edge;

  typedef std::pair<FT, IndexType>                                           Weighted_vertex;

  typedef std::pair<FT, Edge>                                                Weighted_edge;

  typedef boost::adjacency_list<boost::vecS, boost::vecS, 
				boost::bidirectionalS, Index_type, 
				boost::property<boost::edge_weight_t, FT> >  Graph;

  typedef boost::adjacency_list<boost::vecS, boost::vecS, 
				boost::bidirectionalS, FT>                   Simplified_graph;

  typedef TDisconnectivityForestEmbedder<Simplified_graph>                   Disconnectivity_forest_embedder;

  typedef TDisconnectivityForestViewer<Simplified_graph, 
				       Disconnectivity_forest_embedder>      Disconnectivity_forest_viewer;

};//end Persistence_diagram_traits


#ifndef _STL_IOSTREAM_
#define _STL_IOSTREAM_
#include <iostream>
#endif

namespace std
{
  template <class T>
  std::ostream& operator<<(std::ostream& out, const std::pair<T, T>& pair)
  {
    out << pair.first << " " << pair.second;
    return out;
  }
}

#endif
