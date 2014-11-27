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
#ifndef _SBL_IO_DIRECTED_ACYCLIC_GRAPH_WITH_LAYERS_SERIALIZE_HPP_
#define _SBL_IO_DIRECTED_ACYCLIC_GRAPH_WITH_LAYERS_SERIALIZE_HPP_

/**
   \file Directed_acyclic_graph_with_layers_serialize.hpp
   \brief Serialization of the directed acyclic graph with layers.
   \author Frederic Cazals and Tom Dreyfus
   \details
   <b>Namespace</b>: boost/serialization\n

   <b>Dependency level</b>: 2\n
 
   <b>Dependency list</b> : \n

   \li SBL/CADS/Directed_acyclic_graph_with_layers.hpp

   \li SBL/CADS/Directed_acyclic_graph_serialize.hpp
*/

#ifndef _SBL_CADS_DIRECTED_ACYCLIC_GRAPH_WITH_LAYERS_HPP_
#include <SBL/CADS/Directed_acyclic_graph_with_layers.hpp>
#endif

#ifndef _SBL_IO_DIRECTED_ACYCLIC_GRAPH_SERIALIZE_HPP_
#include <SBL/IO/Directed_acyclic_graph_serialize.hpp>
#endif

namespace boost
{

  namespace serialization
  {

    template <class Archive, class VertexProperty, class EdgeProperty>
    void serialize(Archive& ar, SBL::CADS::T_Directed_acyclic_graph_with_layers<VertexProperty, EdgeProperty>& G, const unsigned BOOST_PFTO int version)
    {
      boost::serialization::serialize(ar, 
				      boost::serialization::base_object<typename SBL::CADS::T_Directed_acyclic_graph_with_layers<VertexProperty, EdgeProperty>::Base>(G),
				      version);
      for(typename boost::graph_traits<typename SBL::CADS::T_Directed_acyclic_graph_with_layers<VertexProperty, EdgeProperty>::Graph>::vertex_iterator
	    it = boost::vertices(G.get_graph()).first; it != boost::vertices(G.get_graph()).second; it++)
	{
	  unsigned h;
	  if(G.has_height(*it))
	    h = G.get_height(*it);
	  ar & boost::serialization::make_nvp("height", h);
	  if(!G.has_height(*it))
	    G.set_height(*it, h);
	}
    }

  }

}

#endif
