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
#ifndef _SBL_IO_DIRECTED_ACYCLIC_GRAPH_SERIALIZE_HPP_
#define _SBL_IO_DIRECTED_ACYCLIC_GRAPH_SERIALIZE_HPP_

/**
   \file Directed_acyclic_graph_serialize.hpp
   \brief Serialization of the directed acyclic graph.
   \author Frederic Cazals and Tom Dreyfus
   \details
   <b>Namespace</b>: boost/serialization\n

   <b>Dependency level</b>: 1\n
 
   <b>Dependency list</b> : \n

   \li SBL/CADS/Directed_acyclic_graph.hpp
 
   <b>External Dependency list</b> : 

   \li boost/graph

   \li boost/serialize
*/

#ifndef _SBL_CADS_DIRECTED_ACYCLIC_GRAPH_HPP_
#include <SBL/CADS/Directed_acyclic_graph.hpp>
#endif

#ifndef _BOOST_GRAPH_ADJ_LIST_SERIALIZE_HPP_
#define _BOOST_GRAPH_ADJ_LIST_SERIALIZE_HPP_
#include <boost/graph/adj_list_serialize.hpp>
#endif

namespace boost
{

  namespace serialization
  {

    template <class Archive>
    void serialize(Archive& ar, SBL::CADS::Directed_acyclic_graph_default_property& P, const unsigned BOOST_PFTO int version)
    {

    }

    template <class Archive, class VertexProperty, class EdgeProperty>
    void serialize(Archive& ar, SBL::CADS::T_Directed_acyclic_graph<VertexProperty, EdgeProperty>& G, const unsigned BOOST_PFTO int version)
    {
      ar & boost::serialization::make_nvp("graph", G.get_graph());
      ar & boost::serialization::make_nvp("orientation", G.get_orientation());
    }

  }

}

#endif
