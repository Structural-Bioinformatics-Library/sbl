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
#ifndef _SBL_CADS_ELEVATED_GRAPH_TRAITS_HPP_
#define _SBL_CADS_ELEVATED_GRAPH_TRAITS_HPP_

/**
   \file Elevated_graph_traits.hpp
   \brief Traits class defining a boost graph and a function elevating the graph.
   \author Tom Dreyfus
   \details
   <b>Namespace</b>: CADS\n

   <b>Dependency level</b>: 0\n
 
   <b>Dependency list</b> : None\n
 
   <b>External Dependency list</b> : None
*/

#ifndef BOOST_NO_HASH
#define BOOST_NO_HASH
#endif

#ifndef _BOOST_GRAPH_ADJACENCY_LIST_HPP_
#define _BOOST_GRAPH_ADJACENCY_LIST_HPP_
#include <boost/graph/adjacency_list.hpp>
#endif

namespace SBL
{

  namespace CADS
  {

    //List of classes
    template<class Function>
    struct T_Elevated_graph_function;
    template<class Function>
    struct T_Elevated_weighted_graph_function;
    template<class VertexProperty, class Function, class EdgeProperty>
    class T_Elevated_graph_traits;
    template<class VertexProperty, class Function, class EdgeProperty>
    class T_Elevated_weighted_graph_traits;


    /**
       \addPackageComponent{Elevated_graph_traits,
       \class T_Elevated_graph_function
     
       \brief Function taking a vertex or an edge edge and returning the value of the vertex or edge.

       \tparam Function takes a VertexProperty and returns a value. 
       }
    */
    template<class Function>
    struct T_Elevated_graph_function
    {

      //Types

    public:

      typedef T_Elevated_graph_function<Function>                           Self;

      typedef typename Function::FT                                         FT;

      //Attributes

    private:

      Function*    m_function;

      bool         m_is_internal_function;

      //Constructors / Destructors

    public:

      inline T_Elevated_graph_function(void);

      inline T_Elevated_graph_function(Function& function);

      inline ~T_Elevated_graph_function(void);

      //Functors

    public:

      template <class Graph>
      inline FT operator()(typename boost::graph_traits<Graph>::vertex_descriptor v, const Graph& G)const;

      template <class Graph>
      inline FT operator()(typename boost::graph_traits<Graph>::edge_descriptor e, const Graph& G)const;
      
    };//end T_Elevated_graph_function

    /**
       \addPackageComponent{Elevated_graph_traits,
       \class T_Elevated_weighted_graph_function
     
       \brief Function taking a vertex or an edge edge and returning the value of the vertex or edge.

       \tparam Function takes a VertexProperty and returns a value. 
       }
    */
    template<class Function>
    struct T_Elevated_weighted_graph_function
    {

      //Types

    public:

      typedef T_Elevated_weighted_graph_function<Function>                  Self;

      typedef typename Function::FT                                         FT;

      //Attributes

    private:

      Function*    m_function;

      bool         m_is_internal_function;

      bool         m_is_normalized;

      //Constructors / Destructors

    public:

      inline T_Elevated_weighted_graph_function(bool is_normalized = false);

      inline T_Elevated_weighted_graph_function(Function& function, bool is_normalized = false);

      inline ~T_Elevated_weighted_graph_function(void);

      //Functors

    public:

      template <class Graph>
      inline FT operator()(typename boost::graph_traits<Graph>::vertex_descriptor v, const Graph& G)const;

      template <class Graph>
      inline FT operator()(typename boost::graph_traits<Graph>::edge_descriptor e, const Graph& G)const;

      //Parameters

    public:

      inline bool is_normalized(void)const;

      inline void set_is_normalized(bool b);
      
    };//end T_Elevated_weighted_graph_function

    /**
       \addPackageComponent{Elevated_graph_traits,
       \class T_Elevated_graph_traits
     
       \brief Graph with a function elevating the vertices.

       \details It defines in particular an index used in Union-Find for
       identifying this vertex. 

       \tparam Function takes a VertexProperty and returns a value. 

     
       }
    */
    template<class VertexProperty, class Function, class EdgeProperty = boost::no_property>
    class T_Elevated_graph_traits
    {
    
      //Types

    public:

      typedef T_Elevated_graph_traits<VertexProperty, Function, EdgeProperty>    Self;

      typedef boost::adjacency_list<boost::vecS, boost::vecS,
				    boost::undirectedS, 
				    VertexProperty, EdgeProperty>               Graph;


      typedef T_Elevated_graph_function<Function>                               Elevated_graph_function;

    };//end class T_Elevated_graph_traits

    /**
       \addPackageComponent{Elevated_graph_traits,
       \class T_Elevated_weighted_graph_traits
     
       \brief Graph with a function elevating the vertices.

       \details It defines in particular an index used in Union-Find for
       identifying this vertex. 

       \tparam Function takes a VertexProperty and returns a value. 

     
       }
    */
    template<class VertexProperty, class Function, class EdgeProperty = boost::property<boost::edge_weight_t, typename Function::FT> >
    class T_Elevated_weighted_graph_traits
    {
    
      //Types

    public:

      typedef T_Elevated_weighted_graph_traits<VertexProperty, Function, EdgeProperty> Self;

      typedef boost::adjacency_list<boost::vecS, boost::vecS,
				    boost::undirectedS, 
				    VertexProperty, EdgeProperty>                      Graph;


      typedef T_Elevated_weighted_graph_function<Function>                             Elevated_graph_function;

    };//end class T_Elevated_weighted_graph_traits

    //Implementation

    template<class Function>
    T_Elevated_graph_function<Function>::
    T_Elevated_graph_function(void) 
      : m_function(new Function()),
	m_is_internal_function(true)
    { 
    }

    template<class Function>
    T_Elevated_graph_function<Function>::
    T_Elevated_graph_function(Function& function) 
      : m_function(&function),
	m_is_internal_function(false)
    { 
    }

    template<class Function>
    T_Elevated_graph_function<Function>::
    ~T_Elevated_graph_function(void) 
    { 
      if(this->m_is_internal_function)
	delete this->m_function;
    }

    template<class Function>
    template<class Graph>
    typename T_Elevated_graph_function<Function>::FT
    T_Elevated_graph_function<Function>::
    operator()(typename boost::graph_traits<Graph>::vertex_descriptor v, const Graph& G)const
    { 
      return (*this->m_function)(G[v]);
    }

    template<class Function>
    template<class Graph>
    typename T_Elevated_graph_function<Function>::FT
    T_Elevated_graph_function<Function>::
    operator()(typename boost::graph_traits<Graph>::edge_descriptor e, const Graph& G)const
    { 
      return (*this)(boost::target(e, G), G) - (*this)(boost::source(e, G), G);
    }

    template<class Function>
    T_Elevated_weighted_graph_function<Function>::
    T_Elevated_weighted_graph_function(bool is_normalized) 
      : m_function(new Function()),
	m_is_internal_function(true),
	m_is_normalized(is_normalized)
    { 
    }

    template<class Function>
    T_Elevated_weighted_graph_function<Function>::
    T_Elevated_weighted_graph_function(Function& function, bool is_normalized) 
      : m_function(&function),
	m_is_internal_function(false),
	m_is_normalized(is_normalized)
    { 
    }

    template<class Function>
    T_Elevated_weighted_graph_function<Function>::
    ~T_Elevated_weighted_graph_function(void) 
    { 
      if(this->m_is_internal_function)
	delete this->m_function;
    }

    template<class Function>
    template<class Graph>
    typename T_Elevated_weighted_graph_function<Function>::FT
    T_Elevated_weighted_graph_function<Function>::
    operator()(typename boost::graph_traits<Graph>::vertex_descriptor v, const Graph& G)const
    { 
      return (*this->m_function)(G[v]);
    }

    template<class Function>
    template<class Graph>
    typename T_Elevated_weighted_graph_function<Function>::FT
    T_Elevated_weighted_graph_function<Function>::
    operator()(typename boost::graph_traits<Graph>::edge_descriptor e, const Graph& G)const
    { 
      if(this->m_is_normalized)
	return
	  ((*this)(boost::target(e, G), G) - (*this)(boost::source(e, G), G)) / 
	  boost::get(boost::edge_weight, G, e);
      else
	return (*this)(boost::target(e, G), G) - (*this)(boost::source(e, G), G);
    }

    template<class Function>
    bool
    T_Elevated_weighted_graph_function<Function>::
    is_normalized(void)const
    { 
      return this->m_is_normalized;
    }


    template<class Function>
    void
    T_Elevated_weighted_graph_function<Function>::
    set_is_normalized(bool b)
    { 
      this->m_is_normalized = b;
    }

  }//end namespace CADS

}//end namespace SBL

#endif
