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
//                 Christine Roth <christine.roth@inria.fr>
//                
//                
#ifndef _SBL_GT_MORSE_THEORY_BASED_WATERSHED_TRANSFORM_HPP_
#define _SBL_GT_MORSE_THEORY_BASED_WATERSHED_TRANSFORM_HPP_

/**
   \file Morse_theory_based_watershed_transform.hpp
   \brief Algorithm computing the persistences and clustering of an input graph.
   \author F. Cazals and T. Dreyfus and C. Roth
   \details
   <b>Namespace</b>: GT\n

   <b>Dependency level</b>: 1\n
 
   <b>Dependency list</b> : \n

   \li SBL/CADS/Union_find.hpp
 
   <b>External Dependency list</b> : None
*/

#include<map>

#include<set>

#include <algorithm>

#include <SBL/CADS/Union_find.hpp>

#include <boost/iterator/transform_iterator.hpp>

#include <boost/function.hpp>

#include <boost/graph/adjacency_list.hpp>

namespace SBL
{ 

  namespace GT
  { 

    //Morse_theory_based_coalescence_forest -> Morse_theory_based_coalescence_forest

    //Vertex_set_partition -> Vertex_set_partition

    //List of classes
    template <class Vertex>
    class T_Vertex_set_partition;
    template <class Vertex, class FT, class Container>
    class T_Persistence_diagram;
    template <class Vertex, class GetAdjacentVertices, class GetHeight>
    class T_Morse_theory_based_watershed_transform;
  
    template <class Vertex>
    class T_Vertex_set_partition : public SBL::CADS::T_Union_find_contains_with_map<Vertex> 
    {
    public:

      typedef SBL::CADS::T_Union_find_contains_with_map<Vertex>  Base;

      class Get_vertex_from_vertex
      {
      public:
	typedef Vertex result_type;
	inline Vertex operator()(const typename Base::Vertex* v)const
	{
	  return v->data();
	}
      };
      typedef boost::transform_iterator<Get_vertex_from_vertex, typename Base::Leaders_iterator>             Anchors_iterator;
      typedef boost::transform_iterator< Get_vertex_from_vertex, typename Base::Independent_set_iterator>    Partition_iterator;

      inline unsigned get_number_of_partitions(void)const
      {
	return Base::get_number_of_independent_sets();
      }

      inline unsigned get_size_of_partition(const Vertex& u)const
      {
	return Base::get_size_of_independent_set(Base::find_set(Base::find_vertex(u)));
      }
	
      inline Anchors_iterator anchors_begin(void)
      {
	return Anchors_iterator(Base::leaders_begin(), Get_vertex_from_vertex());
      }
	
      inline Anchors_iterator anchors_end(void)
      {
	return Anchors_iterator(Base::leaders_end(), Get_vertex_from_vertex());
      }
	
      inline Partition_iterator partition_begin(const Vertex& u)
      {
	return Partition_iterator(Base::independent_set_begin(Base::find_set(Base::find_vertex(u))), Get_vertex_from_vertex());
      }
	
      inline Partition_iterator partition_end(const Vertex& u)
      {
	return Partition_iterator(Base::independent_set_end(Base::find_set(Base::find_vertex(u))), Get_vertex_from_vertex());
      }
	
    };

    template <class Vertex, class FT, class Container = std::vector<std::pair<FT, FT> > >
    class T_Persistence_diagram : public Container
    {
    public:
      typedef Container                           Base;
      typedef boost::function1<FT, Vertex>        Height_function;
    private:
      Height_function m_get_height;
    public:
      inline T_Persistence_diagram(const Height_function& get_height)
	: Base(),
	  m_get_height(get_height)
      {
      }
      inline typename Base::iterator insert(typename Base::iterator position, const std::pair<Vertex, Vertex>& val)
      {
	return Base::insert(position, std::make_pair(this->m_get_height(val.first), this->m_get_height(val.second)));
      }
    };


    /**
       \addPackageComponent{Morse_theory_based_watershed_transform, T_Morse_theory_based_watershed_transform,
       Algorithm computing the persistences and partitioning of an input graph.,

       \details 

       \tparam Vertex Type of the vertex of the input graph.

       \tparam GetAdjacentVertices Functor returning a list of the adjacent vertices of an input vertex.

       }
    */
    template <class Vertex, class GetAdjacentVertices, class GetHeight>
    class T_Morse_theory_based_watershed_transform
    {

      //Types

    public:

      typedef T_Morse_theory_based_watershed_transform<Vertex, GetAdjacentVertices, GetHeight>  Self;

      typedef GetAdjacentVertices                                                               Get_adjacent_vertices;

      typedef GetHeight                                                                         Get_height;

      typedef typename GetHeight::FT                                                            FT;

      typedef T_Vertex_set_partition<Vertex>                                                          Vertex_set_partition;

      //Different data structures for recording the output
      //persistences, from a simple container of pairs of vertices, to
      //a container of intervals defined by pairs of vertices, passing
      //through a sorted set of pairs of vertices sorted by interval
      //size:
      typedef std::vector<std::pair<Vertex, Vertex> >                                           Persistent_vertices_vector;

      typedef T_Persistence_diagram<Vertex, FT>                                                 Persistence_diagram;

      class Is_lower_vertices_pair
      {
      public:
	typedef boost::function1<FT, Vertex> Height_function;
      private:
	Height_function m_get_height;
      public:
	inline Is_lower_vertices_pair(const Height_function& get_height)
	  : m_get_height(get_height)
	{
	}
	inline bool operator()(const std::pair<Vertex, Vertex>& p_1, const std::pair<Vertex, Vertex>& p_2)const
	{
	  return
	    this->m_get_height(p_1.second) + this->m_get_height(p_2.first) <
	      this->m_get_height(p_2.second) + this->m_get_height(p_1.first);
	}
      };

      class Persistent_vertices_set 
	: public std::multiset<std::pair<Vertex, Vertex>, Is_lower_vertices_pair>   
      {
      public:
	typedef std::multiset<std::pair<Vertex, Vertex>, Is_lower_vertices_pair> Base;
	inline Persistent_vertices_set(const typename Is_lower_vertices_pair::Height_function& get_height)
	  : Base(Is_lower_vertices_pair(get_height))
	{
	}
      };

      typedef boost::adjacency_list<boost::vecS, boost::vecS, boost::bidirectionalS, Vertex>    Morse_theory_based_coalescence_forest;

    private:
      
      typedef typename boost::graph_traits<Morse_theory_based_coalescence_forest>::vertex_descriptor         Coalescence_vertex;

      typedef std::map<Vertex, Coalescence_vertex>                                              Coalescence_forest_map;

      //! \name Attributes
      //! @{  

    private:

      bool                         m_is_internal_get_adjacent_vertices;

      const Get_adjacent_vertices* m_get_adjacent_vertices;

      bool                         m_is_internal_get_height;

      const Get_height*            m_get_height;

      Coalescence_forest_map       m_coalescence_forest_map;

      //! @}
      //! \name Constructors / Destructors
      //! @{  

    public:  
  
      inline T_Morse_theory_based_watershed_transform(void);
  
      inline T_Morse_theory_based_watershed_transform(const Get_adjacent_vertices& get_adjacent_vertices);
  
      inline T_Morse_theory_based_watershed_transform(const Get_height& get_height);
  
      inline T_Morse_theory_based_watershed_transform(const Get_adjacent_vertices& get_adjacent_vertices, const Get_height& get_height);
  
      inline ~T_Morse_theory_based_watershed_transform(void);
    
      //! @}
      //! \name Functors
      //! @{  

    public:

      //! Runs the watershed transform until the input levelset is reached and returns the persistence diagram in the output iterator.
      template <class InputIterator, class OutputIterator>
      inline OutputIterator operator()(InputIterator begin, InputIterator end, Vertex_set_partition& uf, OutputIterator out, const FT& levelset);

      //! Runs the watershed transform until the end and returns the persistence diagram in the output iterator.
      template <class InputIterator, class OutputIterator>
      inline OutputIterator operator()(InputIterator begin, InputIterator end, Vertex_set_partition& uf, OutputIterator out);

      //! Runs the watershed transform until the end and returns the persistence diagram in the output iterator.
      template <class InputIterator, class OutputIterator>
      inline OutputIterator operator()(InputIterator begin, InputIterator end, OutputIterator out);

      //! Runs the watershed transform until the input levelset is reached.
      template <class InputIterator>
      inline void operator()(InputIterator begin, InputIterator end, Vertex_set_partition& uf, const FT& levelset);

      //! Runs the watershed transform until the end.
      template <class InputIterator>
      inline void operator()(InputIterator begin, InputIterator end, Vertex_set_partition& uf);



      //! Constructs the Morse coalescence forest until the end.
      template <class InputIterator>
      inline void operator()(InputIterator begin, InputIterator end, Morse_theory_based_coalescence_forest& forest);

      //! Constructs the Morse coalescence forest until a levelset.
      template <class InputIterator>
      inline void operator()(InputIterator begin, InputIterator end, Morse_theory_based_coalescence_forest& forest, const FT& levelset);
      
      //! Runs the watershed transform and constructs the Morse coalescence forest until the end.
      template <class InputIterator>
      inline void operator()(InputIterator begin, InputIterator end, Vertex_set_partition& uf, Morse_theory_based_coalescence_forest& forest);

      //! Runs the watershed transform and constructs the Morse coalescence forest until a levelset.
      template <class InputIterator>
      inline void operator()(InputIterator begin, InputIterator end, Vertex_set_partition& uf, Morse_theory_based_coalescence_forest& forest, const FT& levelset);

      //! Runs the watershed transform until the input levelset is reached, constructs the Morse coalescence forest and returns the persistence diagram in the output iterator.
      template <class InputIterator, class OutputIterator>
      inline OutputIterator operator()(InputIterator begin, InputIterator end, Vertex_set_partition& uf, Morse_theory_based_coalescence_forest& forest, OutputIterator out, const FT& levelset);

      //! Runs the watershed transform until the end, constructs the Morse coalescence forest and returns the persistence diagram in the output iterator.
      template <class InputIterator, class OutputIterator>
      inline OutputIterator operator()(InputIterator begin, InputIterator end, Vertex_set_partition& uf, Morse_theory_based_coalescence_forest& forest, OutputIterator out);

      //! Runs the watershed transform until the end, constructs the Morse coalescence forest,  and returns the persistence diagram in the output iterator.
      template <class InputIterator, class OutputIterator>
      inline OutputIterator operator()(InputIterator begin, InputIterator end, Morse_theory_based_coalescence_forest& forest, OutputIterator out);
    
      //! @}
      //! \name Internal methods
      //! @{  

    private:

      template <class InputIterator, class OutputIterator>
      inline OutputIterator process_vertices(InputIterator begin, InputIterator end, Vertex_set_partition& uf, Morse_theory_based_coalescence_forest& forest, OutputIterator out);

      template <class OutputIterator>
      inline OutputIterator get_lower_star(const Vertex& u, OutputIterator out, Vertex_set_partition& uf);

      template <class InputIterator, class OutputIterator>
      inline OutputIterator process_lower_star(typename Vertex_set_partition::Vertex* u, InputIterator begin, InputIterator end, std::vector<Vertex>& uf_minima, 
					       Vertex_set_partition& uf, Morse_theory_based_coalescence_forest& forest, OutputIterator out);

      //! @}

    };//end class T_Morse_theory_based_watershed_transform

    //Implementation

    template <class Vertex, class GetAdjacentVertices, class GetHeight>
    T_Morse_theory_based_watershed_transform<Vertex, GetAdjacentVertices, GetHeight>::
    T_Morse_theory_based_watershed_transform(void)
      : m_is_internal_get_adjacent_vertices(true),
	m_get_adjacent_vertices(new Get_adjacent_vertices()),
	m_is_internal_get_height(true),
	m_get_height(new Get_height())
    {
    }

    template <class Vertex, class GetAdjacentVertices, class GetHeight>
    T_Morse_theory_based_watershed_transform<Vertex, GetAdjacentVertices, GetHeight>::
    T_Morse_theory_based_watershed_transform(const Get_height& get_height)
      : m_is_internal_get_adjacent_vertices(true),
	m_get_adjacent_vertices(new Get_adjacent_vertices()),
	m_is_internal_get_height(false),
	m_get_height(&get_height)
    {
    }

    template <class Vertex, class GetAdjacentVertices, class GetHeight>
    T_Morse_theory_based_watershed_transform<Vertex, GetAdjacentVertices, GetHeight>::
    T_Morse_theory_based_watershed_transform(const Get_adjacent_vertices& get_adjacent_vertices)
      : m_is_internal_get_adjacent_vertices(false),
	m_get_adjacent_vertices(&get_adjacent_vertices),
	m_is_internal_get_height(true),
	m_get_height(new Get_height())
    {
    }

    template <class Vertex, class GetAdjacentVertices, class GetHeight>
    T_Morse_theory_based_watershed_transform<Vertex, GetAdjacentVertices, GetHeight>::
    T_Morse_theory_based_watershed_transform(const Get_adjacent_vertices& get_adjacent_vertices, const Get_height& get_height)
      : m_is_internal_get_adjacent_vertices(false),
	m_get_adjacent_vertices(&get_adjacent_vertices),
	m_is_internal_get_height(false),
	m_get_height(&get_height)
    {
    }

    template <class Vertex, class GetAdjacentVertices, class GetHeight>
    T_Morse_theory_based_watershed_transform<Vertex, GetAdjacentVertices, GetHeight>::
    ~T_Morse_theory_based_watershed_transform(void)
    {
      if(this->m_is_internal_get_adjacent_vertices)
	delete this->m_get_adjacent_vertices;
      this->m_get_adjacent_vertices = NULL;
      if(this->m_is_internal_get_height)
	delete this->m_get_height;
      this->m_get_height = NULL;
      this->m_coalescence_forest_map.clear();
    } 

    template <class Vertex, class GetAdjacentVertices, class GetHeight>
    template <class InputIterator, class OutputIterator>
    OutputIterator
    T_Morse_theory_based_watershed_transform<Vertex, GetAdjacentVertices, GetHeight>::
    operator()(InputIterator begin, InputIterator end, Vertex_set_partition& uf, OutputIterator out, const FT& levelset)
    {
      uf.clear();

      std::multimap<FT, Vertex> vertices;
      for(InputIterator it = begin; it != end; it++)
	{
	  FT h = (*this->m_get_height)(*it);
	  if(h <= levelset)
	    vertices.insert(std::make_pair(h, *it));
	}

      Morse_theory_based_coalescence_forest forest;
      return this->process_vertices(vertices.begin(), vertices.end(), uf, forest, out);

    }

    template <class Vertex, class GetAdjacentVertices, class GetHeight>
    template <class InputIterator, class OutputIterator>
    OutputIterator
    T_Morse_theory_based_watershed_transform<Vertex, GetAdjacentVertices, GetHeight>::
    operator()(InputIterator begin, InputIterator end, Vertex_set_partition& uf, OutputIterator out)
    {
      uf.clear();

      std::multimap<FT, Vertex> vertices;
      for(InputIterator it = begin; it != end; it++)
	vertices.insert(std::make_pair((*this->m_get_height)(*it), *it));
	

      Morse_theory_based_coalescence_forest forest;
      return this->process_vertices(vertices.begin(), vertices.end(), uf, forest, out);

    }

    template <class Vertex, class GetAdjacentVertices, class GetHeight>
    template <class InputIterator, class OutputIterator>
    OutputIterator
    T_Morse_theory_based_watershed_transform<Vertex, GetAdjacentVertices, GetHeight>::
    operator()(InputIterator begin, InputIterator end, OutputIterator out)
    {
      Vertex_set_partition uf;

      std::multimap<FT, Vertex> vertices;
      for(InputIterator it = begin; it != end; it++)
	vertices.insert(std::make_pair((*this->m_get_height)(*it), *it));

      Morse_theory_based_coalescence_forest forest;
      return this->process_vertices(vertices.begin(), vertices.end(), uf, forest, out);
    }

    template <class Vertex, class GetAdjacentVertices, class GetHeight>
    template <class InputIterator>
    void
    T_Morse_theory_based_watershed_transform<Vertex, GetAdjacentVertices, GetHeight>::
    operator()(InputIterator begin, InputIterator end, Vertex_set_partition& uf, const FT& levelset)
    {
      uf.clear();

      std::multimap<FT, Vertex> vertices;
      for(InputIterator it = begin; it != end; it++)
	{
	  FT h = (*this->m_get_height)(*it);
	  if(h <= levelset)
	    vertices.insert(std::make_pair(h, *it));
	}

      Morse_theory_based_coalescence_forest forest;
      std::vector<std::pair<Vertex, Vertex> > pairs;
      this->process_vertices(vertices.begin(), vertices.end(), uf, forest, std::back_inserter(pairs));
    }

    template <class Vertex, class GetAdjacentVertices, class GetHeight>
    template <class InputIterator>
    void
    T_Morse_theory_based_watershed_transform<Vertex, GetAdjacentVertices, GetHeight>::
    operator()(InputIterator begin, InputIterator end, Vertex_set_partition& uf)
    {
      uf.clear();

      std::multimap<FT, Vertex> vertices;
      for(InputIterator it = begin; it != end; it++)
	vertices.insert(std::make_pair((*this->m_get_height)(*it), *it));

      Morse_theory_based_coalescence_forest forest;
      std::vector<std::pair<Vertex, Vertex> > pairs;
      this->process_vertices(vertices.begin(), vertices.end(), uf, forest, std::back_inserter(pairs));
    }

    template <class Vertex, class GetAdjacentVertices, class GetHeight>
    template <class InputIterator>
    void
    T_Morse_theory_based_watershed_transform<Vertex, GetAdjacentVertices, GetHeight>::
    operator()(InputIterator begin, InputIterator end, Morse_theory_based_coalescence_forest& forest)
    {
      Vertex_set_partition uf;
      forest.clear();

      std::multimap<FT, Vertex> vertices;
      for(InputIterator it = begin; it != end; it++)
	vertices.insert(std::make_pair((*this->m_get_height)(*it), *it));

      std::vector<std::pair<Vertex, Vertex> > pairs;
      this->process_vertices(vertices.begin(), vertices.end(), uf, forest, std::back_inserter(pairs));
    }

    template <class Vertex, class GetAdjacentVertices, class GetHeight>
    template <class InputIterator>
    void
    T_Morse_theory_based_watershed_transform<Vertex, GetAdjacentVertices, GetHeight>::
    operator()(InputIterator begin, InputIterator end, Morse_theory_based_coalescence_forest& forest, const FT& levelset)
    {
      Vertex_set_partition uf;
      forest.clear();

      std::multimap<FT, Vertex> vertices;
      for(InputIterator it = begin; it != end; it++)
	{
	  FT h = (*this->m_get_height)(*it);
	  if(h <= levelset)
	    vertices.insert(std::make_pair(h, *it));
	}

      std::vector<std::pair<Vertex, Vertex> > pairs;
      this->process_vertices(vertices.begin(), vertices.end(), uf, forest, std::back_inserter(pairs));
    }

    template <class Vertex, class GetAdjacentVertices, class GetHeight>
    template <class InputIterator>
    void
    T_Morse_theory_based_watershed_transform<Vertex, GetAdjacentVertices, GetHeight>::
    operator()(InputIterator begin, InputIterator end, Vertex_set_partition& uf, Morse_theory_based_coalescence_forest& forest, const FT& levelset)
    {
      uf.clear();

      std::multimap<FT, Vertex> vertices;
      for(InputIterator it = begin; it != end; it++)
	{
	  FT h = (*this->m_get_height)(*it);
	  if(h <= levelset)
	    vertices.insert(std::make_pair(h, *it));
	}

      std::vector<std::pair<Vertex, Vertex> > pairs;
      this->process_vertices(vertices.begin(), vertices.end(), uf, forest, std::back_inserter(pairs));
    }

    template <class Vertex, class GetAdjacentVertices, class GetHeight>
    template <class InputIterator>
    void
    T_Morse_theory_based_watershed_transform<Vertex, GetAdjacentVertices, GetHeight>::
    operator()(InputIterator begin, InputIterator end, Vertex_set_partition& uf, Morse_theory_based_coalescence_forest& forest)
    {
      uf.clear();

      std::multimap<FT, Vertex> vertices;
      for(InputIterator it = begin; it != end; it++)
	vertices.insert(std::make_pair((*this->m_get_height)(*it), *it));

      std::vector<std::pair<Vertex, Vertex> > pairs;
      this->process_vertices(vertices.begin(), vertices.end(), uf, forest, std::back_inserter(pairs));
    }

    template <class Vertex, class GetAdjacentVertices, class GetHeight>
    template <class InputIterator, class OutputIterator>
    OutputIterator
    T_Morse_theory_based_watershed_transform<Vertex, GetAdjacentVertices, GetHeight>::
    operator()(InputIterator begin, InputIterator end, Vertex_set_partition& uf, Morse_theory_based_coalescence_forest& forest, OutputIterator out, const FT& levelset)
    {
      uf.clear();

      std::multimap<FT, Vertex> vertices;
      for(InputIterator it = begin; it != end; it++)
	{
	  FT h = (*this->m_get_height)(*it);
	  if(h <= levelset)
	    vertices.insert(std::make_pair(h, *it));
	}

      return this->process_vertices(vertices.begin(), vertices.end(), uf, forest, out);

    }

    template <class Vertex, class GetAdjacentVertices, class GetHeight>
    template <class InputIterator, class OutputIterator>
    OutputIterator
    T_Morse_theory_based_watershed_transform<Vertex, GetAdjacentVertices, GetHeight>::
    operator()(InputIterator begin, InputIterator end, Vertex_set_partition& uf, Morse_theory_based_coalescence_forest& forest, OutputIterator out)
    {
      uf.clear();

      std::multimap<FT, Vertex> vertices;
      for(InputIterator it = begin; it != end; it++)
	vertices.insert(std::make_pair((*this->m_get_height)(*it), *it));
	
      return this->process_vertices(vertices.begin(), vertices.end(), uf, forest, out);

    }

    template <class Vertex, class GetAdjacentVertices, class GetHeight>
    template <class InputIterator, class OutputIterator>
    OutputIterator
    T_Morse_theory_based_watershed_transform<Vertex, GetAdjacentVertices, GetHeight>::
    operator()(InputIterator begin, InputIterator end, Morse_theory_based_coalescence_forest& forest, OutputIterator out)
    {
      Vertex_set_partition uf;

      std::multimap<FT, Vertex> vertices;
      for(InputIterator it = begin; it != end; it++)
	vertices.insert(std::make_pair((*this->m_get_height)(*it), *it));

      return this->process_vertices(vertices.begin(), vertices.end(), uf, forest, out);
    }


    template <class Vertex, class GetAdjacentVertices, class GetHeight>
    template <class InputIterator, class OutputIterator>
    OutputIterator
    T_Morse_theory_based_watershed_transform<Vertex, GetAdjacentVertices, GetHeight>::
    process_vertices(InputIterator begin, InputIterator end, Vertex_set_partition& uf, Morse_theory_based_coalescence_forest& forest, OutputIterator out)
    {
      this->m_coalescence_forest_map.clear();

      //records the minima associated to a vertex in UF: it is
      //required to find the minimum associated to a set before
      //merging this set.
      std::vector<Vertex> uf_minima;

      //For each vertex sorted by increasing height
      for(InputIterator it = begin; it != end; it++)
	{
	  //Inserts this vertex in the union find data structure, and records it as a minimum.
	  typename Vertex_set_partition::Vertex* u = uf.make_set(it->second);
	  uf_minima.push_back(it->second);

	  //Gets the lower star of the vertex and processes it.
	  std::list<Vertex> lower_star;
	  this->get_lower_star(it->second, std::back_inserter(lower_star), uf);
	  out = this->process_lower_star(u, lower_star.begin(), lower_star.end(), uf_minima, uf, forest, out);
	}

      return out;
      
    }

    template <class Vertex, class GetAdjacentVertices, class GetHeight>
    template <class OutputIterator>
    OutputIterator
    T_Morse_theory_based_watershed_transform<Vertex, GetAdjacentVertices, GetHeight>::
    get_lower_star(const Vertex& u, OutputIterator out, Vertex_set_partition& uf)
    {
      std::vector<Vertex> vertices;
      (*this->m_get_adjacent_vertices)(u, std::back_inserter(vertices));
      for(unsigned i = 0; i < vertices.size(); i++)
	if((*this->m_get_height)(vertices[i]) < (*this->m_get_height)(u))
	  *out = vertices[i];
      //special case when there are adjacent vertices with the same
      //height: it is in the lower star iff it is already processed.
	else if((*this->m_get_height)(vertices[i]) == (*this->m_get_height)(u) && uf.find_vertex(vertices[i]) != NULL)
	  *out = vertices[i];
      
      return out;
    }


    template <class Vertex, class GetAdjacentVertices, class GetHeight>
    template <class InputIterator, class OutputIterator>
    OutputIterator
    T_Morse_theory_based_watershed_transform<Vertex, GetAdjacentVertices, GetHeight>::
    process_lower_star(typename Vertex_set_partition::Vertex* u, InputIterator begin, InputIterator end, std::vector<Vertex>& uf_minima, 
		       Vertex_set_partition& uf, Morse_theory_based_coalescence_forest& forest, OutputIterator out)
    {
      //If lower star is empty, it is a minimum, we update the Morse coalescence forest
      if(begin == end)
	{
	  this->m_coalescence_forest_map.insert(std::make_pair(u->data(), boost::add_vertex(u->data(), forest)));
	  return out;
	}

      //First, we find all the ccs of the lower star
      std::set<typename Vertex_set_partition::Vertex*> ccs;
      for(InputIterator it = begin; it != end; it++)
	ccs.insert(uf.find_set(uf.find_vertex(*it)));

      //If there is only one cc, it is not a saddle: we merge u in the cc and update the minimum of the cc.
      if(ccs.size() == 1)
	uf_minima[uf.union_sets(*ccs.begin(), u)->get_union_find_index()] = uf_minima[(*ccs.begin())->get_union_find_index()];
      //Otherwise it is a saddle and we merge the ccs and update the coalescence forest.
      else
	{
	  Coalescence_vertex cu = boost::add_vertex(u->data(), forest);
	  this->m_coalescence_forest_map.insert(std::make_pair(u->data(), cu));
	  typename Vertex_set_partition::Vertex* leader_u = uf.find_set(u);
	  for(typename std::set<typename Vertex_set_partition::Vertex*>::iterator it = ccs.begin(); it != ccs.end(); it++)
	    {
	      typename Vertex_set_partition::Vertex* v = uf.find_vertex(*it);
	      typename Vertex_set_partition::Vertex* leader_v = uf.find_set(v);
	      assert(leader_v != leader_u);

	      //We find in the coalescence forest the highest critical
	      //vertex of the cc of leader_v:
	      Coalescence_vertex cv = this->m_coalescence_forest_map[uf_minima[leader_v->get_union_find_index()]];
	      while(boost::in_degree(cv, forest) != 0)
		cv = boost::source(*boost::in_edges(cv, forest).first, forest);
	      //We connect the saddle to this vertex
	      boost::add_edge(cu, cv, forest);

	      //if the minimum of leader_v is lower than the minimum
	      //if leader_u, it is the minimum of the set. Otherwise,
	      //the minimum of leader_u remains the minimum of the
	      //set.
	      if((*this->m_get_height)(uf_minima[leader_v->get_union_find_index()]) <
		 (*this->m_get_height)(uf_minima[leader_u->get_union_find_index()]))
		{
		  //do not record the (saddle, saddle) that appears at the beginning
		  if(it != ccs.begin())
		    *out = std::make_pair(uf_minima[leader_u->get_union_find_index()], u->data());
		  uf_minima[leader_u->get_union_find_index()] = uf_minima[leader_v->get_union_find_index()];
		}
	      else
		{
		  //do not record the (saddle, saddle) that appears at the beginning
		  if(it != ccs.begin())
		    *out = std::make_pair(uf_minima[leader_v->get_union_find_index()], u->data());
		  uf_minima[leader_v->get_union_find_index()] = uf_minima[leader_u->get_union_find_index()];
		}
		  
	      leader_u = uf.union_sets(leader_u, leader_v);

	    }
	     
	} 
	  
      return out;
    }

  }//end namespace GT

}//end namespace SBL


#endif

