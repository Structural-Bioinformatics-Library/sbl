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
#ifndef _SBL_CADS_ORDERED_FOREST_EDIT_DISTANCE_HPP_
#define _SBL_CADS_ORDERED_FOREST_EDIT_DISTANCE_HPP_

/**
   \file Ordered_forest_edit_distance.hpp
   \brief Generic Forest Edit Distance algorithm for ordered forests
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

#ifndef _STL_VECTOR_
#define _STL_VECTOR_
#include <vector>
#endif

#ifndef _STL_MAP_
#define _STL_MAP_
#include <map>
#endif

#ifndef _BOOST_TUPLE_TUPLE_HPP_
#define _BOOST_TUPLE_TUPLE_HPP_
#include <boost/tuple/tuple.hpp>
#endif

namespace SBL
{ 

  namespace CADS
  { 

    //List of classes
    template <class Forest, class GetCost, class IsLowerSiblingVertex>
    class T_Ordered_forest_edit_distance;

    /**
       \addPackageComponent{Ordered_forest_edit_distance,
       \class T_Ordered_forest_edit_distance
     
       \brief  Generic Forest Edit Distance algorithm for ordered forests.
     
       \tparam Forest Model of a forest as a directed or bidirectional boost::adjacency_list.

       }
    */
    template<class Forest, class GetCost, class IsLowerSiblingVertex = std::less<typename boost::graph_traits<Forest>::vertex_descriptor> >
    class T_Ordered_forest_edit_distance
    {  

      //Types

    public:
  
      typedef T_Ordered_forest_edit_distance<Forest, GetCost, 
					     IsLowerSiblingVertex>  Self;

      //! Number type of the cost.
      typedef typename GetCost::FT                                  FT;

      typedef boost::graph_traits<Forest>                           Forest_traits;

      typedef typename Forest_traits::vertex_descriptor             Vertex;

      enum Edition_type
	{  
	  NULL_EDITION,
	  INSERTION,
	  DELETION,
	  MORPHING
	};

      //! Representation of a unitary edition: type of edition, source vertex, target vertex, cost.
      typedef boost::tuple<Edition_type, Vertex, Vertex, FT>        Edit_unit_path;

    private:

      typedef typename Forest_traits::vertex_iterator               Vertices_iterator;

      typedef typename Forest_traits::edge_descriptor               Edge;

      typedef typename Forest_traits::edge_iterator                 Edges_iterator;

      typedef std::multiset<Vertex, IsLowerSiblingVertex>           Sibling_vertices_set;

      typedef boost::tuple<unsigned, unsigned, unsigned, unsigned>  Cost_map_index_type;

      class Is_lower_index
      {  
      public:
	bool operator()(const Cost_map_index_type& i1, const Cost_map_index_type& i2)const
	{  
	  if(i1.get<0>() < i2.get<0>())
	    return true;
	  else if(i1.get<0>() == i2.get<0>() && i1.get<1>() < i2.get<1>())
	    return true;
	  else if(i1.get<0>() == i2.get<0>() && i1.get<1>() == i2.get<1>() && i1.get<2>() < i2.get<2>())
	    return true;
	  else if(i1.get<0>() == i2.get<0>() && i1.get<1>() == i2.get<1>() && i1.get<2>() == i2.get<2>() && i1.get<3>() < i2.get<3>())
	    return true;
	  else
	    return false;
	}
      };

      typedef std::pair<Edition_type, FT>                                   Cost_pair;

      typedef std::map<Cost_map_index_type, Cost_pair, Is_lower_index>      Cost_map;

      typedef typename Cost_map::iterator                                   Cost_map_iterator;

      //Attributes

    private:

      std::vector<Vertex>   m_postordered_vertices_1;

      std::vector<unsigned> m_number_of_descendants_1;

      std::vector<Vertex>   m_postordered_vertices_2;

      std::vector<unsigned> m_number_of_descendants_2;

      Cost_map              m_costs;

      //Functor

    public:

      //Functor returning the FED of the two input forests
      inline FT operator()(const Forest& F1, const Forest& F2, 
			   const GetCost& get_cost = GetCost(), 
			   const IsLowerSiblingVertex& is_lower_sibling1 = IsLowerSiblingVertex(), 
			   const IsLowerSiblingVertex& is_lower_sibling2 = IsLowerSiblingVertex());

      //Functor returning the FED of the two input forests, and filling a container with the edit path
      template <class OutputIterator>
      inline OutputIterator operator()(const Forest& F1, const Forest& F2, OutputIterator out, const GetCost& get_cost = GetCost(), 
				       const IsLowerSiblingVertex& is_lower_sibling1 = IsLowerSiblingVertex(), 
				       const IsLowerSiblingVertex& is_lower_sibling2 = IsLowerSiblingVertex());

      //Initialization

    private:

      inline void clear(void);

      template <class InputIterator>
      inline unsigned initialize_post_order(InputIterator begin, InputIterator end, const Forest& F, 
					    std::vector<Vertex>& postordered_vertices, 
					    std::vector<unsigned>& number_of_descendants, 
					    const IsLowerSiblingVertex& is_lower_sibling);

      inline void initialize_post_order(const Forest& F, 
					std::vector<Vertex>& postordered_vertices, 
					std::vector<unsigned>& number_of_descendants, 
					const IsLowerSiblingVertex& is_lower_sibling);

      //TODO
      //check that the match vertices are valid, i.e for each pair of matches (u1, u2) and (v1, v2),  u1 = v1 iff u2 = v2 AND:
      //i) u1 is an ancestor of v1 iff u2 is an ancestor of v2 OR
      //ii) u1 is on the left of v1 iff u2 is on the left of v2
      //template <class InputIterator>
      //inline bool check_validity(InputIterator begin, InputIterator end, const Forest& F1, const Forest& F2);

      //Accesses

    private:

      inline unsigned postordered_vertices_begin(const Forest& F)const;

      inline unsigned postordered_vertices_end(const Forest& F)const;
    
      //given a preorder index of a vertex on the left, and a postorder
      //of a vertex on the right, check that the range of vertices make
      //an empty sub-forest of F
      inline bool is_empty_sub_forest(unsigned begin, unsigned end)const;

      inline unsigned get_rightmost_root(unsigned begin, unsigned end)const;

      //return the sub-forest rooted at F(r)
      inline std::pair<unsigned, unsigned> 
      get_sub_forest_rooted_at_rightmost_root(unsigned begin, unsigned end, const std::vector<unsigned>& number_of_descendants)const;

      //return the sub-forest rooted at F(r)
      inline std::pair<unsigned, unsigned> 
      get_complementary_of_sub_forest_rooted_at_rightmost_root(unsigned begin, unsigned end, const std::vector<unsigned>& number_of_descendants)const;
    
      inline Cost_map_index_type get_index(unsigned begin1, unsigned end1, unsigned begin2, unsigned end2)const;

      //Algorithm

    private:

      inline Cost_map_iterator register_cost(const Cost_map_index_type& index, const FT& cost, Edition_type type);

      template <class OutputIterator>
      inline OutputIterator register_edit_path(const Forest& F1, const Forest& F2, const Cost_map_index_type& index, const GetCost& get_cost, OutputIterator out)const;
    
      inline FT cost(const Forest& F1, const Forest& F2, unsigned begin1, unsigned end1, unsigned begin2, unsigned end2, const GetCost& get_cost);
    

    };//end class T_Ordered_forest_edit_distance

    template<class Forest, class GetCost, class IsLowerSiblingVertex>
    typename T_Ordered_forest_edit_distance<Forest, GetCost, IsLowerSiblingVertex>::FT
    T_Ordered_forest_edit_distance<Forest, GetCost, IsLowerSiblingVertex>::
    operator()(const Forest& F1, const Forest& F2, const GetCost& get_cost, 
	       const IsLowerSiblingVertex& is_lower_sibling1, 
	       const IsLowerSiblingVertex& is_lower_sibling2)
    {  
      this->clear();
      this->initialize_post_order(F1, this->m_postordered_vertices_1, this->m_number_of_descendants_1, is_lower_sibling1);
      this->initialize_post_order(F2, this->m_postordered_vertices_2, this->m_number_of_descendants_2, is_lower_sibling2);
      return this->cost(F1, F2, 
			this->postordered_vertices_begin(F1), this->postordered_vertices_end(F1),
			this->postordered_vertices_begin(F2), this->postordered_vertices_end(F2),
			get_cost);
    }  

    template<class Forest, class GetCost, class IsLowerSiblingVertex>
    template <class OutputIterator>
    OutputIterator
    T_Ordered_forest_edit_distance<Forest, GetCost, IsLowerSiblingVertex>::
    operator()(const Forest& F1, const Forest& F2, OutputIterator out,
	       const GetCost& get_cost,
	       const IsLowerSiblingVertex& is_lower_sibling1, 
	       const IsLowerSiblingVertex& is_lower_sibling2)
    {  
      (*this)(F1, F2, get_cost, is_lower_sibling1, is_lower_sibling2);

      unsigned begin1 = this->postordered_vertices_begin(F1);
      unsigned end1 = this->postordered_vertices_end(F1);
      unsigned begin2 = this->postordered_vertices_begin(F2);
      unsigned end2 = this->postordered_vertices_end(F2);
      return this->register_edit_path(F1, F2, this->get_index(begin1, end1, begin2, end2), get_cost, out);
    }  

    // template<class Forest, class GetCost, class IsLowerSiblingVertex>
    // template <class InputIterator>
    // bool
    // T_Ordered_forest_edit_distance<Forest, GetCost, IsLowerSiblingVertex>::
    // check_validity(InputIterator begin, InputIterator end, const Forest& F1, const Forest& F2)const
    // {  
    //   for(InputIterator it = begin; it != end; it++)
    //     if(it->get<0>() != MORPHING)
    // 	continue;
    //     else
    // 	for(InputIterator jt = begin; jt != end; jt++)
    // 	  if(it == jt || jt->get<0>() != MORPHING)
    // 	    continue;
    // 	  else
    // 	    {  
    // 	      if(it->get<1>() == jt->get<1>() && it->get<2>() != jt->get<2>())
    // 		return false;
    // 	      if(it->get<2>() == jt->get<2>() && it->get<1>() != jt->get<1>())
    // 		return false;	      
    // 	    }  	  
    // }  

    template<class Forest, class GetCost, class IsLowerSiblingVertex>
    void
    T_Ordered_forest_edit_distance<Forest, GetCost, IsLowerSiblingVertex>::
    clear(void)
    {  
      this->m_postordered_vertices_1.clear();
      this->m_postordered_vertices_2.clear();
      this->m_number_of_descendants_1.clear();
      this->m_number_of_descendants_2.clear();
      this->m_costs.clear();
    }  

    template<class Forest, class GetCost, class IsLowerSiblingVertex>
    template <class InputIterator>
    unsigned
    T_Ordered_forest_edit_distance<Forest, GetCost, IsLowerSiblingVertex>::
    initialize_post_order(InputIterator begin, InputIterator end, const Forest& F, 
			  std::vector<Vertex>& postordered_vertices, 
			  std::vector<unsigned>& number_of_descendants, 
			  const IsLowerSiblingVertex& is_lower_sibling)
    {  
      Sibling_vertices_set sibling_vertices(is_lower_sibling);
      for(InputIterator it = begin; it != end; it++)
	{  
	  Vertex v = boost::target(*it, F);
	  sibling_vertices.insert(v);
	}  

      unsigned total = 0;

      for(typename Sibling_vertices_set::const_iterator it = sibling_vertices.begin(); it != sibling_vertices.end(); it++)
	{  
	  Vertex v = *it;
	  unsigned n = this->initialize_post_order(boost::out_edges(v, F).first, boost::out_edges(v, F).second, F,
						   postordered_vertices, number_of_descendants, is_lower_sibling);
	  postordered_vertices.push_back(v);
	  number_of_descendants.push_back(n);
	  total += n;
	}  

      return total;
    }  

    template<class Forest, class GetCost, class IsLowerSiblingVertex>
    void
    T_Ordered_forest_edit_distance<Forest, GetCost, IsLowerSiblingVertex>::
    initialize_post_order(const Forest& F, 
			  std::vector<Vertex>& postordered_vertices, 
			  std::vector<unsigned>& number_of_descendants, 
			  const IsLowerSiblingVertex& is_lower_sibling)
    { 
      Sibling_vertices_set sibling_vertices(is_lower_sibling);
      std::set<Vertex> not_root_vertices;
      for(Edges_iterator it = boost::edges(F).first; it != boost::edges(F).second; it++)
	if(not_root_vertices.find(boost::target(*it, F)) == not_root_vertices.end())
	  not_root_vertices.insert(boost::target(*it, F));
	else
	  //the graph is not a forest
	  assert(false);

      for(Vertices_iterator it = boost::vertices(F).first; it != boost::vertices(F).second; it++)
	if(not_root_vertices.find(*it) == not_root_vertices.end())
	  sibling_vertices.insert(*it);

      for(typename Sibling_vertices_set::const_iterator it = sibling_vertices.begin(); it != sibling_vertices.end(); it++)
	{  
	  //check that the graph is directed
	  assert(boost::out_degree(*it, F) == 0 || !boost::edge(boost::target(*boost::out_edges(*it, F).first, F), *it, F).second);

	  Vertex v = *it;
	  unsigned n = this->initialize_post_order(boost::out_edges(v, F).first, boost::out_edges(v, F).second, F,
						   postordered_vertices, number_of_descendants, is_lower_sibling);
	  postordered_vertices.push_back(*it);
	  number_of_descendants.push_back(n);
	}  

    }  

    template<class Forest, class GetCost, class IsLowerSiblingVertex>
    unsigned
    T_Ordered_forest_edit_distance<Forest, GetCost, IsLowerSiblingVertex>::
    postordered_vertices_begin(const Forest& F)const
    {  
      return 0;
    }  

    template<class Forest, class GetCost, class IsLowerSiblingVertex>
    unsigned
    T_Ordered_forest_edit_distance<Forest, GetCost, IsLowerSiblingVertex>::
    postordered_vertices_end(const Forest& F)const
    {  
      return boost::num_vertices(F);
    }  

    template<class Forest, class GetCost, class IsLowerSiblingVertex>
    bool
    T_Ordered_forest_edit_distance<Forest, GetCost, IsLowerSiblingVertex>::
    is_empty_sub_forest(unsigned begin, unsigned end)const
    {  
      return begin == end;
    }  

    template<class Forest, class GetCost, class IsLowerSiblingVertex>
    unsigned
    T_Ordered_forest_edit_distance<Forest, GetCost, IsLowerSiblingVertex>::
    get_rightmost_root(unsigned begin, unsigned end)const
    {   
      //the last element is necessary a root since it is a post-order
      assert(!this->is_empty_sub_forest(begin, end));
      return end - 1;
    }  

    template<class Forest, class GetCost, class IsLowerSiblingVertex>
    std::pair<unsigned, unsigned>
    T_Ordered_forest_edit_distance<Forest, GetCost, IsLowerSiblingVertex>::
    get_sub_forest_rooted_at_rightmost_root(unsigned begin, unsigned end, const std::vector<unsigned>& number_of_descendants)const
    {   
      assert(!this->is_empty_sub_forest(begin, end));
    
      unsigned rightmost_root = this->get_rightmost_root(begin, end);

      unsigned n = number_of_descendants[rightmost_root];
      assert(n < end);
      return std::make_pair(std::max(rightmost_root - n, begin), rightmost_root);
    }  

    template<class Forest, class GetCost, class IsLowerSiblingVertex>
    std::pair<unsigned, unsigned>
    T_Ordered_forest_edit_distance<Forest, GetCost, IsLowerSiblingVertex>::
    get_complementary_of_sub_forest_rooted_at_rightmost_root(unsigned begin, unsigned end, const std::vector<unsigned>& number_of_descendants)const
    {   
      std::pair<unsigned, unsigned> tree = this->get_sub_forest_rooted_at_rightmost_root(begin, end, number_of_descendants);

      if(tree.first == begin)
	return std::make_pair(begin, begin);
      else
	return std::make_pair(begin, tree.first);
    }  

    template<class Forest, class GetCost, class IsLowerSiblingVertex>
    typename T_Ordered_forest_edit_distance<Forest, GetCost, IsLowerSiblingVertex>::Cost_map_index_type
    T_Ordered_forest_edit_distance<Forest, GetCost, IsLowerSiblingVertex>::
    get_index(unsigned begin1, unsigned end1, unsigned begin2, unsigned end2)const
    {  
      return boost::make_tuple(begin1, end1, begin2, end2);
    }  

    template<class Forest, class GetCost, class IsLowerSiblingVertex>
    typename T_Ordered_forest_edit_distance<Forest, GetCost, IsLowerSiblingVertex>::Cost_map_iterator
    T_Ordered_forest_edit_distance<Forest, GetCost, IsLowerSiblingVertex>::
    register_cost(const Cost_map_index_type& index, const FT& cost, Edition_type type)
    {  
      return this->m_costs.insert(std::make_pair(index, std::make_pair(type, cost))).first;
    }  

    template<class Forest, class GetCost, class IsLowerSiblingVertex>
    template <class OutputIterator>
    OutputIterator
    T_Ordered_forest_edit_distance<Forest, GetCost, IsLowerSiblingVertex>:: 
    register_edit_path(const Forest& F1, const Forest& F2, const Cost_map_index_type& index, const GetCost& get_cost, OutputIterator out)const
    {  
      if(this->is_empty_sub_forest(index.get<0>(), index.get<1>()) &&
	 this->is_empty_sub_forest(index.get<2>(), index.get<3>()))
	return out;

      Cost_pair path = this->m_costs.find(index)->second;
      switch(path.first)
	{
	case NULL_EDITION : 
	  return out;
	case INSERTION    : 
	  *out = boost::make_tuple(INSERTION, this->m_postordered_vertices_2[index.get<3>()-1],
				   this->m_postordered_vertices_2[index.get<3>()-1],
				   get_cost(this->m_postordered_vertices_2[index.get<3>()-1], F2)); 
	  out++;
	  return this->register_edit_path(F1, F2, this->get_index(index.get<0>(), index.get<1>(), index.get<2>(), index.get<3>() - 1), get_cost, out);
	case DELETION     : 
	  *out = boost::make_tuple(DELETION, this->m_postordered_vertices_1[index.get<1>()-1],
				   this->m_postordered_vertices_1[index.get<1>()-1],
				   get_cost(this->m_postordered_vertices_1[index.get<1>()-1], F1)); 
	  out++;
	  return this->register_edit_path(F1, F2, this->get_index(index.get<0>(), index.get<1>() - 1, index.get<2>(), index.get<3>()), get_cost, out);
	case MORPHING     : 
	  *out = boost::make_tuple(MORPHING, this->m_postordered_vertices_1[index.get<1>()-1],
				   this->m_postordered_vertices_2[index.get<3>()-1],
				   get_cost(this->m_postordered_vertices_1[index.get<1>()-1],
					    this->m_postordered_vertices_2[index.get<3>()-1], 
					    F1, F2));
	  out++; 
	  return this->register_edit_path(F1, F2, this->get_index(index.get<0>(), index.get<1>() - 1, index.get<2>(), index.get<3>() - 1), get_cost, out);
	default           : assert(false);
	}

      return out;
    }  

    template<class Forest, class GetCost, class IsLowerSiblingVertex>
    typename T_Ordered_forest_edit_distance<Forest, GetCost, IsLowerSiblingVertex>::FT
    T_Ordered_forest_edit_distance<Forest, GetCost, IsLowerSiblingVertex>::
    cost(const Forest& F1, const Forest& F2, unsigned begin1, unsigned end1, unsigned begin2, unsigned end2, const GetCost& get_cost)
    {  
      Cost_map_index_type index = this->get_index(begin1, end1, begin2, end2);
      typename Cost_map::const_iterator find = this->m_costs.find(index);
    
      if(find != this->m_costs.end())
	return find->second.second;
      else
	{  
	  if(this->is_empty_sub_forest(begin1, end1) && this->is_empty_sub_forest(begin2, end2))
	    return this->register_cost(index, 0, NULL_EDITION)->second.second;
	  else if(this->is_empty_sub_forest(begin1, end1))
	    {  
	      unsigned root2 = this->get_rightmost_root(begin2, end2);
	      return this->register_cost(index,  
					 this->cost(F1, F2, begin1, end1, begin2, root2, get_cost) +
					 get_cost(this->m_postordered_vertices_2[root2], F2),
					 INSERTION)->second.second;
	    }  
	  else if(this->is_empty_sub_forest(begin2, end2))
	    {  
	      unsigned root1 = this->get_rightmost_root(begin1, end1);
	      return this->register_cost(index,  
					 this->cost(F1, F2, begin1, root1, begin2, end2, get_cost) +
					 get_cost(this->m_postordered_vertices_1[root1], F1),
					 DELETION)->second.second;
	    }  
	  else
	    {  
	      //here if r1 is at the leftmost position of the forest, the remaining forest is empty
	      unsigned root1 = this->get_rightmost_root(begin1, end1);
	      unsigned root2 = this->get_rightmost_root(begin2, end2);
	      std::pair<unsigned, unsigned> sub_forest1 = this->get_sub_forest_rooted_at_rightmost_root(begin1, end1, this->m_number_of_descendants_1);
	      std::pair<unsigned, unsigned> sub_forest2 = this->get_sub_forest_rooted_at_rightmost_root(begin2, end2, this->m_number_of_descendants_2);
	      std::pair<unsigned, unsigned> 
		complementary1 = this->get_complementary_of_sub_forest_rooted_at_rightmost_root(begin1, end1, this->m_number_of_descendants_1);
	      std::pair<unsigned, unsigned> 
		complementary2 = this->get_complementary_of_sub_forest_rooted_at_rightmost_root(begin2, end2, this->m_number_of_descendants_2);

	      std::multimap<FT, Edition_type> costs;
	      costs.insert(std::make_pair(this->cost(F1, F2, begin1, end1, begin2, root2, get_cost) + 
					  get_cost(this->m_postordered_vertices_2[root2], F2), INSERTION));

	      costs.insert(std::make_pair(this->cost(F1, F2, begin1, root1, begin2, end2, get_cost) +
					  get_cost(this->m_postordered_vertices_1[root1], F1), DELETION));

	      //Note that here, the formula in the paper seems wrong: we consider not the tree rooted at v and w, but the sub forest
	      costs.insert(std::make_pair(this->cost(F1, F2,
						     sub_forest1.first, sub_forest1.second, 
						     sub_forest2.first, sub_forest2.second, 
						     get_cost) + 
					  this->cost(F1, F2, 
						     complementary1.first, complementary1.second,
						     complementary2.first, complementary2.second,
						     get_cost) + 
					  get_cost(this->m_postordered_vertices_1[root1], this->m_postordered_vertices_2[root2], F1, F2), 
					  MORPHING));
	    
	      return this->register_cost(index, costs.begin()->first, costs.begin()->second)->second.second;
	    }  
	}  
    
    }  

  }//end namespace CADS

}//end namespace SBL

#endif
