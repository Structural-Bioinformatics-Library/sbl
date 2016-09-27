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
// Author(s)     : Frédéric Cazals
//                 Tom Dreyfus
// Contact       : sbl-contact@inria.fr
//                
#ifndef _SBL_GT_ANN_METRIC_SPACE_LAESA_HPP_
#define _SBL_GT_ANN_METRIC_SPACE_LAESA_HPP_

/**
   \file ANN_metric_space_LAESA.hpp
   \brief Nearest neighbor engine designed for metric spaces.
   \author Tom Dreyfus
   \details
   <b>Namespace</b>: GT\n

   <b>Dependency level</b>: 0\n
 
   <b>Dependency list</b> : None\n
 
   <b>External Dependency list</b> : None
*/

#ifndef _STL_VECTOR_
#define _STL_VECTOR_
#include <vector>
#endif

#ifndef _STL_QUEUE_
#define _STL_QUEUE_
#include <queue>
#endif

#ifndef _STL_ASSERT_H_
#define _STL_ASSERT_H_
#include <assert.h>
#endif

#ifndef _STL_ALGORITHM_
#define _STL_ALGORITHM_
#include <algorithm>
#endif

#ifndef _STL_LIMITS_
#define _STL_LIMITS_
#include <limits>
#endif

#ifndef _BOOST_ITERATOR_TRANSFORM_ITERATOR_HPP_
#define _BOOST_ITERATOR_TRANSFORM_ITERATOR_HPP_
#include <boost/iterator/transform_iterator.hpp>
#endif

namespace SBL
{
  
  namespace GT
  {

    //List of classes
    template<class GetDistance, bool ExcludedPivots> class T_ANN_metric_space_LAESA;


    /**
       \sbl_add_package_main_class{Spatial_search, T_ANN_metric_space_LAESA,
       Nearest neighbor engine designed for metric spaces.,

       \details ...
       }
    */
    template<class GetDistance, bool ExcludedPivots = false>
    class T_ANN_metric_space_LAESA
    {

      //Types

    public:

      typedef T_ANN_metric_space_LAESA<GetDistance, ExcludedPivots>   Self;

      typedef GetDistance                                           Get_distance;

      typedef typename GetDistance::Point                           Point;

      typedef typename GetDistance::FT                              FT;

      enum ANN_query_type
	{ 
	  ANN_BY_K,
	  ANN_BY_RANGE
	};

    private:

      typedef std::vector<FT>                                       FT_vector;

      typedef std::pair<FT, unsigned>                               Lower_bound_pair;

      class Is_larger_lower_bound
      {
      public:
	bool operator()(const Lower_bound_pair& p_1, const Lower_bound_pair& p_2)const
	{
	  return p_1.first > p_2.first;
	}
      };

      typedef std::priority_queue<Lower_bound_pair,
				  std::vector<Lower_bound_pair>,
				  Is_larger_lower_bound>Lower_bound_container;

      typedef Lower_bound_container                                 Sorted_neighbors_container;
   
      typedef std::vector<Point>                                Point_vector;

      typedef std::vector<unsigned>                                 Index_vector;

      typedef typename Index_vector::const_iterator                 Indices_iterator;

      class Get_point_from_index
      {
      public:
	typedef Point result_type;
	const Self* m_engine;
	Get_point_from_index(const Self* engine)
	  : m_engine(engine)
	{
	}
	const Point& operator()(unsigned i)const
	{
	  return (*this->m_engine)[i];
	}
      };

    public:

      typedef boost::transform_iterator<Get_point_from_index, 
					Indices_iterator>           Pivots_iterator;

      typedef typename Point_vector::const_iterator                 Points_iterator;

      //Attributes

    private:

      GetDistance*    m_distance;

      bool            m_is_internal_distance;

      FT              m_looseness;

      unsigned        m_number_of_pivots;

      ANN_query_type  m_query_type;

      unsigned        m_number_of_neighbors;

      FT              m_range;

      FT_vector       m_pivot_distances;

      Point_vector    m_points;

      std::vector<bool> m_is_pivots;

      Index_vector    m_pivots;

      //Constructors / Destructors

    public:

      inline T_ANN_metric_space_LAESA(unsigned number_of_pivots = 1);

      inline T_ANN_metric_space_LAESA(GetDistance& distance, unsigned number_of_pivots = 1);

      template <class InputIterator>
      inline T_ANN_metric_space_LAESA(InputIterator begin, InputIterator end, unsigned n = 1);

      template <class InputIterator>
      inline T_ANN_metric_space_LAESA(InputIterator begin, InputIterator end, GetDistance& distance, unsigned n = 1);

      inline ~T_ANN_metric_space_LAESA(void);

      //Functors

    public:

      inline int get_nearest_neighbor(const Point& query, bool self_allowed);

      inline const Point& operator()(const Point& query, bool self_allowed);

      template <class OutputIterator>
      inline OutputIterator operator()(const Point& query, bool self_allowed, OutputIterator out);

      template <class OutputIterator>
      inline OutputIterator operator()(const Point& query, unsigned k, bool self_allowed, OutputIterator out);

      template <class OutputIterator>
      inline OutputIterator operator()(const Point& query, const FT& range, bool self_allowed, OutputIterator out);

      //Accessors

    public:

      inline unsigned get_number_of_pivots(void)const;

      inline unsigned get_number_of_points(void)const;

      inline const Point& get_point(unsigned i)const;

      inline unsigned get_number_of_neighbors(void)const;

      inline const FT& get_range(void)const;

      inline bool is_empty(void)const;

      inline bool is_pivot(unsigned i)const;

      inline const GetDistance& get_distance_function(void)const;

      inline GetDistance& get_distance_function(void);

      //distance between two points of the metric space
      inline FT get_distance(const Point& p, const Point& q)const;
  
      inline const Point& operator[](unsigned i)const;

      inline const FT& get_looseness(void)const;

    private:

      //distance between two points of the metric space
      inline FT get_distance_from_indices(unsigned i, unsigned j);

      //distance between a pivot and a point of the metric space, given by
      //their indices in the current vectors.
      inline const FT& get_pivot_distance(unsigned pivot_index, 
					  unsigned point_index)const;

      //lower bound of the distance between a query and a point w.r.t the
      //given pivot, given by their indices in the current vectors.
      inline FT get_lower_bound(unsigned query_index, unsigned point_index, unsigned pivot_index);

      //return the cumulative distance from the point of idnex point_index
      //to all the pivots. Note: return 0 iff the point is a pivot.
      inline FT get_cumulative_distance(unsigned point_index)const;

      //return the point among all points having the largest
      //cumulative distance to the set of pivots.
      inline unsigned get_farest_point(void)const;

      //return the nearest pivot index to the query given by its index in
      //the curernt vector.
      inline unsigned get_nearest_pivot(unsigned query_index);

      //Modifiers

    private:

      inline void add_point(const Point& point);

      inline void add_pivot(unsigned index);

      inline void remove_last_point(void);

    public:

      inline void set_query_type(ANN_query_type query_type);

      inline void set_number_of_neighbors(unsigned k);

      inline void set_range(const FT& range);

      //add a new point to the database,
      //and return its index. Note that all the distances to the pivots
      //are also computed. The tag allows to skip the search of a similar
      //point if you know that the point was not already inserted.
      inline unsigned add_new_point(const Point& query);

      inline unsigned insert(const Point& query);

      template <class InputIterator>
      inline void insert(InputIterator begin, InputIterator end);

      inline void clear(void);

      inline void set_looseness(const FT& looseness);

      void reset(void);

      void reset(unsigned n);

      //Traversals

    public:

      inline Points_iterator points_begin(void)const;

      inline Points_iterator points_end(void)const;

      inline Pivots_iterator pivots_begin(void)const;

      inline Pivots_iterator pivots_end(void)const;
  
      //Preprocessing

    private:

      //Step 1 of preprocess, store the points
      template <class InputIterator>
      inline void construct_points(InputIterator begin, InputIterator end);

      //Step 2 of preprocess, compute n pivots
      inline void construct_pivots(unsigned n);

      template <class InputIterator>
      inline void build_pivots(InputIterator begin, InputIterator end, 
			       unsigned n);

    public:

      //Build the database with built-in number of pivots
      template <class InputIterator>
      inline void build(InputIterator begin, InputIterator end);

      //Build the database with n pivots
      template <class InputIterator>
      inline void build(InputIterator begin, InputIterator end, unsigned n);

      //Queries

    private:

      inline void collect_lower_bounds(unsigned query_index, unsigned pivot_index, Lower_bound_container& lower_bounds);

      inline unsigned nearest_neighbor_naive(unsigned query_index, bool self_allowed);

      inline unsigned nearest_neighbor(unsigned query_index, unsigned pivot_index,
				       Lower_bound_container& lower_bounds, bool self_allowed);

      inline unsigned nearest_neighbors_naive(unsigned query_index, 
					      Sorted_neighbors_container& sorted_knn, bool self_allowed);

      inline unsigned nearest_neighbors(unsigned query_index, unsigned pivot_index,
					Lower_bound_container& lower_bounds,
					Sorted_neighbors_container& sorted_knn, bool self_allowed);

      inline unsigned nearest_neighbor_of_index(unsigned query_index, bool self_allowed, unsigned recompute_pivots = 0);

      inline const Point& nearest_neighbor_of_point(const Point& query, bool self_allowed, unsigned recompute_pivots = 0);

      template <class OutputIterator>
      inline OutputIterator k_nearest_neighbors_of_index(unsigned query_index, unsigned k, bool self_allowed, OutputIterator out, unsigned recompute_pivots = 0);
      template <class OutputIterator>
      inline OutputIterator k_nearest_neighbors_of_point(const Point& query, unsigned k, bool self_allowed, OutputIterator out, unsigned recompute_pivots = 0);

      //This has to be moved in a RNN instead of KNN
      template <class OutputIterator>
      inline OutputIterator nearest_neighbors_by_range_of_index(unsigned query_index, const FT& range, bool self_allowed, OutputIterator out, unsigned recompute_pivots = 0);
      template <class OutputIterator>
      inline OutputIterator nearest_neighbors_by_range_of_point(const Point& query, const FT& range, bool self_allowed, OutputIterator out, unsigned recompute_pivots = 0);

    };

    //Implementation

    template<class GetDistance, bool ExcludedPivots>
    T_ANN_metric_space_LAESA<GetDistance, ExcludedPivots>::
    T_ANN_metric_space_LAESA(unsigned number_of_pivots)
      : m_distance(new GetDistance()),
	m_is_internal_distance(true),
	m_looseness(0),
	m_number_of_pivots(number_of_pivots),
	m_query_type(ANN_BY_K),
	m_number_of_neighbors(1),
	m_range(1)
    {
    }

    template<class GetDistance, bool ExcludedPivots>
    T_ANN_metric_space_LAESA<GetDistance, ExcludedPivots>::
    T_ANN_metric_space_LAESA(GetDistance& distance, unsigned number_of_pivots)
      : m_distance(&distance),
	m_is_internal_distance(false),
	m_looseness(0),
	m_number_of_pivots(number_of_pivots),
	m_query_type(ANN_BY_K),
	m_number_of_neighbors(1),
	m_range(1)
    {
    }

    template<class GetDistance, bool ExcludedPivots>
    template <class InputIterator>
    T_ANN_metric_space_LAESA<GetDistance, ExcludedPivots>::
    T_ANN_metric_space_LAESA(InputIterator begin, InputIterator end, unsigned n)
      : m_distance(new GetDistance()),
	m_is_internal_distance(true),
	m_looseness(0),
	m_number_of_pivots(n),
	m_query_type(ANN_BY_K),
	m_number_of_neighbors(1),
	m_range(1)
    {
      this->build(begin, end, n);
    }

    template<class GetDistance, bool ExcludedPivots>
    template <class InputIterator>
    T_ANN_metric_space_LAESA<GetDistance, ExcludedPivots>::
    T_ANN_metric_space_LAESA(InputIterator begin, InputIterator end, GetDistance& distance, unsigned n)
      : m_distance(&distance),
	m_is_internal_distance(false),
	m_looseness(0),
	m_number_of_pivots(n),
	m_query_type(ANN_BY_K),
	m_number_of_neighbors(1),
	m_range(1)
    {
      this->build(begin, end, n);
    }

    template<class GetDistance, bool ExcludedPivots>
    T_ANN_metric_space_LAESA<GetDistance, ExcludedPivots>::
    ~T_ANN_metric_space_LAESA(void)
    {
      if(this->m_is_internal_distance)
	delete this->m_distance;
    }

    template<class GetDistance, bool ExcludedPivots>
    int
    T_ANN_metric_space_LAESA<GetDistance, ExcludedPivots>::
    get_nearest_neighbor(const Point& query, bool self_allowed)
    {
      unsigned query_index = this->add_new_point(query);
      int nn = this->nearest_neighbor_of_index(query_index, self_allowed);
      this->remove_last_point();
      return nn;
    }
    
    template<class GetDistance, bool ExcludedPivots>
    const typename GetDistance::Point&
    T_ANN_metric_space_LAESA<GetDistance, ExcludedPivots>::
    operator()(const Point& query, bool self_allowed)
    {
      return this->nearest_neighbor_of_point(query, self_allowed);
    }

    template<class GetDistance, bool ExcludedPivots>
    template <class OutputIterator>
    OutputIterator
    T_ANN_metric_space_LAESA<GetDistance, ExcludedPivots>::
    operator()(const Point& query, bool self_allowed, OutputIterator out)
    {
      switch(this->m_query_type)
	{
	case ANN_BY_K    : return this->k_nearest_neighbors_of_point(query, this->m_number_of_neighbors, self_allowed, out);
	case ANN_BY_RANGE: return this->nearest_neighbors_by_range_of_point(query, this->m_range, self_allowed, out);
	default          : assert(false);
	}
    }

    template<class GetDistance, bool ExcludedPivots>
    template <class OutputIterator>
    OutputIterator
    T_ANN_metric_space_LAESA<GetDistance, ExcludedPivots>::
    operator()(const Point& query, const FT& range, bool self_allowed, OutputIterator out)
    {
      return this->nearest_neighbors_by_range_of_point(query, this->m_range, self_allowed, out);
    }

    template<class GetDistance, bool ExcludedPivots>
    template <class OutputIterator>
    OutputIterator
    T_ANN_metric_space_LAESA<GetDistance, ExcludedPivots>::
    operator()(const Point& query, unsigned k, bool self_allowed,  OutputIterator out)
    {
      return this->k_nearest_neighbors_of_point(query, k, self_allowed, out);
    }

    template<class GetDistance, bool ExcludedPivots>
    unsigned T_ANN_metric_space_LAESA<GetDistance, ExcludedPivots>::
    get_number_of_pivots(void)const
    {
      return this->m_pivots.size();
    }

    template<class GetDistance, bool ExcludedPivots>
    const typename T_ANN_metric_space_LAESA<GetDistance, ExcludedPivots>::Point& T_ANN_metric_space_LAESA<GetDistance, ExcludedPivots>::
    get_point(unsigned i)const
    {
      return this->m_points[i];
    }
    
    template<class GetDistance, bool ExcludedPivots>
    unsigned T_ANN_metric_space_LAESA<GetDistance, ExcludedPivots>::
    get_number_of_points(void)const
    {
      return this->m_points.size();
    }

    template<class GetDistance, bool ExcludedPivots>
    unsigned T_ANN_metric_space_LAESA<GetDistance, ExcludedPivots>::
    get_number_of_neighbors(void)const
    {
      return this->m_number_of_neighbors;
    }

    template<class GetDistance, bool ExcludedPivots>
    const typename T_ANN_metric_space_LAESA<GetDistance, ExcludedPivots>::FT&
    T_ANN_metric_space_LAESA<GetDistance, ExcludedPivots>::
    get_range(void)const
    {
      return this->m_range;
    }

    template<class GetDistance, bool ExcludedPivots>
    bool T_ANN_metric_space_LAESA<GetDistance, ExcludedPivots>::
    is_empty(void)const
    {
      return this->get_number_of_points() == 0;
    }

    template<class GetDistance, bool ExcludedPivots>
    bool T_ANN_metric_space_LAESA<GetDistance, ExcludedPivots>::
    is_pivot(unsigned i)const
    {
      assert(i < this->m_is_pivots.size());
      return this->m_is_pivots[i];
    }

    template<class GetDistance, bool ExcludedPivots>
    GetDistance& T_ANN_metric_space_LAESA<GetDistance, ExcludedPivots>::
    get_distance_function(void)
    {
      return *this->m_distance;
    }

    template<class GetDistance, bool ExcludedPivots>
    const GetDistance& T_ANN_metric_space_LAESA<GetDistance, ExcludedPivots>::
    get_distance_function(void)const
    {
      return *this->m_distance;
    }

    template<class GetDistance, bool ExcludedPivots>
    typename T_ANN_metric_space_LAESA<GetDistance, ExcludedPivots>::FT 
    T_ANN_metric_space_LAESA<GetDistance, ExcludedPivots>::
    get_distance(const Point& p, const Point& q)const
    {
      return (*this->m_distance)(p, q);
    }

    template<class GetDistance, bool ExcludedPivots>
    typename T_ANN_metric_space_LAESA<GetDistance, ExcludedPivots>::FT 
    T_ANN_metric_space_LAESA<GetDistance, ExcludedPivots>::
    get_distance_from_indices(unsigned i, unsigned j)
    {
      return this->get_distance(this->m_points[i], this->m_points[j]);
    }

    template<class GetDistance, bool ExcludedPivots>
    const typename GetDistance::Point&
    T_ANN_metric_space_LAESA<GetDistance, ExcludedPivots>::
    operator[](unsigned i)const
    {
      assert(i < this->m_points.size());
      return this->m_points[i];
    }
  
    template<class GetDistance, bool ExcludedPivots>
    const typename T_ANN_metric_space_LAESA<GetDistance, ExcludedPivots>::FT& 
    T_ANN_metric_space_LAESA<GetDistance, ExcludedPivots>::
    get_looseness(void)const
    {
      return this->m_looseness;
    }

    template<class GetDistance, bool ExcludedPivots>
    const typename T_ANN_metric_space_LAESA<GetDistance, ExcludedPivots>::FT&
    T_ANN_metric_space_LAESA<GetDistance, ExcludedPivots>::
    get_pivot_distance(unsigned pivot_index, unsigned point_index)const
    {
      assert(pivot_index < this->m_number_of_pivots);
      assert(point_index < this->get_number_of_points());
      assert(point_index*this->m_number_of_pivots + pivot_index < this->m_pivot_distances.size());
      assert(this->m_pivot_distances[point_index*this->m_number_of_pivots + pivot_index] >= 0);
      return this->m_pivot_distances[point_index*this->m_number_of_pivots + pivot_index];
    }

    template<class GetDistance, bool ExcludedPivots>
    typename T_ANN_metric_space_LAESA<GetDistance, ExcludedPivots>::FT
    T_ANN_metric_space_LAESA<GetDistance, ExcludedPivots>::
    get_lower_bound(unsigned query_index, unsigned point_index, unsigned pivot_index)
    {    
      const FT& pq = this->get_pivot_distance(pivot_index, query_index);
      const FT& pp = this->get_pivot_distance(pivot_index, point_index);

      if(pq > pp)
	return pq - pp;
      else
	return pp - pq;
    }

    template<class GetDistance, bool ExcludedPivots>
    typename T_ANN_metric_space_LAESA<GetDistance, ExcludedPivots>::FT
    T_ANN_metric_space_LAESA<GetDistance, ExcludedPivots>::
    get_cumulative_distance(unsigned point_index)const
    {
      FT cumulative_distance = 0;
      for(unsigned i = 0; i < this->m_pivots.size(); i++)
	{
	  const FT& distance = this->get_pivot_distance(i, point_index);
	  if(distance == 0)
	    return 0;
	  cumulative_distance += distance;
	}

      return cumulative_distance;
    }

    template<class GetDistance, bool ExcludedPivots>
    unsigned T_ANN_metric_space_LAESA<GetDistance, ExcludedPivots>::
    get_farest_point(void)const
    {
      FT max_cumulative_distance = 0;
      unsigned i_max = 0;

      for(unsigned i = 0; i < this->m_points.size(); i++)
	{
	  FT cumulative_distance = this->get_cumulative_distance(i);
	  if(max_cumulative_distance < cumulative_distance)
	    {
	      i_max = i;
	      max_cumulative_distance = cumulative_distance;
	    }
	}

      return i_max;
    }

    template<class GetDistance, bool ExcludedPivots>
    unsigned T_ANN_metric_space_LAESA<GetDistance, ExcludedPivots>::
    get_nearest_pivot(unsigned query_index)
    {
      unsigned pivot_index = 0;
      while(pivot_index < this->get_number_of_pivots())
	pivot_index++;
  
      if(pivot_index == this->get_number_of_pivots())
	return 0;

      for(unsigned i = pivot_index+1; i < this->get_number_of_pivots(); i++)
	if(this->get_pivot_distance(pivot_index, query_index) > this->get_pivot_distance(i, query_index))
	  pivot_index = i;
      
      return pivot_index;
    }


    template<class GetDistance, bool ExcludedPivots>
    void T_ANN_metric_space_LAESA<GetDistance, ExcludedPivots>::
    add_point(const Point& point)
    {
      this->m_points.push_back(point);
      this->m_is_pivots.push_back(false);
    }

    template<class GetDistance, bool ExcludedPivots>
    void T_ANN_metric_space_LAESA<GetDistance, ExcludedPivots>::
    add_pivot(unsigned index)
    {
      this->m_pivots.push_back(index);
      for(unsigned i = 0; i < this->m_points.size(); i++)
	this->m_pivot_distances[this->m_number_of_pivots*i + (this->m_pivots.size() - 1)] = this->get_distance_from_indices(i, index);
    }

    template<class GetDistance, bool ExcludedPivots>
    void T_ANN_metric_space_LAESA<GetDistance, ExcludedPivots>::
    remove_last_point(void)
    {
      this->m_is_pivots.pop_back();
      this->m_points.pop_back();
      for(unsigned i = 0; i < this->get_number_of_pivots(); i++)
	this->m_pivot_distances.pop_back();
    }

    template<class GetDistance, bool ExcludedPivots>
    void T_ANN_metric_space_LAESA<GetDistance, ExcludedPivots>::
    set_query_type(ANN_query_type query_type)
    {
      this->m_query_type = query_type;
    }

    template<class GetDistance, bool ExcludedPivots>
    void T_ANN_metric_space_LAESA<GetDistance, ExcludedPivots>::
    set_number_of_neighbors(unsigned k)
    {
      this->m_number_of_neighbors = k;
    }

    template<class GetDistance, bool ExcludedPivots>
    void T_ANN_metric_space_LAESA<GetDistance, ExcludedPivots>::
    set_range(const FT& range)
    {
      this->m_range = range;
    }

    template<class GetDistance, bool ExcludedPivots>
    unsigned T_ANN_metric_space_LAESA<GetDistance, ExcludedPivots>::
    add_new_point(const Point& query)
    {
      this->add_point(query);

      for(unsigned i = 0; i < this->m_pivots.size(); i++)
	this->m_pivot_distances.push_back
	  (this->get_distance(query, this->m_points[this->m_pivots[i] ]));

      return this->get_number_of_points() - 1;
    }

    template<class GetDistance, bool ExcludedPivots>
    unsigned T_ANN_metric_space_LAESA<GetDistance, ExcludedPivots>::
    insert(const Point& query)
    {
      unsigned i = this->add_new_point(query);
      if(this->m_pivots.size() < this->m_number_of_pivots &&
	 this->m_points.size() >= this->m_number_of_pivots)
	this->reset();
      return i;
    }

    template<class GetDistance, bool ExcludedPivots>
    template <class InputIterator>
    void T_ANN_metric_space_LAESA<GetDistance, ExcludedPivots>::
    insert(InputIterator begin, InputIterator end)
    {
      for(InputIterator it = begin; it != end; it++)
	this->insert(*it);
    }

    template<class GetDistance, bool ExcludedPivots>
    void T_ANN_metric_space_LAESA<GetDistance, ExcludedPivots>::clear(void)
    {
      this->m_points.clear();
      this->m_pivots.clear();
      this->m_is_pivots.clear();
      this->m_pivot_distances.clear();
    }

    template<class GetDistance, bool ExcludedPivots>
    void T_ANN_metric_space_LAESA<GetDistance, ExcludedPivots>::reset(unsigned n)
    {
      for(unsigned i = 0; i < this->m_pivots.size(); i++)
	this->m_is_pivots[this->m_pivots[i]] = false;
      this->m_number_of_pivots = n;
      this->m_pivots.clear();
      this->m_pivot_distances.clear();
      this->construct_pivots(n);
    }

    template<class GetDistance, bool ExcludedPivots>
    void T_ANN_metric_space_LAESA<GetDistance, ExcludedPivots>::reset(void)
    {
      this->reset(this->m_number_of_pivots);
    }
  
    template<class GetDistance, bool ExcludedPivots>
    void
    T_ANN_metric_space_LAESA<GetDistance, ExcludedPivots>::
    set_looseness(const FT& looseness)
    {
      this->m_looseness = looseness;
    }

    template<class GetDistance, bool ExcludedPivots>
    typename T_ANN_metric_space_LAESA<GetDistance, ExcludedPivots>::Points_iterator 
    T_ANN_metric_space_LAESA<GetDistance, ExcludedPivots>::points_begin(void)const
    {
      return this->m_points.begin();
    }

    template<class GetDistance, bool ExcludedPivots>
    typename T_ANN_metric_space_LAESA<GetDistance, ExcludedPivots>::Points_iterator 
    T_ANN_metric_space_LAESA<GetDistance, ExcludedPivots>::points_end(void)const
    {
      return this->m_points.end();
    }

    template<class GetDistance, bool ExcludedPivots>
    typename T_ANN_metric_space_LAESA<GetDistance, ExcludedPivots>::Pivots_iterator 
    T_ANN_metric_space_LAESA<GetDistance, ExcludedPivots>::pivots_begin(void)const
    {
      return Pivots_iterator(this->m_pivots.begin(), Get_point_from_index(this));
    }

    template<class GetDistance, bool ExcludedPivots>
    typename T_ANN_metric_space_LAESA<GetDistance, ExcludedPivots>::Pivots_iterator 
    T_ANN_metric_space_LAESA<GetDistance, ExcludedPivots>::pivots_end(void)const
    {
      return Pivots_iterator(this->m_pivots.end(), Get_point_from_index(this));
    }

    template<class GetDistance, bool ExcludedPivots>
    template <class InputIterator>
    void T_ANN_metric_space_LAESA<GetDistance, ExcludedPivots>::
    construct_points(InputIterator begin, InputIterator end)
    {
      for(InputIterator it = begin; it != end; it++)
	this->add_point(*it);
    }

    template<class GetDistance, bool ExcludedPivots>
    void T_ANN_metric_space_LAESA<GetDistance, ExcludedPivots>::
    construct_pivots(unsigned n)
    {
      assert(this->m_pivots.size() == 0);
      assert(n > 0);
      assert(this->m_points.size() >= n);
  
      this->m_pivot_distances.resize(this->m_points.size()*n, -1);  

      this->add_pivot(0);
      while(this->m_pivots.size() < n)
	this->add_pivot(this->get_farest_point());
    }

    template<class GetDistance, bool ExcludedPivots>
    template <class InputIterator>
    void T_ANN_metric_space_LAESA<GetDistance, ExcludedPivots>::
    build_pivots(InputIterator begin, InputIterator end, unsigned n)
    {
      assert(this->is_empty());

      this->construct_points(begin, end);
      this->construct_pivots(n);
    }

    template<class GetDistance, bool ExcludedPivots>
    template <class InputIterator>
    void T_ANN_metric_space_LAESA<GetDistance, ExcludedPivots>::
    build(InputIterator begin, InputIterator end)
    {
      this->build_pivots(begin, end, this->m_number_of_pivots);
    }

    template<class GetDistance, bool ExcludedPivots>
    template <class InputIterator>
    void T_ANN_metric_space_LAESA<GetDistance, ExcludedPivots>::
    build(InputIterator begin, InputIterator end, unsigned n)
    {
      this->clear();
      this->m_number_of_pivots = n;
      this->build_pivots(begin, end, n);
    }

    template<class GetDistance, bool ExcludedPivots>
    void
    T_ANN_metric_space_LAESA<GetDistance, ExcludedPivots>::
    collect_lower_bounds(unsigned query_index, unsigned pivot_index, Lower_bound_container& lower_bounds)
    {
      for(unsigned i = 0; i < this->get_number_of_points(); i++)
	if(query_index != i)
	  lower_bounds.push(std::make_pair(this->get_lower_bound(query_index, i, pivot_index), i));
    }

    template<class GetDistance, bool ExcludedPivots>
    unsigned T_ANN_metric_space_LAESA<GetDistance, ExcludedPivots>::
    nearest_neighbor_naive(unsigned query_index, bool self_allowed)
    {  
      //if less than two points, it is this point
      if(this->m_points.size() <= 1)
	return query_index;

      unsigned index = query_index;
      FT min = -1;
      for(unsigned i = 0; i < this->m_points.size(); i++)
	if(!ExcludedPivots || !this->is_pivot(i))
	  if(i != query_index)
	    {
	      FT d = this->get_distance_from_indices(query_index, i);
	      if(!self_allowed && d == 0)
		continue;
	      if(min < 0 || d < min)
		{
		  min = d;
		  index = i;
		}
	    }
      return index;
    }

    template<class GetDistance, bool ExcludedPivots>
    unsigned T_ANN_metric_space_LAESA<GetDistance, ExcludedPivots>::
    nearest_neighbor(unsigned query_index, unsigned pivot_index, Lower_bound_container& lower_bounds, bool self_allowed)
    {  
      unsigned min_index = this->m_pivots[pivot_index];
      FT min_distance = this->get_distance_from_indices(min_index, query_index);
      while(!lower_bounds.empty())
	{
	  const std::pair<FT, unsigned>& pair = lower_bounds.top();
	  lower_bounds.pop();
	  if((!ExcludedPivots || !this->is_pivot(pair.second)) && 
	     pair.first > min_distance - this->get_looseness())
	    break;
	  else
	    {
	      FT distance = this->get_distance_from_indices(query_index, pair.second);
	      //if the same point, we do not want it.
	      if(!self_allowed && distance == 0)
		continue;
	      if(distance < min_distance)
		{
		  min_index = pair.second;
		  min_distance = distance;
		}
	    }
	}
  
      return min_index;  
    }

    template<class GetDistance, bool ExcludedPivots>
    unsigned T_ANN_metric_space_LAESA<GetDistance, ExcludedPivots>::
    nearest_neighbors_naive(unsigned query_index,
			    Sorted_neighbors_container& sorted_knn, bool self_allowed)
    {  
      for(unsigned i = 0; i < this->m_points.size(); i++)
	if(i != query_index)
	  {
	    FT distance = this->get_distance_from_indices(query_index, i);
	    if(self_allowed || distance > 0)
	      sorted_knn.push(std::make_pair(distance, i));
	  }
      return sorted_knn.size();
    }

    template<class GetDistance, bool ExcludedPivots>
    unsigned T_ANN_metric_space_LAESA<GetDistance, ExcludedPivots>::
    nearest_neighbors(unsigned query_index, unsigned pivot_index, 
		      Lower_bound_container& lower_bounds,
		      Sorted_neighbors_container& sorted_knn, bool self_allowed)
    {  
      unsigned min_index = this->m_pivots[pivot_index];

      FT min_distance = this->get_distance_from_indices(min_index, query_index);
      sorted_knn.push(std::make_pair(min_distance, min_index));

      while(!lower_bounds.empty())
	{
	  unsigned point_index = lower_bounds.top().second;
	  const FT& lower_bound = lower_bounds.top().first;
	  lower_bounds.pop();
      
	  if((!ExcludedPivots || !this->is_pivot(point_index)) && 
	     lower_bound > min_distance - this->get_looseness())
	    break;
	  else
	    {
	      FT distance = this->get_distance_from_indices(query_index, point_index);
	      //if the same point, we do not want it.
	      if(!self_allowed && distance == 0)
		continue;
	      sorted_knn.push(std::make_pair(distance, point_index));
	      if(distance < min_distance)
		{
		  min_distance = distance;
		  min_index = point_index;
		}
	    }

	}
  
      return sorted_knn.size();  
    }

    template<class GetDistance, bool ExcludedPivots>
    unsigned T_ANN_metric_space_LAESA<GetDistance, ExcludedPivots>::
    nearest_neighbor_of_index(unsigned query_index, bool self_allowed, unsigned recompute_pivots)
    {  
      if(recompute_pivots > 0)
	this->reset(recompute_pivots);
    
      if(this->m_pivots.empty())
	return this->nearest_neighbor_naive(query_index, self_allowed);

      //Step 1
      unsigned pivot_index = this->get_nearest_pivot(query_index);

      //Step 2
      //Using a heap is a lot faster than using a multimap
      Lower_bound_container lower_bounds;
      this->collect_lower_bounds(query_index, pivot_index, lower_bounds);

      //Step 3
      return this->nearest_neighbor(query_index, pivot_index, lower_bounds, self_allowed);
    }

    template<class GetDistance, bool ExcludedPivots>
    const typename GetDistance::Point&
    T_ANN_metric_space_LAESA<GetDistance, ExcludedPivots>::
    nearest_neighbor_of_point(const Point& query, bool self_allowed, unsigned recompute_pivots)
    {  
      unsigned query_index = this->add_new_point(query);
      const Point& nn = (*this)[this->nearest_neighbor_of_index(query_index, self_allowed, recompute_pivots)];
      this->remove_last_point();
      return nn;
    }

    template<class GetDistance, bool ExcludedPivots>
    template <class OutputIterator>
    OutputIterator T_ANN_metric_space_LAESA<GetDistance, ExcludedPivots>::
    k_nearest_neighbors_of_index(unsigned query_index, unsigned k, bool self_allowed, OutputIterator out, unsigned recompute_pivots)
    {
      if(recompute_pivots > 0)
	this->reset(recompute_pivots);
    
      Sorted_neighbors_container sorted_knn;

      if(this->m_pivots.empty())
	this->nearest_neighbors_naive(query_index, sorted_knn, self_allowed);
      else
	{
	  //Step 1
	  unsigned pivot_index = this->get_nearest_pivot(query_index);
      
	  //Step 2
	  //Using a heap is a lot faster than using a multimap
	  Lower_bound_container lower_bounds;
	  this->collect_lower_bounds(query_index, pivot_index, lower_bounds);
      
	  //Step 3
	  this->nearest_neighbors(query_index, pivot_index, lower_bounds, sorted_knn, self_allowed);
	}

      //Step 4
      unsigned i = 0;
      while(!sorted_knn.empty() && i < k)
	{
	  *out = sorted_knn.top().second;
	  out++;
	  sorted_knn.pop();
	  i++;
	}
      return out;
    }

    template<class GetDistance, bool ExcludedPivots>
    template <class OutputIterator>
    OutputIterator T_ANN_metric_space_LAESA<GetDistance, ExcludedPivots>::
    k_nearest_neighbors_of_point(const Point& query, unsigned k, bool self_allowed, OutputIterator out, unsigned recompute_pivots)
    {  
      unsigned query_index = this->add_new_point(query);
      std::vector<unsigned> indices;
      this->k_nearest_neighbors_of_index(query_index, k, self_allowed, std::back_inserter(indices), recompute_pivots);
      for(unsigned i = 0; i < indices.size(); i++)
	{  
	  *out = (*this)[indices[i] ];
	  out++;
	}
      this->remove_last_point();
      return out;
    }


    template<class GetDistance, bool ExcludedPivots>
    template <class OutputIterator>
    OutputIterator T_ANN_metric_space_LAESA<GetDistance, ExcludedPivots>::
    nearest_neighbors_by_range_of_index(unsigned query_index, const FT& range, bool self_allowed, OutputIterator out, unsigned recompute_pivots)
    {
      if(recompute_pivots > 0)
	this->reset(recompute_pivots);

    
      Sorted_neighbors_container sorted_knn;

      if(this->m_pivots.empty())
	this->nearest_neighbors_naive(query_index, sorted_knn, self_allowed);
      else
	{
	  //Step 1
	  unsigned pivot_index = this->get_nearest_pivot(query_index);
      
	  //Step 2
	  //Using a heap is a lot faster than using a multimap
	  Lower_bound_container lower_bounds;
	  this->collect_lower_bounds(query_index, pivot_index, lower_bounds);
      
	  //Step 3
	  this->nearest_neighbors(query_index, pivot_index, lower_bounds, sorted_knn, self_allowed);
	}

      //Step 4
      while(!sorted_knn.empty() && sorted_knn.top().first <= range)
	{
	  *out = sorted_knn.top().second;
	  out++;
	  sorted_knn.pop();
	}
    
      return out;
    }

    template<class GetDistance, bool ExcludedPivots>
    template <class OutputIterator>
    OutputIterator T_ANN_metric_space_LAESA<GetDistance, ExcludedPivots>::
    nearest_neighbors_by_range_of_point(const Point& query, const FT& range, bool self_allowed, OutputIterator out, unsigned recompute_pivots)
    {  
      unsigned query_index = this->add_new_point(query);
      std::vector<unsigned> indices;
      this->nearest_neighbors_by_range_of_index(query_index, range, self_allowed, std::back_inserter(indices), recompute_pivots);
      for(unsigned i = 0; i < indices.size(); i++)
	{  
	  *out = (*this)[indices[i] ];
	  out++;
	}
      this->remove_last_point();
      return out;
    }

  }//end namespace GT

}//end namespace SBL

#endif
