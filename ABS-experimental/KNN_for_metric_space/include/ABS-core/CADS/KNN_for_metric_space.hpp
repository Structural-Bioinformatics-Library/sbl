#ifndef _KNN_FOR_METRIC_SPACE_HPP_
#define _KNN_FOR_METRIC_SPACE_HPP_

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

#ifndef _CADS_UNION_FIND_HPP_
#include "ABS-core/CADS/Union_find.hpp"
#endif


namespace CADS
{

//List of classes
template<class Point, class Distance> class T_KNN_for_metric_space;

template<class _Point, class _Distance>
class T_KNN_for_metric_space
{

  //Types

public:

  typedef _Point                                    Point;

  typedef _Distance                                 Distance;

  typedef T_KNN_for_metric_space<Point, Distance>   Self;

  typedef typename Distance::NT                     NT;

  typedef std::vector<Point>                        Point_vector;

  typedef std::vector<unsigned>                     Index_vector;

  typedef typename Point_vector::const_iterator     Point_iterator;

  typedef typename Index_vector::const_iterator     Index_iterator;

  typedef std::vector<NT>                           NT_vector;

  typedef std::pair<NT, unsigned>                   Lower_bound_pair;

  struct Is_larger_lower_bound
  {
    bool operator()(const Lower_bound_pair& p_1, const Lower_bound_pair& p_2)const
    {
      return p_1.first > p_2.first;
    }
  };

  typedef std::priority_queue<Lower_bound_pair,
			      std::vector<Lower_bound_pair>,
			      Is_larger_lower_bound>Lower_bound_container;

  typedef Lower_bound_container                     Sorted_neighbors_container;

  typedef Union_find_default                        Union_find;

  enum Union_find_mode
  {
    NO_MODE,
    INFINITE_IN_SAME_CC_MODE,
    INFINITE_IN_DIFF_CC_MODE
  };

  //Attributes

private:

  bool            m_is_internal_distance;

  Distance*       m_distance;

  Point_vector    m_points;

  Index_vector    m_pivots;

  NT_vector       m_pivot_distances;

  Union_find      m_union_find;

  Union_find_mode m_union_find_mode;

  NT              m_looseness;

  //Constructors / Destructors

public:

  inline T_KNN_for_metric_space(Union_find_mode union_find_mode = NO_MODE);

  inline T_KNN_for_metric_space(Distance& distance, Union_find_mode union_find_mode = NO_MODE);

  template <class InputIterator>
  inline T_KNN_for_metric_space(InputIterator begin, InputIterator end, unsigned n, 
				Union_find_mode union_find_mode = NO_MODE);

  template <class InputIterator>
  inline T_KNN_for_metric_space(InputIterator begin, InputIterator end, unsigned n,
				Distance& distance, 
				Union_find_mode union_find_mode = NO_MODE);

  inline ~T_KNN_for_metric_space(void);

  //Accessors

public:

  inline unsigned get_number_of_pivots(void)const;

  inline unsigned get_number_of_points(void)const;

  inline bool is_empty(void)const;

  inline const Distance& get_distance_function(void)const;

  inline Distance& get_distance_function(void);

  //distance between two points of the metric space
  inline NT get_distance(const Point& p, const Point& q)const;

  //distance between two points of the metric space
  inline NT get_distance(unsigned i, unsigned j);

  //find the index of a point in linear time. Return thesize of the
  //container if it is not inside.
  inline unsigned get_point_index(const Point& point);

  //find the index of a point in linear time. Return thesize of the
  //container if it is not inside.
  inline const Point& get_point_of_index(unsigned i);
  
  inline const Point& operator[](unsigned i);

  inline const NT& get_looseness(void)const;

private:

  inline NT get_infinity(void)const;

  inline bool is_infinite_distance(unsigned p_index, unsigned q_index);

  //distance between a pivot and a point of the metric space, given by
  //their indices in the current vectors.
  inline const NT& get_pivot_distance(unsigned pivot_index, 
				      unsigned point_index)const;

  //lower bound of the distance between a query and a point w.r.t the
  //given pivot, given by their indices in the current vectors.
  inline NT get_lower_bound(unsigned query_index, unsigned point_index, unsigned pivot_index);

  //return the cumulative distance from the point to the pivots in the
  //range [begin, end). Note: return 0 iff the point is a pivot.
  template <class InputIterator>
  inline NT get_cumulative_distance(const Point& point, 
				    InputIterator begin, InputIterator end)const;

  //return the point in the range [begin, end) having the largest
  //cumulative distance to the set of pivots.
  template <class InputIterator>
  inline unsigned get_farest_point(InputIterator begin, InputIterator end)const;

  //return the nearest pivot index to the query given by its index in
  //the curernt vector.
  inline unsigned get_nearest_pivot(unsigned query_index);

  //Modifiers

private:

  inline void add_point(const Point& point);

  inline void add_pivot(unsigned index);

  inline void remove_last_point(void);

public:

  //add the query to the set of points if it does not already exists,
  //and return its index. Note that all the distances to the pivots
  //are also computed. The tag allows to skip the search of a similar
  //point if you know that the point was not already inserted.
  inline unsigned add_new_point(const Point& query);

  inline void clear(void);

  inline void set_looseness(const NT& looseness);

  void reset(void);

  //Traversals

public:

  inline Point_iterator points_begin(void)const;

  inline Point_iterator points_end(void)const;

  inline Index_iterator pivots_begin(void)const;

  inline Index_iterator pivots_end(void)const;
  
  //Union-Find

public:
    
  inline void set_infinite_in_same_cc_mode(void);
  
  inline void set_infinite_in_diff_cc_mode(void);
  
  inline void set_no_union_find_mode(void);

  inline void union_point_sets(unsigned p, unsigned q);

  inline void reset_union_find(void);

  inline bool are_in_same_connected_component(unsigned p, unsigned q);
  
  //Preprocessing

private:

  //Step 1 of preprocess, store the points
  template <class InputIterator>
  inline void construct_points(InputIterator begin, InputIterator end);

  //Step 2 of preprocess, compute n pivots
  template <class InputIterator>
  inline void construct_pivots(InputIterator begin, InputIterator end, unsigned n);

  inline void construct_pivots(unsigned n);

  //Step 3 of preprocess, compute all the distances and store them
  inline void construct_distances(void);

public:

  template <class InputIterator>
  inline void build_pivots(InputIterator begin, InputIterator end, 
			   unsigned n);

  inline void build_distances(void);

  //Build the database with n pivots
  template <class InputIterator>
  inline void build(InputIterator begin, InputIterator end, unsigned n);

  //Queries

private:

  inline void collect_lower_bounds(unsigned query_index, unsigned pivot_index, Lower_bound_container& lower_bounds);

  inline unsigned nearest_neighbor(unsigned query_index, unsigned pivot_index,
				   Lower_bound_container& lower_bounds);

  inline unsigned nearest_neighbors(unsigned query_index, unsigned pivot_index,
				    Lower_bound_container& lower_bounds,
				    Sorted_neighbors_container& sorted_knn);

  
public:
  //The tag allows to skip the search of a similar point if you know
  //that the point was not already inserted.

  inline unsigned nearest_neighbor_of_index(unsigned query_index, unsigned recompute_pivots = 0);

  inline const Point& nearest_neighbor_of_point(const Point& query, unsigned recompute_pivots = 0);

  //compute the k neighbors tha might not be the kNN. The tag allows
  //to skip the search of a similar point if you know that the point
  //was not already inserted.
  template <class OutputIterator>
  inline OutputIterator k_nearest_neighbors_of_index(unsigned query_index, unsigned k, OutputIterator out, unsigned recompute_pivots = 0);
  template <class OutputIterator>
  inline OutputIterator k_nearest_neighbors_of_point(const Point& query, unsigned k, OutputIterator out, unsigned recompute_pivots = 0);

  template <class OutputIterator>
  inline OutputIterator nearest_neighbors_by_range_of_index(unsigned query_index, const NT& range, OutputIterator out, unsigned recompute_pivots = 0);
  template <class OutputIterator>
  inline OutputIterator nearest_neighbors_by_range_of_point(const Point& query, const NT& range, OutputIterator out, unsigned recompute_pivots = 0);

};

//Implementation

template<class Point, class Distance>
T_KNN_for_metric_space<Point, Distance>::
T_KNN_for_metric_space(Union_find_mode union_find_mode)
  : m_distance(new Distance()),
    m_is_internal_distance(true),
    m_union_find_mode(union_find_mode),
    m_looseness(0)
{
}

template<class Point, class Distance>
T_KNN_for_metric_space<Point, Distance>::
T_KNN_for_metric_space(Distance& distance, Union_find_mode union_find_mode)
  : m_distance(&distance),
    m_is_internal_distance(false),
    m_union_find_mode(union_find_mode),
    m_looseness(0)
{
}

template<class Point, class Distance>
template <class InputIterator>
T_KNN_for_metric_space<Point, Distance>::
T_KNN_for_metric_space(InputIterator begin, InputIterator end, unsigned n,
		       Union_find_mode union_find_mode)
  : m_distance(new Distance()),
    m_is_internal_distance(true),
    m_union_find_mode(union_find_mode),
    m_looseness(0)
{
  this->build(begin, end, n);
}

template<class Point, class Distance>
template <class InputIterator>
T_KNN_for_metric_space<Point, Distance>::
T_KNN_for_metric_space(InputIterator begin, InputIterator end, unsigned n,
		       Distance& distance, Union_find_mode union_find_mode)
  : m_distance(&distance),
    m_is_internal_distance(false),
    m_union_find_mode(union_find_mode),
    m_looseness(0)
{
  this->build(begin, end, n);
}

template<class Point, class Distance>
T_KNN_for_metric_space<Point, Distance>::
~T_KNN_for_metric_space(void)
{
  if(this->m_is_internal_distance)
    delete this->m_distance;
}

template<class Point, class Distance>
unsigned T_KNN_for_metric_space<Point, Distance>::
get_number_of_pivots(void)const
{
  return this->m_pivots.size();
}

template<class Point, class Distance>
unsigned T_KNN_for_metric_space<Point, Distance>::
get_number_of_points(void)const
{
  return this->m_points.size();
}

template<class Point, class Distance>
bool T_KNN_for_metric_space<Point, Distance>::
is_empty(void)const
{
  return this->get_number_of_points() == 0;
}

template<class Point, class Distance>
Distance& T_KNN_for_metric_space<Point, Distance>::
get_distance_function(void)
{
  return *this->m_distance;
}

template<class Point, class Distance>
const Distance& T_KNN_for_metric_space<Point, Distance>::
get_distance_function(void)const
{
  return *this->m_distance;
}

template<class Point, class Distance>
typename T_KNN_for_metric_space<Point, Distance>::NT 
T_KNN_for_metric_space<Point, Distance>::
get_distance(const Point& p, const Point& q)const
{
  return (*this->m_distance)(p, q);
}

template<class Point, class Distance>
typename T_KNN_for_metric_space<Point, Distance>::NT 
T_KNN_for_metric_space<Point, Distance>::
get_distance(unsigned i, unsigned j)
{
  if(this->is_infinite_distance(i, j))
    return this->get_infinity();
  else
    return this->get_distance(this->m_points[i], this->m_points[j]);
}

template<class Point, class Distance>
unsigned T_KNN_for_metric_space<Point, Distance>::
get_point_index(const Point& point)
{
  for(unsigned i = 0; i < this->get_number_of_points(); i++)
    if(this->get_distance(point, this->m_points[i]) == 0)
      return i;

  return this->get_number_of_points();
}

template<class Point, class Distance>
const Point& T_KNN_for_metric_space<Point, Distance>::
get_point_of_index(unsigned i)
{
  assert(i < this->m_points.size());
  return this->m_points[i];
}

template<class Point, class Distance>
const Point& T_KNN_for_metric_space<Point, Distance>::
operator[](unsigned i)
{
  return this->get_point_of_index(i);
}
  
template<class Point, class Distance>
const typename T_KNN_for_metric_space<Point, Distance>::NT& 
T_KNN_for_metric_space<Point, Distance>::
get_looseness(void)const
{
  return this->m_looseness;
}

template<class Point, class Distance>
typename T_KNN_for_metric_space<Point, Distance>::NT
T_KNN_for_metric_space<Point, Distance>::
get_infinity(void)const
{
  if(std::numeric_limits<NT>::has_infinity)
    return std::numeric_limits<NT>::infinity();
  else
    return std::numeric_limits<NT>::max();
}

template<class Point, class Distance>
bool
T_KNN_for_metric_space<Point, Distance>::
is_infinite_distance(unsigned p_index, unsigned q_index)
{
  switch(this->m_union_find_mode)
    {
    case NO_MODE                 : return false;
    case INFINITE_IN_SAME_CC_MODE: return this->are_in_same_connected_component(p_index, q_index);
    case INFINITE_IN_DIFF_CC_MODE: return !this->are_in_same_connected_component(p_index, q_index);
    default                      : assert(false);
    }
}

template<class Point, class Distance>
const typename T_KNN_for_metric_space<Point, Distance>::NT&
T_KNN_for_metric_space<Point, Distance>::
get_pivot_distance(unsigned pivot_index, unsigned point_index)const
{
  assert(pivot_index < this->get_number_of_pivots());
  assert(point_index < this->get_number_of_points());
  assert(point_index*this->get_number_of_pivots() + pivot_index < this->m_pivot_distances.size());
  return this->m_pivot_distances[point_index*this->get_number_of_pivots() + pivot_index];
}

template<class Point, class Distance>
typename T_KNN_for_metric_space<Point, Distance>::NT
T_KNN_for_metric_space<Point, Distance>::
get_lower_bound(unsigned query_index, unsigned point_index, unsigned pivot_index)
{
  if(this->is_infinite_distance(query_index, point_index))
      return this->get_infinity();
    
  const NT& pq = this->get_pivot_distance(pivot_index, query_index);
  const NT& pp = this->get_pivot_distance(pivot_index, point_index);

  if(pq > pp)
    return pq - pp;
  else
    return pp - pq;
}

template<class Point, class Distance>
template <class InputIterator>
typename T_KNN_for_metric_space<Point, Distance>::NT
T_KNN_for_metric_space<Point, Distance>::
get_cumulative_distance(const Point& point, InputIterator begin, InputIterator end)const
{
  NT cumulative_distance = 0;
  for(InputIterator it = begin; it != end; it++)
    {
      const Point& pivot = this->m_points[*it];
      NT distance = this->get_distance(pivot, point);
      if(distance == 0)
	return 0;
      cumulative_distance += distance;
    }

  return cumulative_distance;
}

template<class Point, class Distance>
template <class InputIterator>
unsigned T_KNN_for_metric_space<Point, Distance>::
get_farest_point(InputIterator begin, InputIterator end)const
{
  NT max_cumulative_distance = 0;
  InputIterator point_it = begin;
  unsigned i = 0;
  unsigned i_max = 0;

  for(InputIterator it = begin; it != end; it++)
    {
      NT cumulative_distance = this->get_cumulative_distance(*it, this->pivots_begin(), 
							     this->pivots_end());
      if(max_cumulative_distance < cumulative_distance)
	{
	  i_max = i;
	  max_cumulative_distance = cumulative_distance;
	}

      i++;
    }

  return i_max;
}

template<class Point, class Distance>
unsigned T_KNN_for_metric_space<Point, Distance>::
get_nearest_pivot(unsigned query_index)
{
  unsigned pivot_index = 0;
  while(this->is_infinite_distance(query_index, this->m_pivots[pivot_index]) &&
	pivot_index < this->get_number_of_pivots())
    pivot_index++;
  
  if(pivot_index == this->get_number_of_pivots())
    return 0;

  for(unsigned i = pivot_index+1; i < this->get_number_of_pivots(); i++)
    if(!this->is_infinite_distance(query_index, this->m_pivots[i]))  
      if(this->get_pivot_distance(pivot_index, query_index) > this->get_pivot_distance(i, query_index))
	pivot_index = i;
      
  return pivot_index;
}


template<class Point, class Distance>
void T_KNN_for_metric_space<Point, Distance>::
add_point(const Point& point)
{
  this->m_points.push_back(point);
}

template<class Point, class Distance>
void T_KNN_for_metric_space<Point, Distance>::
add_pivot(unsigned index)
{
  this->m_pivots.push_back(index);
}

template<class Point, class Distance>
void T_KNN_for_metric_space<Point, Distance>::
remove_last_point(void)
{
  this->m_points.pop_back();
  for(unsigned i = 0; i < this->get_number_of_pivots(); i++)
    this->m_pivot_distances.pop_back();
}


template<class Point, class Distance>
unsigned T_KNN_for_metric_space<Point, Distance>::
add_new_point(const Point& query)
{
  this->add_point(query);
  this->m_union_find.make_set();

  for(unsigned i = 0; i < this->get_number_of_pivots(); i++)
    this->m_pivot_distances.push_back
      (this->get_distance(query, this->m_points[this->m_pivots[i] ]));

  return this->get_number_of_points() - 1;
}

template<class Point, class Distance>
void T_KNN_for_metric_space<Point, Distance>::clear(void)
{
  this->m_points.clear();
  this->m_pivots.clear();
  this->m_pivot_distances.clear();
  this->m_union_find.clear();
}

template<class Point, class Distance>
void T_KNN_for_metric_space<Point, Distance>::reset(void)
{
  this->m_points.clear();
  this->m_pivots.clear();
  this->m_pivot_distances.clear();
  this->m_union_find.clear();

}
  
template<class Point, class Distance>
void
T_KNN_for_metric_space<Point, Distance>::
set_looseness(const NT& looseness)
{
  this->m_looseness = looseness;
}

template<class Point, class Distance>
typename T_KNN_for_metric_space<Point, Distance>::Point_iterator 
T_KNN_for_metric_space<Point, Distance>::points_begin(void)const
{
  return this->m_points.begin();
}

template<class Point, class Distance>
typename T_KNN_for_metric_space<Point, Distance>::Point_iterator 
T_KNN_for_metric_space<Point, Distance>::points_end(void)const
{
  return this->m_points.end();
}

template<class Point, class Distance>
typename T_KNN_for_metric_space<Point, Distance>::Index_iterator 
T_KNN_for_metric_space<Point, Distance>::pivots_begin(void)const
{
  return this->m_pivots.begin();
}

template<class Point, class Distance>
typename T_KNN_for_metric_space<Point, Distance>::Index_iterator 
T_KNN_for_metric_space<Point, Distance>::pivots_end(void)const
{
  return this->m_pivots.end();
}
    
template<class Point, class Distance>
void
T_KNN_for_metric_space<Point, Distance>::set_infinite_in_same_cc_mode(void)
{
  this->m_union_find_mode = INFINITE_IN_SAME_CC_MODE;
}
    
template<class Point, class Distance>
void
T_KNN_for_metric_space<Point, Distance>::set_infinite_in_diff_cc_mode(void)
{
  this->m_union_find_mode = INFINITE_IN_DIFF_CC_MODE;
}  
    
template<class Point, class Distance>
void
T_KNN_for_metric_space<Point, Distance>::set_no_union_find_mode(void)
{
  this->m_union_find_mode = NO_MODE;
}

template<class Point, class Distance>
void
T_KNN_for_metric_space<Point, Distance>::union_point_sets(unsigned p, unsigned q)
{
  this->m_union_find.union_sets(this->m_union_find[p], 
				this->m_union_find[q]);
}

template<class Point, class Distance>
void
T_KNN_for_metric_space<Point, Distance>::reset_union_find(void)
{
  this->m_union_find.reset();
}

template<class Point, class Distance>
bool
T_KNN_for_metric_space<Point, Distance>::are_in_same_connected_component(unsigned p, unsigned q)
{
  return 
    this->m_union_find.find_set(this->m_union_find[p]) ==
    this->m_union_find.find_set(this->m_union_find[q]);
}


template<class Point, class Distance>
template <class InputIterator>
void T_KNN_for_metric_space<Point, Distance>::
construct_points(InputIterator begin, InputIterator end)
{
  for(InputIterator it = begin; it != end; it++)
    {
      this->add_point(*it);
      this->m_union_find.make_set();
    }
}

template<class Point, class Distance>
template <class InputIterator>
void T_KNN_for_metric_space<Point, Distance>::
construct_pivots(InputIterator begin, InputIterator end,
		 unsigned n)
{
  assert(this->get_number_of_pivots() == 0);
  assert(n > 0);
  assert(std::distance(begin, end) >= n);

  this->add_pivot(0);
  while(this->get_number_of_pivots() < n)
    this->add_pivot(this->get_farest_point(begin, end));
}

template<class Point, class Distance>
void T_KNN_for_metric_space<Point, Distance>::
construct_pivots(unsigned n)
{
  this->construct_pivots(this->m_points.begin(), 
			 this->m_points.end(), n);
}


template<class Point, class Distance>
void T_KNN_for_metric_space<Point, Distance>::
construct_distances(void)
{
  //Note: the order of iteration is important since we want the
  //possibility to add dynamically the queries, meaning that for each
  //query added, we have to add the corresponding distances to the
  //pivots at the end of the vector m_pivot_distances
  for(Point_iterator it = this->points_begin(); it != this->points_end(); it++)
    for(Index_iterator jt = this->pivots_begin(); jt != this->pivots_end(); jt++)
      this->m_pivot_distances.push_back
	(this->get_distance(this->m_points[*jt], *it));
}


template<class Point, class Distance>
template <class InputIterator>
void T_KNN_for_metric_space<Point, Distance>::
build_pivots(InputIterator begin, InputIterator end, unsigned n)
{
  assert(this->is_empty());

  this->construct_points(begin, end);
  this->construct_pivots(n);
}
template<class Point, class Distance>
void T_KNN_for_metric_space<Point, Distance>::
build_distances(void)
{
  assert(!this->is_empty());
  assert(this->m_pivot_distances.empty());

  this->construct_distances();
}

template<class Point, class Distance>
template <class InputIterator>
void T_KNN_for_metric_space<Point, Distance>::
build(InputIterator begin, InputIterator end, unsigned n)
{
  this->build_pivots(begin, end, n);
  this->build_distances();
}

template<class Point, class Distance>
void
T_KNN_for_metric_space<Point, Distance>::
collect_lower_bounds(unsigned query_index, unsigned pivot_index, Lower_bound_container& lower_bounds)
{
  for(unsigned i = 0; i < this->get_number_of_points(); i++)
    if(query_index != i)
      lower_bounds.push(std::make_pair(this->get_lower_bound(query_index, i, pivot_index), i));
}

template<class Point, class Distance>
unsigned T_KNN_for_metric_space<Point, Distance>::
nearest_neighbor(unsigned query_index, unsigned pivot_index, Lower_bound_container& lower_bounds)
{  
  unsigned min_index = this->m_pivots[pivot_index];
  NT min_distance = this->get_distance(min_index, query_index);
  while(!lower_bounds.empty())
    {
      const std::pair<NT, unsigned>& pair = lower_bounds.top();
      lower_bounds.pop();
      if(pair.first > min_distance - this->get_looseness())
	break;
      else
	{
	  NT distance = this->get_distance(query_index, pair.second);
	  if(distance < min_distance)
	    {
	      min_index = pair.second;
	      min_distance = distance;
	    }
	}
    }
  
  return min_index;  
}

template<class Point, class Distance>
unsigned T_KNN_for_metric_space<Point, Distance>::
nearest_neighbors(unsigned query_index, unsigned pivot_index, 
		  Lower_bound_container& lower_bounds,
		  Sorted_neighbors_container& sorted_knn)
{  
  unsigned min_index = this->m_pivots[pivot_index];

  NT min_distance = this->get_distance(min_index, query_index);
  sorted_knn.push(std::make_pair(min_distance, min_index));

  while(!lower_bounds.empty())
    {
      unsigned point_index = lower_bounds.top().second;
      const NT& lower_bound = lower_bounds.top().first;
      lower_bounds.pop();
      
      if(lower_bound > min_distance - this->get_looseness())
	break;
      else
	{
	  NT distance = this->get_distance(query_index, point_index);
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

template<class Point, class Distance>
unsigned T_KNN_for_metric_space<Point, Distance>::
nearest_neighbor_of_index(unsigned query_index, unsigned recompute_pivots)
{  
  if(recompute_pivots > 0)
    {
      std::list<Point> points(this->m_points.begin(), this->m_points.end());
      this->clear();
      this->build(points.begin(), points.end(), recompute_pivots);
    }

    
  //Step 1
  unsigned pivot_index = this->get_nearest_pivot(query_index);

  //Step 2
  //Using a heap is a lot faster than using a multimap
  Lower_bound_container lower_bounds;
  this->collect_lower_bounds(query_index, pivot_index, lower_bounds);

  //Step 3
  return this->nearest_neighbor(query_index, pivot_index, lower_bounds);
}

template<class Point, class Distance>
const Point& T_KNN_for_metric_space<Point, Distance>::
nearest_neighbor_of_point(const Point& query, unsigned recompute_pivots)
{  
  unsigned query_index = this->add_new_point(query);
  const Point& nn = this->get_point_of_index(this->nearest_neighbor_of_index(query_index, recompute_pivots));
  this->remove_last_point();
  return nn;
}

template<class Point, class Distance>
template <class OutputIterator>
OutputIterator T_KNN_for_metric_space<Point, Distance>::
k_nearest_neighbors_of_index(unsigned query_index, unsigned k, OutputIterator out, unsigned recompute_pivots)
{
  if(recompute_pivots > 0)
    {
      std::list<Point> points(this->m_points.begin(), this->m_points.end());
      this->clear();
      this->build(points.begin(), points.end(), recompute_pivots);
    }

  //Step 1
  unsigned pivot_index = this->get_nearest_pivot(query_index);

  //Step 2
  //Using a heap is a lot faster than using a multimap
  Lower_bound_container lower_bounds;
  this->collect_lower_bounds(query_index, pivot_index, lower_bounds);

  //Step 3
  Sorted_neighbors_container sorted_knn;
  this->nearest_neighbors(query_index, pivot_index, lower_bounds, sorted_knn);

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

template<class Point, class Distance>
template <class OutputIterator>
OutputIterator T_KNN_for_metric_space<Point, Distance>::
k_nearest_neighbors_of_point(const Point& query, unsigned k, OutputIterator out, unsigned recompute_pivots)
{  
  unsigned query_index = this->add_new_point(query);
  out = this->k_nearest_neighbors_of_index(query_index, k, out, recompute_pivots);
  this->remove_last_point();
  return out;
}


template<class Point, class Distance>
template <class OutputIterator>
OutputIterator T_KNN_for_metric_space<Point, Distance>::
nearest_neighbors_by_range_of_index(unsigned query_index, const NT& range, OutputIterator out, unsigned recompute_pivots)
{
  if(recompute_pivots > 0)
    {
      std::list<Point> points(this->m_points.begin(), this->m_points.end());
      this->clear();
      this->build(points.begin(), points.end(), recompute_pivots);
    }

  //Step 1
  unsigned pivot_index = this->get_nearest_pivot(query_index);

  //Step 2
  //Using a heap is a lot faster than using a multimap
  Lower_bound_container lower_bounds;
  this->collect_lower_bounds(query_index, pivot_index, lower_bounds);

  //Step 3
  Sorted_neighbors_container sorted_knn;
  this->nearest_neighbors(query_index, pivot_index, lower_bounds, sorted_knn);

  //Step 4
  while(!sorted_knn.empty() && sorted_knn.top().first <= range)
    {
      *out = sorted_knn.top().second;
      out++;
      sorted_knn.pop();
    }
    
  return out;
}

template<class Point, class Distance>
template <class OutputIterator>
OutputIterator T_KNN_for_metric_space<Point, Distance>::
nearest_neighbors_by_range_of_point(const Point& query, const NT& range, OutputIterator out, unsigned recompute_pivots)
{  
  unsigned query_index = this->add_new_point(query);
  out = this->nearest_neighbors_by_range_of_index(query_index, range, out, recompute_pivots);
  this->remove_last_point();
  return out;
}

};//end namespace CADS

#endif
