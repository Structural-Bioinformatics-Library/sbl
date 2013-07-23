#ifndef _KNN_FOR_METRIC_SPACE_HPP_
#define _KNN_FOR_METRIC_SPACE_HPP_

#ifndef _STL_VECTOR_
#define _STL_VECTOR_
#include <vector>
#endif

#ifndef _STL_MAP_
#define _STL_MAP_
#include <map>
#endif

#ifndef _STL_ASSERT_H_
#define _STL_ASSERT_H_
#include <assert.h>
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

  typedef typename Point_vector::const_iterator     Point_iterator;

  typedef std::vector<NT>                           NT_vector;

  //Attributes

private:

  bool         m_is_internal_distance;

  Distance*    m_distance;

  Point_vector m_points;

  Point_vector m_pivots;

  NT_vector    m_pivot_distances;

  //Constructors / Destructors

public:

  T_KNN_for_metric_space(void);

  T_KNN_for_metric_space(Distance& distance);

  template <class InputIterator>
  T_KNN_for_metric_space(InputIterator begin, InputIterator end, unsigned n);

  template <class InputIterator>
  T_KNN_for_metric_space(InputIterator begin, InputIterator end, unsigned n,
			 Distance& distance);

  ~T_KNN_for_metric_space(void);

  //Accessors

public:

  unsigned get_number_of_pivots(void)const;

  unsigned get_number_of_points(void)const;

  bool is_empty(void)const;

  const Distance& get_distance_function(void)const;

  Distance& get_distance_function(void);

  //distance between two points of the metric space
  NT get_distance(const Point& p, const Point& q);

  //find the index of a point in linear time. Return thesize of the
  //container if it is not inside.
  unsigned get_point_index(const Point& point);

private:

  //distance between a pivot and a point of the metric space, given by
  //their indices in the current vectors.
  const NT& get_pivot_distance(unsigned pivot_index, 
			       unsigned point_index)const;

  //lower bound of the distance between a query and a point w.r.t the
  //given pivot, given by their indices in the current vectors.
  NT get_lower_bound(unsigned query_index, unsigned pivot_index, 
		     unsigned point_index)const;

  //return the cumulative distance from the point to the pivots in the
  //range [begin, end). Note: return 0 iff the point is a pivot.
  template <class InputIterator>
  NT get_cumulative_distance(const Point& point, 
			     InputIterator begin, InputIterator end);

  //return the point in the range [begin, end) having the largest
  //cumulative distance to the set of pivots.
  template <class InputIterator>
  const Point& get_farest_point(InputIterator begin, InputIterator end);

  //return the nearest pivot index to the query given by its index in
  //the curernt vector.
  unsigned get_nearest_pivot(unsigned query_index)const;

  //Modifiers

private:

  void add_point(const Point& point);

  void add_pivot(const Point& pivot);

  void remove_last_point(void);

public:

  //add the query to the set of points if it does not already exists,
  //and return its index. Note that all the distances to the pivots
  //are also computed. The tag allows to skip the search of a similar
  //point if you know that the point was not already inserted.
  unsigned add_new_point(const Point& query);

  void clear(void);

  //Traversals

public:

  Point_iterator points_begin(void)const;

  Point_iterator points_end(void)const;

  Point_iterator pivots_begin(void)const;

  Point_iterator pivots_end(void)const;
  
  //Preprocessing

private:

  //Step 1 of preprocess, store the points
  template <class InputIterator>
  void construct_points(InputIterator begin, InputIterator end);

  //Step 2 of preprocess, compute n pivots
  template <class InputIterator>
  void construct_pivots(InputIterator begin, InputIterator end, 
			unsigned n);

  void construct_pivots(unsigned n);

  //Step 3 of preprocess, compute all the distances and store them
  void construct_distances(void);

public:

  template <class InputIterator>
  void build_pivots(InputIterator begin, InputIterator end, 
		    unsigned n);

  void build_distances(void);

  //Build the database with n pivots
  template <class InputIterator>
  void build(InputIterator begin, InputIterator end, unsigned n);

  //Queries
  
public:

  //The tag allows to skip the search of a similar point if you know
  //that the point was not already inserted.
  const Point& nearest_neighbor(unsigned query_index);

  const Point& nearest_neighbor_of_point(const Point& query);

  //compute the k neighbors tha might not be the kNN. The tag allows
  //to skip the search of a similar point if you know that the point
  //was not already inserted.
  template <class OutputIterator>
  OutputIterator k_nearest_neighbors(unsigned query_index, unsigned k, OutputIterator out);
  template <class OutputIterator>
  OutputIterator k_nearest_neighbors_of_point(const Point& query, unsigned k, OutputIterator out);

  template <class OutputIterator>
  OutputIterator nearest_neighbors_by_range(unsigned query_index, const NT& range, OutputIterator out);
  template <class OutputIterator>
  OutputIterator nearest_neighbors_by_range_of_point(const Point& query, const NT& range, OutputIterator out);

};

//Implementation

template<class Point, class Distance>
T_KNN_for_metric_space<Point, Distance>::
T_KNN_for_metric_space(void)
  : m_distance(new Distance()),
    m_is_internal_distance(true)
{
}

template<class Point, class Distance>
T_KNN_for_metric_space<Point, Distance>::
T_KNN_for_metric_space(Distance& distance)
  : m_distance(&distance),
    m_is_internal_distance(false)
{
}

template<class Point, class Distance>
template <class InputIterator>
T_KNN_for_metric_space<Point, Distance>::
T_KNN_for_metric_space(InputIterator begin, InputIterator end, unsigned n)
  : m_distance(new Distance()),
    m_is_internal_distance(true)
{
  this->build(begin, end, n);
}

template<class Point, class Distance>
template <class InputIterator>
T_KNN_for_metric_space<Point, Distance>::
T_KNN_for_metric_space(InputIterator begin, InputIterator end, unsigned n,
		       Distance& distance)
  : m_distance(&distance),
    m_is_internal_distance(false)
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
get_distance(const Point& p, const Point& q)
{
  return (*this->m_distance)(p, q);
}

template<class Point, class Distance>
const typename T_KNN_for_metric_space<Point, Distance>::NT&
T_KNN_for_metric_space<Point, Distance>::
get_pivot_distance(unsigned pivot_index, unsigned point_index)const
{
  assert(pivot_index < this->get_number_of_pivots());
  assert(point_index < this->get_number_of_points());
  return this->m_pivot_distances[point_index*this->get_number_of_pivots() + pivot_index];
}

template<class Point, class Distance>
typename T_KNN_for_metric_space<Point, Distance>::NT
T_KNN_for_metric_space<Point, Distance>::
get_lower_bound(unsigned query_index, unsigned pivot_index, unsigned point_index)const
{
  NT pq = this->get_pivot_distance(pivot_index, query_index);
  NT pp = this->get_pivot_distance(pivot_index, point_index);

  if(pq > pp)
    return pq - pp;
  else
    return pp - pq;
}

template<class Point, class Distance>
template <class InputIterator>
typename T_KNN_for_metric_space<Point, Distance>::NT
T_KNN_for_metric_space<Point, Distance>::
get_cumulative_distance(const Point& point, InputIterator begin, InputIterator end)
{
  NT cumulative_distance = 0;
  for(InputIterator it = begin; it != end; it++)
    {
      const Point& pivot = *it;
      NT distance = this->get_distance(pivot, point);
      if(distance == 0)
	return 0;
      cumulative_distance += distance;
    }

  return cumulative_distance;
}

template<class Point, class Distance>
template <class InputIterator>
const Point& T_KNN_for_metric_space<Point, Distance>::
get_farest_point(InputIterator begin, InputIterator end)
{
  NT max_cumulative_distance = 0;
  InputIterator point_it = begin;

  for(InputIterator it = begin; it != end; it++)
    {
      NT cumulative_distance = this->get_cumulative_distance(*it, this->pivots_begin(), 
							     this->pivots_end());
      if(max_cumulative_distance < cumulative_distance)
	{
	  point_it = it;
	  max_cumulative_distance = cumulative_distance;
	}
    }

  return *point_it;
}

template<class Point, class Distance>
unsigned T_KNN_for_metric_space<Point, Distance>::
get_nearest_pivot(unsigned query_index)const
{
  unsigned pivot_index = 0;
  for(unsigned i = 1; i < this->get_number_of_pivots(); i++)
    if(this->get_pivot_distance(pivot_index, query_index) > 
       this->get_pivot_distance(i, query_index))
      pivot_index = i;
  
  return pivot_index;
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
void T_KNN_for_metric_space<Point, Distance>::
add_point(const Point& point)
{
  this->m_points.push_back(point);
}

template<class Point, class Distance>
void T_KNN_for_metric_space<Point, Distance>::
add_pivot(const Point& pivot)
{
  this->m_pivots.push_back(pivot);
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

  for(unsigned i = 0; i < this->get_number_of_pivots(); i++)
    this->m_pivot_distances.push_back
      (this->get_distance(query, this->m_pivots[i]));

  return this->get_number_of_points() - 1;
}

template<class Point, class Distance>
void T_KNN_for_metric_space<Point, Distance>::clear(void)
{
  this->m_points.clear();
  this->m_pivots.clear();
  this->m_pivot_distances.clear();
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
typename T_KNN_for_metric_space<Point, Distance>::Point_iterator 
T_KNN_for_metric_space<Point, Distance>::pivots_begin(void)const
{
  return this->m_pivots.begin();
}

template<class Point, class Distance>
typename T_KNN_for_metric_space<Point, Distance>::Point_iterator 
T_KNN_for_metric_space<Point, Distance>::pivots_end(void)const
{
  return this->m_pivots.end();
}

template<class Point, class Distance>
template <class InputIterator>
void T_KNN_for_metric_space<Point, Distance>::
construct_points(InputIterator begin, InputIterator end)
{

  for(InputIterator it = begin; it != end; it++)
    this->add_point(*it);
}

template<class Point, class Distance>
template <class InputIterator>
void T_KNN_for_metric_space<Point, Distance>::
construct_pivots(InputIterator begin, InputIterator end,
		 unsigned n)
{
  assert(n > 0);
  assert(std::distance(begin, end) >= n);

  this->add_pivot(*begin);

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
  for(Point_iterator it = this->points_begin(); 
      it != this->points_end(); it++)
    for(Point_iterator jt = this->pivots_begin(); 
	jt != this->pivots_end(); jt++)
      this->m_pivot_distances.push_back
	(this->get_distance(*it, *jt));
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
const Point& T_KNN_for_metric_space<Point, Distance>::
nearest_neighbor(unsigned query_index)
{  
  //Step 1
  unsigned pivot_index = this->get_nearest_pivot(query_index);

  NT min_distance = this->get_pivot_distance(pivot_index, query_index);
  const Point* nn = &this->m_pivots[pivot_index];

  //Step 2
  std::multimap<NT, unsigned> lower_bounds;
  for(unsigned i = 0; i < this->get_number_of_points(); i++)
    if(query_index != i)
      lower_bounds.insert(std::make_pair
			  (this->get_lower_bound(query_index, pivot_index, i), i));

  //Step 3
  for(typename std::multimap<NT, unsigned>::const_iterator 
	it = lower_bounds.begin(); it != lower_bounds.end(); it++)
    {
      unsigned point_index = (*it).second;
      const NT& lower_bound = (*it).first;
      if(lower_bound > min_distance)
	break;
      else
	{
	  NT distance = this->get_distance(this->m_points[query_index], this->m_points[point_index]);
	  if(distance < min_distance)
	    {
	      min_distance = distance;
	      nn = &this->m_points[point_index];
	    }
	}
    }

  return *nn;
}

template<class Point, class Distance>
const Point& T_KNN_for_metric_space<Point, Distance>::
nearest_neighbor_of_point(const Point& query)
{  
  unsigned query_index = this->add_new_point(query);
  const Point& nn = this->nearest_neighbor(query_index);
  this->remove_last_point();
  return nn;
}

template<class Point, class Distance>
template <class OutputIterator>
OutputIterator T_KNN_for_metric_space<Point, Distance>::
k_nearest_neighbors(unsigned query_index, unsigned k, OutputIterator out)
{
  //Step 1
  unsigned pivot_index = this->get_nearest_pivot(query_index);

  NT min_distance = this->get_pivot_distance(pivot_index, query_index);
  const Point* nn = &this->m_pivots[pivot_index];

  //Step 2
  std::multimap<NT, unsigned> lower_bounds;
  for(unsigned i = 0; i < this->get_number_of_points(); i++)
    if(query_index != i)
      lower_bounds.insert(std::make_pair
			  (this->get_lower_bound(query_index, pivot_index, i), i));

  //Step 3
  std::multimap<NT, unsigned> sorted_knn;
  for(typename std::multimap<NT, unsigned>::const_iterator 
	it = lower_bounds.begin(); it != lower_bounds.end(); it++)
    {
      unsigned point_index = (*it).second;
      const NT& lower_bound = (*it).first;
      if(lower_bound > min_distance)
	break;
      else
	{
	  NT distance = this->get_distance(this->m_points[query_index], this->m_points[point_index]);
	  sorted_knn.insert(std::make_pair(distance, point_index));
	  if(distance < min_distance)
	    min_distance = distance;
	}
    }

  unsigned i = 0;
  for(typename std::multimap<NT, unsigned>::const_iterator 
	jt = sorted_knn.begin(); jt != sorted_knn.end() && i < k; i++, jt++)
    {
      *out = this->m_points[(*jt).second];
      out++;
    }
  return out;
}

template<class Point, class Distance>
template <class OutputIterator>
OutputIterator T_KNN_for_metric_space<Point, Distance>::
k_nearest_neighbors_of_point(const Point& query, unsigned k, OutputIterator out)
{  
  unsigned query_index = this->add_new_point(query);
  out = this->k_nearest_neighbors(query_index, k, out);
  this->remove_last_point();
  return out;
}


template<class Point, class Distance>
template <class OutputIterator>
OutputIterator T_KNN_for_metric_space<Point, Distance>::
nearest_neighbors_by_range(unsigned query_index, const NT& range, OutputIterator out)
{
  //Step 1
  unsigned pivot_index = this->get_nearest_pivot(query_index);

  NT min_distance = this->get_pivot_distance(pivot_index, query_index);
  const Point* nn = &this->m_pivots[pivot_index];

  //Step 2
  std::multimap<NT, unsigned> lower_bounds;
  for(unsigned i = 0; i < this->get_number_of_points(); i++)
    if(query_index != i)
      lower_bounds.insert(std::make_pair
			  (this->get_lower_bound(query_index, pivot_index, i), i));

  //Step 3
  std::multimap<NT, unsigned> sorted_knn;
  for(typename std::multimap<NT, unsigned>::const_iterator 
	it = lower_bounds.begin(); it != lower_bounds.end(); it++)
    {
      unsigned point_index = (*it).second;
      const NT& lower_bound = (*it).first;
      if(lower_bound > min_distance)
	break;
      else
	{
	  NT distance = this->get_distance(this->m_points[query_index], this->m_points[point_index]);
	  sorted_knn.insert(std::make_pair(distance, point_index));
	  if(distance < min_distance)
	    min_distance = distance;
	}
    }

  for(typename std::multimap<NT, unsigned>::const_iterator 
	jt = sorted_knn.begin(); jt != sorted_knn.end(); jt++)
    if((*jt).first <= range)
      {
	*out = this->m_points[(*jt).second];
	out++;
      }
    else
      return out;
    
  return out;
}

template<class Point, class Distance>
template <class OutputIterator>
OutputIterator T_KNN_for_metric_space<Point, Distance>::
nearest_neighbors_by_range_of_point(const Point& query, const NT& range, OutputIterator out)
{  
  unsigned query_index = this->add_new_point(query);
  out = this->nearest_neighbors_by_range(query_index, range, out);
  this->remove_last_point();
  return out;
}

};//end namespace CADS

#endif
