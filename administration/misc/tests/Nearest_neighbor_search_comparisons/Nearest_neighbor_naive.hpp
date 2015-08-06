#ifndef _NEAREST_NEIGHBOR_NAIVE_HPP_
#define _NEAREST_NEIGHBOR_NAIVE_HPP_

#include <vector>

#include <queue>

template <class Distance>
class T_Nearest_neighbor_naive
{

public:

  typedef T_Nearest_neighbor_naive<Distance>            Self;

  typedef typename Distance::FT                         FT;

  typedef typename Distance::Point                      Point;

  struct Is_closer_to
  {    
    bool operator()(const std::pair<unsigned, FT>& p, const std::pair<unsigned, FT>& q)const
    {
      return p.second < q.second;
    }
  };

  typedef std::priority_queue<std::pair<unsigned, FT>,
			      std::vector<std::pair<unsigned, FT> >,
			      Is_closer_to>                                       Priority_queue;

  enum NN_query_type
    {
      NN_BY_K,
      NN_BY_RANGE
    };

private:

  NN_query_type         m_query_type;

  std::vector<Point>    m_database;

  Distance*             m_dist;

  bool                  m_is_internal_dist;

  unsigned              m_number_of_neighbors;

  FT                    m_range;
  
public:

  inline T_Nearest_neighbor_naive(unsigned k = 1, Distance* dist = NULL);

  inline ~T_Nearest_neighbor_naive(void);

  inline void set_query_type(NN_query_type query_type);

  inline void set_number_of_neighbors(unsigned k);

  inline void set_range(const FT& range);

  inline void reset(void);

  inline void clear(void);

  inline void insert(const Point& p);

  template <class InputIterator>
  inline void insert(InputIterator begin, InputIterator end);

  inline const Point& operator()(const Point& p)const;

  template <class OutputIterator>
  inline OutputIterator operator()(const Point& p, OutputIterator out)const;

private:

  template <class OutputIterator>
  inline OutputIterator get_k_nearest_neighbors(Priority_queue& pq, OutputIterator out)const;

  template <class OutputIterator>
  inline OutputIterator get_nearest_neighbors_at_range(Priority_queue& pq, OutputIterator out)const;
  

};//end class T_Nearest_neighbor_naive

//Implementation

template <class Distance>
T_Nearest_neighbor_naive<Distance>::
T_Nearest_neighbor_naive(unsigned k, Distance* dist)
  : m_dist(dist == NULL ? new Distance() : dist),
    m_is_internal_dist(dist == NULL),
    m_number_of_neighbors(k),
    m_range(1),
    m_query_type(NN_BY_K)
{
}

template <class Distance>
T_Nearest_neighbor_naive<Distance>::
~T_Nearest_neighbor_naive(void)
{
  if(this->m_is_internal_dist)
    delete this->m_dist;
}

template <class Distance>
void
T_Nearest_neighbor_naive<Distance>::
set_query_type(NN_query_type query_type)
{
  this->m_query_type = query_type;
}

template <class Distance>
void
T_Nearest_neighbor_naive<Distance>::
set_number_of_neighbors(unsigned k)
{
  this->m_number_of_neighbors = k;
}

template <class Distance>
void
T_Nearest_neighbor_naive<Distance>::
set_range(const FT& range)
{
  this->m_range = range;
}

template <class Distance>
void
T_Nearest_neighbor_naive<Distance>::
reset(void)
{
}

template <class Distance>
void
T_Nearest_neighbor_naive<Distance>::
clear(void)
{
  this->m_database.clear();
}

template <class Distance>
void
T_Nearest_neighbor_naive<Distance>::
insert(const Point& p)
{
  this->m_database.push_back(p);
}

template <class Distance>
template <class InputIterator>
void
T_Nearest_neighbor_naive<Distance>::
insert(InputIterator begin, InputIterator end)
{
  for(InputIterator it = begin; it != end; it++)
    this->insert(*it);
}


template <class Distance>
const typename Distance::Point&
T_Nearest_neighbor_naive<Distance>::
operator()(const Point& p)const
{
  if(this->m_database.empty())
    return p;

  unsigned index = 0;
  FT min = (*this->m_dist)(p, this->m_database[index]);
  for(unsigned i = 1; i < this->m_database.size(); i++)
    {
      FT d = (*this->m_dist)(p, this->m_database[i]);
      if(d < min)
	{
	  min = d;
	  index = i;
	}
    }
  return this->m_database[index];
}

template <class Distance>
template <class OutputIterator>
OutputIterator
T_Nearest_neighbor_naive<Distance>::
operator()(const Point& p, OutputIterator out)const
{
  if(this->m_database.empty())
    return out;

  Priority_queue pq;
  for(unsigned i = 0; i < this->m_database.size(); i++)
    pq.push(std::make_pair(i, (*this->m_dist)(p, this->m_database[index])));

  switch(this->m_query_type)
    {
    case NN_BY_K    : return this->get_k_nearest_neighbors(pq, out);
    case NN_BY_RANGE: return this->get_nearest_neighbors_at_range(pq, out);
    default         : assert(false);
    }
}

template <class Distance>
template <class OutputIterator>
OutputIterator
T_Nearest_neighbor_naive<Distance>::
get_k_nearest_neighbors(Priority_queue& pq, OutputIterator out)const
{
  unsigned i = 0;
  while(!pq.empty() && i < this->m_number_of_neighbors)
    {
      std::pair<unsigned, FT> res = pq.top();
      if(res.second > 0)
	{
	  *out = this->m_database[res.first];
	  out++;
	  i++;
	}
      pq.pop();
    }

  return out;
}

template <class Distance>
template <class OutputIterator>
OutputIterator
T_Nearest_neighbor_naive<Distance>::
get_nearest_neighbors_at_range(Priority_queue& pq, OutputIterator out)const
{
  while(!pq.empty() && pq.top().second <= this->m_range)
    {
      std::pair<unsigned, FT> res = pq.top();
      if(res.second > 0)
	{
	  *out = this->m_database[res.first];
	  out++;
	}
      pq.pop();
    }

  return out;
}

#endif
