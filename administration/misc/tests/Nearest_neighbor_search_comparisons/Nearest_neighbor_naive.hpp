#ifndef _NEAREST_NEIGHBOR_NAIVE_HPP_
#define _NEAREST_NEIGHBOR_NAIVE_HPP_

#include <vector>

template <class GeometricKernelD>
class T_Nearest_neighbor_naive
{

public:

  typedef T_Nearest_neighbor_naive<GeometricKernelD>    Self;

  typedef typename GeometricKernelD::FT                 FT;

  typedef typename GeometricKernelD::Point_d            Point;

  typedef typename GeometricKernelD::Squared_distance_d Distance;

private:

  std::vector<Point>    m_database;

  Distance              m_dist;
  
public:

  inline void reset(void);

  inline void clear(void);

  inline void insert(const Point& p);

  template <class InputIterator>
  inline void insert(InputIterator begin, InputIterator end);

  inline const Point& operator()(const Point& p)const;

};//end class T_Nearest_neighbor_naive

//Implementation

template <class GeometricKernelD>
void
T_Nearest_neighbor_naive<GeometricKernelD>::
reset(void)
{
}

template <class GeometricKernelD>
void
T_Nearest_neighbor_naive<GeometricKernelD>::
clear(void)
{
  this->m_database.clear();
}

template <class GeometricKernelD>
void
T_Nearest_neighbor_naive<GeometricKernelD>::
insert(const Point& p)
{
  this->m_database.push_back(p);
}

template <class GeometricKernelD>
template <class InputIterator>
void
T_Nearest_neighbor_naive<GeometricKernelD>::
insert(InputIterator begin, InputIterator end)
{
  for(InputIterator it = begin; it != end; it++)
    this->insert(*it);
}


template <class GeometricKernelD>
const typename T_Nearest_neighbor_naive<GeometricKernelD>::Point&
T_Nearest_neighbor_naive<GeometricKernelD>::
operator()(const Point& p)const
{
  if(this->m_database.empty())
    return p;

  unsigned index = 0;
  FT min = this->m_dist(p, this->m_database[index]);
  for(unsigned i = 1; i < this->m_database.size(); i++)
    {
      FT d = this->m_dist(p, this->m_database[i]);
      if(d < min)
	{
	  min = d;
	  index = i;
	}
    }
  return this->m_database[index];
}

#endif
