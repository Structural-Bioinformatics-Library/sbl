#ifndef _COMPARE_NEAREST_NEIGHBORS_ALGORITHMS_HPP_
#define _COMPARE_NEAREST_NEIGHBORS_ALGORITHMS_HPP_

#include<iostream>

#include <CGAL/Timer.h>

#include <CGAL/point_generators_d.h>

//List of classes
template <class GeometricKernelD>
class T_Compare_nearest_neighbors_algorithms;

template <class GeometricKernelD>
class T_Compare_nearest_neighbors_algorithms
{

public:

  typedef T_Compare_nearest_neighbors_algorithms<GeometricKernelD> Self;

  typedef typename GeometricKernelD::FT                 FT;

  typedef typename GeometricKernelD::Point_d            Point;

  typedef CGAL::Random_points_in_cube_d<Point>          Generator;

  typedef typename GeometricKernelD::Squared_distance_d Distance;  

  enum Comparison_type
    {
      CONSTRUCTION,
      NEAREST_QUERY,
      DYNAMICAL
    };

private:

  Generator          m_generator;
  
  std::vector<Point> m_points;

public:

  inline T_Compare_nearest_neighbors_algorithms(unsigned dimension = 2,
					       const FT& box_size = 100,
					       unsigned number_of_points = 10000);

  template <class Algorithm1, class Algorithm2>
  inline void operator()(Algorithm1& algo_1, Algorithm2& algo_2, Comparison_type type, std::ostream& out = std::cout);

private:

  template <class Algorithm1, class Algorithm2>
  inline void compare_construction(Algorithm1& algo_1, Algorithm2& algo_2, std::ostream& out = std::cout);

  template <class Algorithm1, class Algorithm2>
  inline void compare_nearest_query(Algorithm1& algo_1, Algorithm2& algo_2, std::ostream& out = std::cout);

  template <class Algorithm1, class Algorithm2>
  inline void compare_dynamical(Algorithm1& algo_1, Algorithm2& algo_2, std::ostream& out = std::cout);

};

template <class GeometricKernelD>
T_Compare_nearest_neighbors_algorithms<GeometricKernelD>::
T_Compare_nearest_neighbors_algorithms(unsigned dimension,
				      const FT& box_size,
				      unsigned number_of_points)
  : m_generator(dimension, box_size)
{
  for(unsigned i = 0; i < number_of_points; i++)
    this->m_points.push_back(*this->m_generator++);
}

template <class GeometricKernelD>
template <class Algorithm1, class Algorithm2>
void
T_Compare_nearest_neighbors_algorithms<GeometricKernelD>::
operator()(Algorithm1& algo_1, Algorithm2& algo_2, Comparison_type type, std::ostream& out)
{
  switch(type)
    {
    case CONSTRUCTION : 
      this->compare_construction(algo_1, algo_2, out);
      break;
    case NEAREST_QUERY : 
      this->compare_nearest_query(algo_1, algo_2, out);
      break;
    case DYNAMICAL :
      this->compare_dynamical(algo_1, algo_2, out); 
      break;
    }
}

template <class GeometricKernelD>
template <class Algorithm1, class Algorithm2>
void 
T_Compare_nearest_neighbors_algorithms<GeometricKernelD>::
compare_construction(Algorithm1& algo_1, Algorithm2& algo_2, std::ostream& out)
{
  out << "Construction of databases with " << this->m_points.size() << " points in dimension " << this->m_points.front().dimension() << "." << std::endl;
  algo_1.clear();
  algo_2.clear();
  CGAL::Timer timer;
  timer.start();
  algo_1.insert(this->m_points.begin(), this->m_points.end());
  timer.stop();
  out << "First algorithm took " << timer.time() << " seconds." << std::endl;
  timer.reset();
  timer.start();
  algo_2.insert(this->m_points.begin(), this->m_points.end());
  timer.stop();
  out << "Second algorithm took " << timer.time() << " seconds." << std::endl;
}

template <class GeometricKernelD>
template <class Algorithm1, class Algorithm2>
void 
T_Compare_nearest_neighbors_algorithms<GeometricKernelD>::
compare_nearest_query(Algorithm1& algo_1, Algorithm2& algo_2, std::ostream& out)
{
  out << "Nearest neighbor query in dimension " << this->m_points.front().dimension() << " over " << this->m_points.size() << " points." << std::endl;
 
  CGAL::Timer timer_1;
  CGAL::Timer timer_2;
  unsigned count = 0;
  FT d_tot = 0;
  unsigned number_of_queries = this->m_points.size();
  for(unsigned i = 0; i < number_of_queries; i++)
    {
      Point p = *this->m_generator++;
      timer_1.start();
      const Point& q1 = algo_1(p);
      timer_1.stop();
      timer_2.start();
      const Point& q2 = algo_2(p);
      timer_2.stop();
      FT d = Distance()(q1, q2);
      if(d > 0)
	{
	  count++;
	  d_tot += d;
	}
    }

  out << "First algorithm took " << timer_1.time() << " seconds for " << number_of_queries << " queries." << std::endl;
  out << "Second algorithm took " << timer_2.time() << " seconds for " << number_of_queries << " queries." << std::endl;
  out << count << " different nearest neighbors were found, with mean distance of: " << (d_tot / (count == 0 ? 1 : (double)count)) << std::endl;
}

template <class GeometricKernelD>
template <class Algorithm1, class Algorithm2>
void 
T_Compare_nearest_neighbors_algorithms<GeometricKernelD>::
compare_dynamical(Algorithm1& algo_1, Algorithm2& algo_2, std::ostream& out)
{
  out << "Dynamical queries in dimension " << this->m_points.front().dimension() << " over " << this->m_points.size() << " points." << std::endl;
  algo_1.clear();
  algo_2.clear(); 
  CGAL::Timer timer_1;
  CGAL::Timer timer_2;
  unsigned count = 0;
  FT d_tot = 0;
  unsigned number_of_queries = this->m_points.size();
  for(unsigned i = 0; i < number_of_queries; i++)
    {
      Point p = *this->m_generator++;
      timer_1.start();
      if(i > 0 && i % 10 == 0)
	algo_1.reset();
      algo_1.insert(this->m_points[i]);
      const Point& q1 = algo_1(p);
      timer_1.stop();
      timer_2.start();
      if(i > 0 && i % 10 == 0)
	algo_2.reset();
      algo_2.insert(this->m_points[i]);
      const Point& q2 = algo_2(p);
      timer_2.stop();
      FT d = Distance()(q1, q2);
      if(d > 0)
	{
	  count++;
	  d_tot += d;
	}
    }

  out << "First algorithm took " << timer_1.time() << " seconds for " << number_of_queries << " insertions and queries." << std::endl;
  out << "Second algorithm took " << timer_2.time() << " seconds for " << number_of_queries << " insertions and queries." << std::endl;
  out << count << " different nearest neighbors were found, with mean distance of: " << (d_tot / (count == 0 ? 1 : (double)count)) << std::endl;
}



#endif
