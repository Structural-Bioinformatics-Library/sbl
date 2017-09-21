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
#ifndef _SBL_GT_ANN_COMPARE_ALGORITHMS_HPP_
#define _SBL_GT_ANN_COMPARE_ALGORITHMS_HPP_

#include<iostream>

#include <CGAL/Timer.h>

#include <CGAL/point_generators_d.h>

namespace SBL
{

  namespace GT
  {

    //List of classes
    template <class GeometricKernelD>
    class T_ANN_compare_algorithms;

    template <class GeometricKernelD>
    class T_ANN_compare_algorithms
    {

    public:

      typedef T_ANN_compare_algorithms<GeometricKernelD> Self;

      typedef typename GeometricKernelD::FT                 FT;

      typedef typename GeometricKernelD::Point_d            Point;

      typedef CGAL::Random_points_in_cube_d<Point>          Generator;

      enum Comparison_type
	{
	  CONSTRUCTION,
	  K_NEAREST_QUERY,
	  NEAREST_QUERY,
	  DYNAMICAL
	};

    private:

      Generator*         m_generator;
  
      std::vector<Point> m_points;
  
      std::vector<Point> m_queries;

    public:

      inline T_ANN_compare_algorithms(unsigned dimension = 2,
				      const FT& box_size = 100,
				      unsigned number_of_points = 10000,
				      unsigned number_of_queries = 1000);
    
      template <class InputIterator>
      inline T_ANN_compare_algorithms(InputIterator begin, InputIterator end);

      inline ~T_ANN_compare_algorithms(void);

      template <class Algorithm1, class Algorithm2>
      inline void operator()(Algorithm1& algo_1, Algorithm2& algo_2, Comparison_type type, std::ostream& out = std::cout);

    private:

      template <class Algorithm1, class Algorithm2>
      inline void compare_construction(Algorithm1& algo_1, Algorithm2& algo_2, std::ostream& out = std::cout);

      template <class Algorithm1, class Algorithm2>
      inline void compare_nearest_query(Algorithm1& algo_1, Algorithm2& algo_2, std::ostream& out = std::cout);

      template <class Algorithm1, class Algorithm2>
      inline void compare_k_nearest_query(Algorithm1& algo_1, Algorithm2& algo_2, unsigned k, std::ostream& out = std::cout);

      template <class Algorithm1, class Algorithm2>
      inline void compare_dynamical(Algorithm1& algo_1, Algorithm2& algo_2, std::ostream& out = std::cout);

    };

    template <class GeometricKernelD>
    T_ANN_compare_algorithms<GeometricKernelD>::
    T_ANN_compare_algorithms(unsigned dimension,
			     const FT& box_size,
			     unsigned number_of_points,
			     unsigned number_of_queries)
      : m_generator(new Generator(dimension, box_size))
    {
      for(unsigned i = 0; i < number_of_points; i++)
	this->m_points.push_back(*(*this->m_generator)++);
      for(unsigned i = 0; i < number_of_queries; i++)
	this->m_queries.push_back(*(*this->m_generator)++);
    }

    template <class GeometricKernelD>
    template <class InputIterator>
    T_ANN_compare_algorithms<GeometricKernelD>::
    T_ANN_compare_algorithms(InputIterator begin, InputIterator end)
      : m_generator(NULL)
    {
      unsigned n = std::distance(begin, end);
      unsigned d = n / 10;
      unsigned i = 0;
      InputIterator it = begin;
      std::cout << n << " " << d << std::endl;
      std::advance(it, n - d);
      std::copy(begin, it, std::back_inserter(this->m_points));
      std::copy(it, end, std::back_inserter(this->m_queries));
      //std::copy(begin, end, std::back_inserter(this->m_points));
      //std::copy(begin, end, std::back_inserter(this->m_queries));
      
    }

    template <class GeometricKernelD>
    T_ANN_compare_algorithms<GeometricKernelD>::
    ~T_ANN_compare_algorithms(void)
    {
      if(this->m_generator != NULL)
	delete this->m_generator;
    }

    template <class GeometricKernelD>
    template <class Algorithm1, class Algorithm2>
    void
    T_ANN_compare_algorithms<GeometricKernelD>::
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
	case K_NEAREST_QUERY : 
	  this->compare_k_nearest_query(algo_1, algo_2, 3, out);
	  break;
	case DYNAMICAL :
	  this->compare_dynamical(algo_1, algo_2, out); 
	  break;
	}
    }

    template <class GeometricKernelD>
    template <class Algorithm1, class Algorithm2>
    void 
    T_ANN_compare_algorithms<GeometricKernelD>::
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
      out << "Second algorithm took " << timer.time() << " seconds." << std::endl << std::endl;
    }

    template <class GeometricKernelD>
    template <class Algorithm1, class Algorithm2>
    void 
    T_ANN_compare_algorithms<GeometricKernelD>::
    compare_nearest_query(Algorithm1& algo_1, Algorithm2& algo_2, std::ostream& out)
    {
      out << "Nearest neighbor query in dimension " << this->m_points.front().dimension() << " over " << this->m_points.size() << " points." << std::endl;
 
      CGAL::Timer timer_1;
      CGAL::Timer timer_2;
      unsigned score = 0;
      unsigned count = this->m_queries.size();
      for(unsigned i = 0; i < count; i++)
	{
	  timer_1.start();
	  Point res1 = algo_1(this->m_queries[i], true);
	  timer_1.stop();
	  timer_2.start();
	  Point res2 = algo_2(this->m_queries[i], true);
	  timer_2.stop();
	  
	  if(algo_1.get_distance(res1, res2) == 0)
	    score++;
	}

      out << "First algorithm took " << timer_1.time() << " seconds for " << this->m_queries.size() << " queries." << std::endl;
      out << "Second algorithm took " << timer_2.time() << " seconds for " << this->m_queries.size() << " queries." << std::endl;
      out << "Algorithms accuracy of first against second is " << 100*(double)score / (double)(count) << " % of " << count << " queries" << std::endl << std::endl;
    
    }

    template <class GeometricKernelD>
    template <class Algorithm1, class Algorithm2>
    void 
    T_ANN_compare_algorithms<GeometricKernelD>::
    compare_k_nearest_query(Algorithm1& algo_1, Algorithm2& algo_2, unsigned k, std::ostream& out)
    {
      out << k << " nearest neighbors query in dimension " << this->m_points.front().dimension() << " over " << this->m_points.size() << " points." << std::endl;
      algo_1.set_number_of_neighbors(k);
      algo_2.set_number_of_neighbors(k);
 
      CGAL::Timer timer_1;
      CGAL::Timer timer_2;
      unsigned score = 0;
      unsigned count = 0;
      for(unsigned i = 0; i < this->m_queries.size(); i++)
	{
	  std::vector<Point> res1;
	  timer_1.start();
	  algo_1(this->m_queries[i], true, std::back_inserter(res1));
	  timer_1.stop();
	  std::vector<Point> res2;
	  timer_2.start();
	  algo_2(this->m_queries[i], true, std::back_inserter(res2));
	  timer_2.stop();
	  for(unsigned j = 0; j < res1.size(); j++)
	    {
	      count++;
	      bool found = false;
	      for(unsigned k = 0; !found && k < res2.size(); k++)
		if(algo_1.get_distance(res1[j], res2[k]) == 0)
		  found = true;
	      if(found)
		score++;
	    }//end compare distances
	      
	}

      out << "First algorithm took " << timer_1.time() << " seconds for " << this->m_queries.size() << " queries." << std::endl;
      out << "Second algorithm took " << timer_2.time() << " seconds for " << this->m_queries.size() << " queries." << std::endl;
      out << "count queries " << count << std::endl;
      out << "Algorithms accuracy of first against second is " << 100*(double)score / (double)(count) << " %" << std::endl << std::endl;
    
    }

    template <class GeometricKernelD>
    template <class Algorithm1, class Algorithm2>
    void 
    T_ANN_compare_algorithms<GeometricKernelD>::
    compare_dynamical(Algorithm1& algo_1, Algorithm2& algo_2, std::ostream& out)
    {
      unsigned n = std::min(this->m_points.size(), this->m_queries.size());
      out << "Dynamical queries in dimension " << this->m_points.front().dimension() << " over " << n << " points." << std::endl;
      algo_1.clear();
      algo_2.clear();
      int diff_index = -1;
      CGAL::Timer timer_1;
      CGAL::Timer timer_2;
      unsigned score = 0;
      unsigned count = 0;
      for(unsigned i = 0; i < n; i++)
	{
	  timer_1.start();
	  algo_1.insert(this->m_points[i]);
	  Point res1 = algo_1(this->m_queries[i], true);
	  timer_1.stop();
	  timer_2.start();
	  algo_2.insert(this->m_points[i]);
	  Point res2 = algo_2(this->m_queries[i], true);
	  timer_2.stop();

	  count++;
	  if(algo_1.get_distance(res1, res2) == 0)
	    score++;
	}

      out << "First algorithm took " << timer_1.time() << " seconds for " << n << " insertions and queries." << std::endl;
      out << "Second algorithm took " << timer_2.time() << " seconds for " << n << " insertions and queries." << std::endl;
      out << "count queries " << count << std::endl;
      out << "Algorithms accuracy of first against second is " << 100*(double)score / (double)(count) << " %" << std::endl << std::endl;
    
    }

  }//end namespace GT

}//end namespace SBL

#endif
