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
//                 
// Contact       : sbl-contact@inria.fr
//

#ifndef _SBL_GT_NN_LINEAR_SCAN_HPP_
#define _SBL_GT_NN_LINEAR_SCAN_HPP_

/**
   \file NN_linear_scan.hpp
   \brief Nearest neighbor engine.
   \author Tom Dreyfus
   \details
   <b>Namespace</b>: GT\n

   <b>Dependency level</b>: 0\n
 
   <b>Dependency list</b> : None\n
 
   <b>External Dependency list</b> : None
*/

#ifndef _STL_LIST_
#define _STL_LIST_
#include <list>
#endif

#ifndef _STL_SET_
#define _STL_SET_
#include <set>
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

#ifndef _CGAL_UTILITY_H_
#define _CGAL_UTILITY_H_
#include <CGAL/utility.h>
#endif

#ifndef _CGAL_UNCERTAIN_H_
#define _CGAL_UNCERTAIN_H_
#include <CGAL/Uncertain.h>
#endif

#include<random>

namespace SBL
{

  namespace GT
  {

    //List of classes
    template<class DistanceFunction> class T_NN_linear_scan;

    /**
       \sbl_add_package_main_class{Spatial_search, T_NN_linear_scan,
       Naive algorithm looking for the nearest neighbors of a point in a database w.r.t a metric space,
       Naive algorithm looking for the nearest neighbors of a point in a database w.r.t a metric space
       }
    */
    template<class DistanceFunction>
    class T_NN_linear_scan
    {
      //for nearest neighbor, do I keep all nodes in a leaf, or I take the nearest one ?

      //for k nearest neighbors, do I do a recursive search for
      //obtaining exactly k, or do I stop at a leaf ?

      //for range, I just take all the nodes in a leaf at range, but
      //this does not give any waranty. Note that for the forest, this
      //means just returning all points 

      //I have to incorporate the balancing criterion

    public:

      typedef T_NN_linear_scan<DistanceFunction> Self;

      typedef DistanceFunction                       Distance;

      typedef typename DistanceFunction::FT          FT;

      typedef typename DistanceFunction::Point       Point;

      //Here is a vector instead of a list: not the case in ANN_proximity_tree !!!!
      typedef std::vector<Point>                     Point_container;

      enum NN_query_type
	{ 
	  ANN_BY_K,
	  ANN_BY_RANGE
	};

    private:

      typedef typename Point_container::const_iterator Point_container_const_iterator;

      typedef std::pair<Point_container_const_iterator, FT> Priority_queue_element;

      struct Is_larger_distance
      {
	inline bool operator()(const Priority_queue_element& x, const Priority_queue_element& y)const
	{
	  CGAL::Uncertain<bool> b(y.second < x.second);
	  return b.is_certain() && b;
	}
      };

      typedef std::priority_queue
      <Priority_queue_element,
       std::vector<Priority_queue_element>,
       Is_larger_distance>                                   Priority_queue;
    

    private:

      Point_container  m_database;

      Distance*        m_distance;

      bool             m_is_internal_distance;

      NN_query_type    m_query_type;

      unsigned         m_number_of_neighbors;

      FT               m_range;

    public:

      inline T_NN_linear_scan(void);

      inline T_NN_linear_scan(Distance& distance);

      //create an empty copy of the other algo
      inline T_NN_linear_scan(const Self& other);

      inline ~T_NN_linear_scan(void);

      //Building 

    public:

      //insert a point in the tree (bucket or sons) and split the bucket if necessary.
      inline void insert(const Point& p);

      //insert a range of points in the tree (bucket or sons) and split the bucket if necessary.
      template <class InputIterator>
      inline void insert(InputIterator begin, InputIterator end);

      //totally clear the data structure
      inline void clear(void);

      //reset the data structure by collecting all the points and recreating the tree
      inline void reset(void);

      inline void set_query_type(NN_query_type query_type);

      inline void set_number_of_neighbors(unsigned k);

      inline void set_range(const FT& range);

      //Queries 

    public:

      template <class OutputIterator>
      inline OutputIterator get_database(OutputIterator out)const;

      inline const Point& get_point(unsigned int i)const;

      inline Point& get_point(unsigned int i);

      inline unsigned get_number_of_points(void)const;

      inline unsigned get_number_of_neighbors(void)const;
    
      inline const FT& get_range(void);

      inline FT get_distance(const Point& p, const Point& q)const;

    private:

      template <class OutputIterator>
      inline std::pair<OutputIterator, unsigned> k_nearest_neighbors(unsigned k, const Point& p, bool self_allowed, OutputIterator out)const;

      template <class OutputIterator>
      inline OutputIterator range_nearest_neighbors(const Point& p, bool self_allowed, OutputIterator out)const;

    public:

      inline int get_nearest_neighbor(const Point& p, bool self_allowed)const;
      
      inline const Point& operator()(const Point& p, bool self_allowed)const;

      //Note that their operator for k NN cannot return more than tau neighbors (they return only the lead containing the query)
      template <class OutputIterator>
      inline OutputIterator operator()(const Point& p, bool self_allowed, OutputIterator out)const;

    };//end class T_NN_linear_scan

    //Implementation

    template<class DistanceFunction>
    T_NN_linear_scan<DistanceFunction>::
    T_NN_linear_scan(void) 
      : m_distance(new Distance()),
	m_query_type(ANN_BY_K),
	m_number_of_neighbors(1),
	m_range(1)
    {
    }

    template<class DistanceFunction>
    T_NN_linear_scan<DistanceFunction>::
    T_NN_linear_scan(Distance& distance) 
      : m_distance(&distance),
	m_query_type(ANN_BY_K),
	m_number_of_neighbors(1),
	m_range(1)
    {
    }

    template<class DistanceFunction>
    T_NN_linear_scan<DistanceFunction>::
    T_NN_linear_scan(const Self& other) 
      : m_distance(new Distance(*other.m_distance)),
	m_query_type(ANN_BY_K),
	m_number_of_neighbors(1),
	m_range(1)
    {
    }

    template<class DistanceFunction>
    T_NN_linear_scan<DistanceFunction>::
    ~T_NN_linear_scan(void) 
    {
      if(this->m_is_internal_distance)
	delete this->m_distance;
      this->m_distance = NULL;
      this->clear();
    }
  
    template<class DistanceFunction>
    void
    T_NN_linear_scan<DistanceFunction>::
    insert(const Point& p)
    {
      //there is no point, or p is not already in the database.
      // if(this->m_database.size() > 0)
      // 	{
      // 	  CGAL::Uncertain<bool> b1(this->get_distance(p, (*this)(p, true)) == 0);
      // 	  if(b1.is_certain() && b1)
      // 	    return;
      // 	}

      // assert(this->get_number_of_points() == 0 || 
      // 	     (CGAL::Uncertain<bool>(this->get_distance(p, (*this)(p, true)) > 0) &&
      // 	      CGAL::Uncertain<bool>(this->get_distance(p, (*this)(p, true)) > 0)));
      this->m_database.push_back(p);
    }
  
    //Constructing incrementally gives much more stable results than the
    //next variante. However, the precision is lower in general. For
    //stability reasons, we prefer this one for the moment
    //note: the random part seems to get more trouble. I found the same results without shuffling
    template<class DistanceFunction>
    template <class InputIterator>
    void
    T_NN_linear_scan<DistanceFunction>::
    insert(InputIterator begin, InputIterator end)
    {
      std::vector<Point> points;
      std::copy(begin, end, std::back_inserter(points));
      //std::srand(time(NULL));
      //std::shuffle(points.begin(), points.end(), std::mt19937(std::random_device()()));
      for(unsigned i = 0; i < points.size(); i++)
	this->insert(points[i]);
    }
  
    template<class DistanceFunction>
    void
    T_NN_linear_scan<DistanceFunction>::
    clear(void)
    {
      this->m_database.clear();
    }
  
    template<class DistanceFunction>
    void
    T_NN_linear_scan<DistanceFunction>::
    reset(void)
    {
    }
  
    template<class DistanceFunction>
    void
    T_NN_linear_scan<DistanceFunction>::
    set_query_type(NN_query_type query_type)
    {
      this->m_query_type = query_type;
    }  
  
    template<class DistanceFunction>
    void
    T_NN_linear_scan<DistanceFunction>::
    set_number_of_neighbors(unsigned k)
    {
      assert(k > 0);
      this->m_number_of_neighbors = k;
    }
  
    template<class DistanceFunction>
    void
    T_NN_linear_scan<DistanceFunction>::
    set_range(const FT& range)
    {
      assert(CGAL::Uncertain<bool>(range > 0).is_certain() && CGAL::Uncertain<bool>(range > 0));
      this->m_range = range;
    }
  
    template<class DistanceFunction>
    template <class OutputIterator>
    OutputIterator
    T_NN_linear_scan<DistanceFunction>::
    get_database(OutputIterator out)const
    {
      for(unsigned i = 0; i < this->m_database.size(); i++)
	{
	  *out = this->m_database[i];
	  out++;
	}
      return out;
    }
  
    template<class DistanceFunction>
    const typename T_NN_linear_scan<DistanceFunction>::Point&
    T_NN_linear_scan<DistanceFunction>::
    get_point(unsigned int i)const
    {
      assert(i < this->get_number_of_points());
      return this->m_database[i];
    }
  
    template<class DistanceFunction>
    typename T_NN_linear_scan<DistanceFunction>::Point&
    T_NN_linear_scan<DistanceFunction>::
    get_point(unsigned int i)
    {
      assert(i < this->get_number_of_points());
      return this->m_database[i];
    }

    template<class DistanceFunction>
    unsigned
    T_NN_linear_scan<DistanceFunction>::
    get_number_of_points(void)const
    {
      return this->m_database.size();
    }
  
    template<class DistanceFunction>
    unsigned
    T_NN_linear_scan<DistanceFunction>::
    get_number_of_neighbors(void)const
    {
      return this->m_number_of_neighbors;
    }
  
    template<class DistanceFunction>
    const typename DistanceFunction::FT&
    T_NN_linear_scan<DistanceFunction>::
    get_range(void)
    {
      return this->m_range;
    }
    
    template<class DistanceFunction>
    typename DistanceFunction::FT
    T_NN_linear_scan<DistanceFunction>::
    get_distance(const Point& p, const Point& q)const
    {
      assert(this->m_distance != NULL);
      return (*this->m_distance)(p, q);
    } 
  
    template<class DistanceFunction>
    template <class OutputIterator>
    std::pair<OutputIterator, unsigned>
    T_NN_linear_scan<DistanceFunction>::
    k_nearest_neighbors(unsigned k, const Point& p, bool self_allowed, OutputIterator out)const
    {
      if(this->get_number_of_points() <= k)
	return  std::make_pair(std::copy(this->m_database.begin(), this->m_database.end(), out),
			       k - this->get_number_of_points());

      Priority_queue pq;
      for(typename Point_container::const_iterator 
	    it = this->m_database.begin(); it != this->m_database.end(); it++)
	pq.push(std::make_pair(it, this->get_distance(*it, p)));
      
      unsigned i = 0;
      while(i < k)
	{
	  if(!self_allowed && pq.top().second == 0)
	    {
	      pq.pop();
	      continue;
	    }
	  *out = *pq.top().first;
	  out++;
	  pq.pop();
	  i++;
	}

      return std::make_pair(out, 0);
    }

    template<class DistanceFunction>
    template <class OutputIterator>
    OutputIterator
    T_NN_linear_scan<DistanceFunction>::
    range_nearest_neighbors(const Point& p, bool self_allowed, OutputIterator out)const
    {
      for(typename Point_container::const_iterator 
	    it = this->m_database.begin(); it != this->m_database.end(); it++)
	{
	  FT d = this->get_distance(p, *it);
	  if(!self_allowed)
	    {
	      CGAL::Uncertain<bool> b1(d == 0);
	      if(b1.is_certain()  && b1)
		continue;
	    }
	  CGAL::Uncertain<bool> b2(d <= this->m_range);
	  if(b2.is_certain()  && b2)
	    {
	      *out = *it;
	      out++;
	    }
	  
	}
      return out;
    }

    template<class DistanceFunction>
    int
    T_NN_linear_scan<DistanceFunction>::
    get_nearest_neighbor(const Point& p, bool self_allowed)const
    {
      if(this->m_database.empty())
	return -1;
      
      unsigned i = 0;
      int min_i = i;
      FT min = this->get_distance(p, this->m_database[min_i]);
      i++;
      if(!self_allowed)
	{
	  //do not take the point itself, if possible
	  CGAL::Uncertain<bool> b(min == 0);
	  if(b.is_certain() && b && i < this->m_database.size())
	    {
	      min_i = i;
	      min = this->get_distance(p, this->m_database[min_i]);
	      i++;
	    }
	}
      for(; i < this->m_database.size(); i++)
	{
	  FT dist = this->get_distance(p, this->m_database[i]);
	  CGAL::Uncertain<bool> b1(dist == 0);
	  if(!self_allowed && b1.is_certain() && b1)
	    continue;
	  CGAL::Uncertain<bool> b2(dist < min);
	  if(b2.is_certain() && b2)
	    {
	      min = dist;
	      min_i = i;
	    }
	}

      return min_i;
    }
    
    template<class DistanceFunction>
    const typename DistanceFunction::Point&
    T_NN_linear_scan<DistanceFunction>::
    operator()(const Point& p, bool self_allowed)const
    {
      int nn = this->get_nearest_neighbor(p, self_allowed);
      if(nn < 0)
	return p;
      else
	return this->m_database[nn];
    }
  
    template<class DistanceFunction>
    template <class OutputIterator>
    OutputIterator
    T_NN_linear_scan<DistanceFunction>::
    operator()(const Point& p, bool self_allowed, OutputIterator out)const
    {
      switch(this->m_query_type)
	{
	case ANN_BY_K    : out = this->k_nearest_neighbors(Self::get_number_of_neighbors(), p, self_allowed, out).first; break;
	case ANN_BY_RANGE: out = this->range_nearest_neighbors(p, self_allowed, out); break;
	}
      return out;
    }

  }//end namespace GT

}//end namespace SBL

#endif
