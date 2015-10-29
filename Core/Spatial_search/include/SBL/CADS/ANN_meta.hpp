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
#ifndef _SBL_CADS_ANN_META_HPP_
#define _SBL_CADS_ANN_META_HPP_

/**
   \file ANN_meta.hpp
   \brief Nearest neighbor engine.
   \author Tom Dreyfus
   \details
   <b>Namespace</b>: CADS\n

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

namespace SBL
{

  namespace CADS
  {

    //List of classes
    template<class RandomizedANN, class IsLowerPoint> class T_ANN_meta;

    /**
       \sbl_add_package_main_class{Spatial_search, T_ANN_meta,
       Nearest neighbor engine designed for metric spaces.,
       \details ...
       }
    */
    template<class RandomizedANN, class IsLowerPoint = std::less<typename RandomizedANN::Point> >
    class T_ANN_meta
    {

    public:
    
      typedef T_ANN_meta<RandomizedANN, IsLowerPoint> Self;

      typedef typename RandomizedANN::FT             FT;

      typedef typename RandomizedANN::Point          Point;

      typedef typename RandomizedANN::Distance       Distance;

      typedef typename RandomizedANN::ANN_query_type Randomized_ANN_query_type;

      enum ANN_query_type
	{
	  ANN_BY_K = RandomizedANN::ANN_BY_K,
	  ANN_BY_RANGE = RandomizedANN::ANN_BY_RANGE
	};

    private:

      typedef std::pair<Point, FT> Priority_queue_element;

      class Is_larger_distance
      {
      public:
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

      //Attributes

    private:

      ANN_query_type              m_query_type;

      std::vector<RandomizedANN*> m_anns;

      //Constructors

    public:

      inline T_ANN_meta(unsigned n = 10, const RandomizedANN& ann = RandomizedANN());

      inline T_ANN_meta(Distance& distance, unsigned n = 10);

      inline ~T_ANN_meta(void);

    public:

      inline unsigned get_number_of_databases(void)const;

      inline const RandomizedANN& get_ith_database(unsigned i)const;

      inline RandomizedANN& get_ith_database(unsigned i);

      inline const Point& get_point(unsigned i)const;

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

      inline void set_query_type(ANN_query_type query_type);

      inline void set_number_of_neighbors(unsigned k);

      inline void set_range(const FT& range);

      inline unsigned get_number_of_neighbors(void)const;
    
      inline const FT& get_range(void)const;

      inline FT get_distance(const Point& p, const Point& q)const;

      inline unsigned get_number_of_points(unsigned i = 0)const;

      inline int get_nearest_neighbor(const Point& p, bool self_allowed)const;
      
      inline const Point& operator()(const Point& p, bool self_allowed)const;

      template <class OutputIterator>
      inline OutputIterator operator()(const Point& p, bool self_allowed, OutputIterator out)const;

    };//end class T_ANN_meta

    //Implementation

    template<class RandomizedANN, class IsLowerPoint>
    T_ANN_meta<RandomizedANN, IsLowerPoint>::
    T_ANN_meta(unsigned n, const RandomizedANN& ann)
      : m_anns(n, NULL)
    {
      for(unsigned i = 0; i < n; i++)
	this->m_anns[i] = new RandomizedANN(ann);
    }

    template<class RandomizedANN, class IsLowerPoint>
    T_ANN_meta<RandomizedANN, IsLowerPoint>::
    T_ANN_meta(Distance& distance, unsigned n)
    {
      for(unsigned i = 0; i < n; i++)
	this->m_anns.push_back(new RandomizedANN(distance));
    }

    template<class RandomizedANN, class IsLowerPoint>
    T_ANN_meta<RandomizedANN, IsLowerPoint>::
    ~T_ANN_meta(void)
    {
      this->clear();
      for(unsigned i = 0; i < this->m_anns.size(); i++)
          delete this->m_anns[i];
      this->m_anns.clear();
    }

    template<class RandomizedANN, class IsLowerPoint>
    unsigned
    T_ANN_meta<RandomizedANN, IsLowerPoint>::
    get_number_of_databases(void)const
    {
      return this->m_anns.size();
    }

    template<class RandomizedANN, class IsLowerPoint>
    const RandomizedANN& 
    T_ANN_meta<RandomizedANN, IsLowerPoint>::
    get_ith_database(unsigned i)const
    {
      return *this->m_anns[i];
    }

    template<class RandomizedANN, class IsLowerPoint>
     RandomizedANN&
    T_ANN_meta<RandomizedANN, IsLowerPoint>::
    get_ith_database(unsigned i)
    {
      return *this->m_anns[i];
    }

    template<class RandomizedANN, class IsLowerPoint>
    const typename T_ANN_meta<RandomizedANN, IsLowerPoint>::Point&
    T_ANN_meta<RandomizedANN, IsLowerPoint>::
    get_point(unsigned i)const
    {
      return this->m_anns[0]->get_point(i);
    }

    template<class RandomizedANN, class IsLowerPoint>
    void
    T_ANN_meta<RandomizedANN, IsLowerPoint>::
    insert(const Point& p)
    {
#ifdef SBL_OPENMP
#pragma omp parallel for
#endif
      for(unsigned i = 0; i < this->m_anns.size(); i++)
	{
	  this->m_anns[i]->insert(p);
	}
    }

    template<class RandomizedANN, class IsLowerPoint>
    template <class InputIterator>
    void 
    T_ANN_meta<RandomizedANN, IsLowerPoint>::
    insert(InputIterator begin, InputIterator end)
    {
#ifdef SBL_OPENMP
#pragma omp parallel for
#endif
      for(unsigned i = 0; i < this->m_anns.size(); i++)
	{
	  this->m_anns[i]->insert(begin, end);
	}
    }

    template<class RandomizedANN, class IsLowerPoint>
    void
    T_ANN_meta<RandomizedANN, IsLowerPoint>::
    clear(void)
    {
      for(unsigned i = 0; i < this->m_anns.size(); i++)
	this->m_anns[i]->clear();
    }

    template<class RandomizedANN, class IsLowerPoint>
    void
    T_ANN_meta<RandomizedANN, IsLowerPoint>::
    reset(void)
    {
      for(unsigned i = 0; i < this->m_anns.size(); i++)
	this->m_anns[i]->reset();
    }

    template<class RandomizedANN, class IsLowerPoint>
    void
    T_ANN_meta<RandomizedANN, IsLowerPoint>::
    set_query_type(ANN_query_type query_type)
    {
      this->m_query_type = query_type;
      for(unsigned i = 0; i < this->m_anns.size(); i++)
	this->m_anns[i]->set_query_type((Randomized_ANN_query_type)this->m_query_type);
    }

    template<class RandomizedANN, class IsLowerPoint>
    void
    T_ANN_meta<RandomizedANN, IsLowerPoint>::
    set_number_of_neighbors(unsigned k)
    {
      for(unsigned i = 0; i < this->m_anns.size(); i++)
	this->m_anns[i]->set_number_of_neighbors(k);
    }

    template<class RandomizedANN, class IsLowerPoint>
    void
    T_ANN_meta<RandomizedANN, IsLowerPoint>::
    set_range(const FT& range)
    {
      for(unsigned i = 0; i < this->m_anns.size(); i++)
	this->m_anns[i]->set_range(range);
    }

    template<class RandomizedANN, class IsLowerPoint>
    unsigned
    T_ANN_meta<RandomizedANN, IsLowerPoint>::
    get_number_of_neighbors(void)const
    {
      return this->m_anns[0]->get_number_of_neighbors();
    }
    
    template<class RandomizedANN, class IsLowerPoint>
    const typename T_ANN_meta<RandomizedANN, IsLowerPoint>::FT& 
    T_ANN_meta<RandomizedANN, IsLowerPoint>::
    get_range(void)const
    {
      return this->m_anns[0]->get_range();
    }

    template<class RandomizedANN, class IsLowerPoint>
    typename T_ANN_meta<RandomizedANN, IsLowerPoint>::FT 
    T_ANN_meta<RandomizedANN, IsLowerPoint>::
    get_distance(const Point& p, const Point& q)const
    {
      return this->m_anns[0]->get_distance(p, q);
    }

    template<class RandomizedANN, class IsLowerPoint>
    unsigned
    T_ANN_meta<RandomizedANN, IsLowerPoint>::
    get_number_of_points(unsigned i)const
    {
      assert(i < this->m_anns.size());
      return this->m_anns[i]->get_number_of_points();
    }

    template<class RandomizedANN, class IsLowerPoint>
    int
    T_ANN_meta<RandomizedANN, IsLowerPoint>::
    get_nearest_neighbor(const Point& p, bool self_allowed)const
    {
      if(this->m_anns[0]->get_number_of_points() == 0)
	return -1;
      
      int min = this->m_anns[0]->get_nearest_neighbor(p, self_allowed);
      
      FT min_d = this->get_distance(p, this->get_point(min));
      for(unsigned i = 1; i < this->m_anns.size(); i++)
	{
	  int q = this->m_anns[i]->get_nearest_neighbor(p, self_allowed);
	  FT d = this->get_distance(p, this->get_point(q));
	  //do not take the point itself
	  CGAL::Uncertain<bool> b1(d == 0);
	  if(b1.is_certain() && b1)
	    continue;
	  CGAL::Uncertain<bool> b2(d < min_d);
	  if(b2.is_certain() && b2)
	  if(d < min_d)
	    {
	      min_d = d;
	      min = q;
	    }
	}
    
      return min;
    }

    template<class RandomizedANN, class IsLowerPoint>
    const typename T_ANN_meta<RandomizedANN, IsLowerPoint>::Point& 
    T_ANN_meta<RandomizedANN, IsLowerPoint>::
    operator()(const Point& p, bool self_allowed)const
    {
      int nn = this->get_nearest_neighbor(p, self_allowed);
      if(nn < 0)
	return p;
      else
	return this->get_point(nn);
    }

    template<class RandomizedANN, class IsLowerPoint>
    template <class OutputIterator>
    OutputIterator
    T_ANN_meta<RandomizedANN, IsLowerPoint>::
    operator()(const Point& p, bool self_allowed, OutputIterator out)const
    {
      //a set for eliminating redudancy. Note that the Point type needs a less comparator
      std::set<Point, IsLowerPoint> results;
#ifdef SBL_OPENMP
#pragma omp parallel for
#endif
      for(unsigned i = 0; i < this->m_anns.size(); i++)
	(*this->m_anns[i])(p, self_allowed, std::inserter(results, results.begin()));

      Priority_queue sorted_results; 
      for(typename std::set<Point, IsLowerPoint>::const_iterator it = results.begin(); it != results.end(); it++)
	sorted_results.push(std::make_pair(*it, this->get_distance(p, *it)));

      unsigned k = 0;
      unsigned n = this->get_number_of_neighbors();
      if(this->m_query_type == ANN_BY_RANGE)
	n = sorted_results.size();

      while(!sorted_results.empty() && k < n)
	{
	  Priority_queue_element pair = sorted_results.top();
	  sorted_results.pop();

	  //do not take the point itself
	  if(pair.second == 0)
	    continue;

	  *out = pair.first;
	  out++;
	  k++;
	}

      return out;
    }

  }//end namespace CADS

}//end namespace SBL

#endif
