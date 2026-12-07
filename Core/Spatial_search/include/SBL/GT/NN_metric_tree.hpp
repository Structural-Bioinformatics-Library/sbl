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
#ifndef _SBL_GT_NN_METRIC_TREE_HPP_
#define _SBL_GT_NN_METRIC_TREE_HPP_

/**
   \file NN_metric_tree.hpp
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

#ifndef _STL_ITERATOR_
#define _STL_ITERATOR_
#include <iterator>
#endif

#ifndef _CGAL_UNCERTAIN_H_
#define _CGAL_UNCERTAIN_H_
#include <CGAL/Uncertain.h>
#endif

#ifndef _CGAL_UTILITY_H_
#define _CGAL_UTILITY_H_
#include <CGAL/utility.h>
#endif

#include <random>

namespace SBL
{

  namespace GT
  {

    //List of classes
    template<class DistanceFunction, template <class D, class S> class TNNEngine> class T_Splitter_default;
    template<class DistanceFunction, class SplitterFunction> class T_NN_metric_tree;


    /**
       \sbl_add_package_main_class{Spatial_search, T_Splitter_default,
       Nearest neighbor engine designed for metric spaces.,

       \details
       ...
       }
    */
    template<class DistanceFunction, template <class D, class S> class TNNEngine = T_NN_metric_tree>
    class T_Splitter_default
    {

    public:

      typedef T_Splitter_default<DistanceFunction, TNNEngine>  Self;

      enum Side
	{ 
	  LEFT = -1,
	  EQUAL = 0,
	  RIGHT = 1
	};

    private:

      typedef typename DistanceFunction::Point          Point;

      typedef typename DistanceFunction::FT             FT;

      typedef TNNEngine<DistanceFunction, Self>         NN_metric_tree;

      struct Is_less_number
      {

	inline bool operator()(const FT& x, const FT& y)const
	{
	  return CGAL::Uncertain<bool>(x < y).is_certain() && CGAL::Uncertain<bool>(x < y);
	}
   
      };//end struct Is_less_number

      //Attributes

    private:

      const NN_metric_tree*     m_pt;

      int                       m_pivot;

      FT                        m_median;

      mutable unsigned          m_uncertain_count;

      //Constructor

    public:

      inline T_Splitter_default(const NN_metric_tree* pt);

      inline ~T_Splitter_default(void);

      //Methods

    public:

      inline int get_pivot(void)const;

      static inline void set_random_seed(unsigned i);

      //build the splitter and return the interval of distances
      //between the points in the splitter and the pivot.
      template <class InputIterator>
      inline void build(InputIterator begin, InputIterator end);

      inline Side operator()(const Point& p)const;


    };//end class T_Splitter_default

    /**
       \sbl_add_package_main_class{Spatial_search, T_NN_metric_tree,
       Nearest neighbor engine designed for metric spaces.,
       \details ...
       }
    */
    template<class DistanceFunction, class SplitterFunction = T_Splitter_default<DistanceFunction> >
    class T_NN_metric_tree
    {
      //for nearest neighbor, do I keep all nodes in a leaf, or I take the nearest one ?

      //for k nearest neighbors, do I do a recursive search for
      //obtaining exactly k, or do I stop at a leaf ?

      //for range, I just take all the nodes in a leaf at range, but
      //this does not give any waranty. Note that for the forest, this
      //means just returning all points 

      //I have to incorporate the balancing criterion

    public:

      typedef T_NN_metric_tree<DistanceFunction, SplitterFunction> Self;

      typedef DistanceFunction                       Distance;

      typedef SplitterFunction                       Splitter;

      typedef typename DistanceFunction::FT          FT;

      typedef typename DistanceFunction::Point       Point;

      typedef std::list<unsigned>                    Point_container;

      enum ANN_query_type
	{ 
	  ANN_BY_K,
	  ANN_BY_RANGE
	};

    private:

      typedef typename Point_container::const_iterator Point_container_const_iterator;

      typedef std::pair<unsigned, FT> Priority_queue_element;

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
    
    private:

      Self*            m_parent;

      Self*            m_left_son;

      Self*            m_right_son;

      FT               m_lower_bound;

      FT               m_upper_bound;

      Point_container  m_bucket;

      std::vector<Point>* m_database;

      Splitter         m_splitter;

      unsigned         m_number_of_points;

      Distance*        m_distance;

      bool             m_is_internal_distance;

      bool             m_is_maximal_right_leaf;

      static ANN_query_type   s_query_type;

      static unsigned  s_bucket_maximal_size;

      static FT        s_range;

      static unsigned  s_number_of_neighbors;

      static double    s_unbalanced_ratio;

    public:

      inline T_NN_metric_tree(Self* parent = NULL);

      inline T_NN_metric_tree(Distance& distance, Self* parent = NULL);

      //create an empty copy of the other tree
      inline T_NN_metric_tree(const Self& other);

      inline ~T_NN_metric_tree(void);

      //Building 

    private:

      inline bool is_balanced(void)const;

      //check that this tree has sons, meaning that the bucket is split
      inline bool is_split_bucket(void)const;

      //check that the current bucket of this tree has too many points (more than the bucket size)
      inline bool is_overfull_bucket(void)const;

      //move a point from the current bucket to the left son of this tree
      inline void move_to_left_son(typename Point_container::iterator it);

      //move a point from the current bucket to the right son of this tree
      inline void move_to_right_son(typename Point_container::iterator it);

      //insert a point in the current bucket. Pre: this bucket is not split
      inline void insert_in_bucket(unsigned i);

      //insert a range of points in the current bucket. Pre: this bucket is not split
      template <class InputIterator>
      inline void insert_in_bucket(InputIterator begin, InputIterator end);

      //insert a point in one of the sons designated by the splitter; Pre: this bucket is split
      inline void insert_in_sons(unsigned i);

      //insert a range of points in one of the sons designated by the splitter; Pre: this bucket is split
      template <class InputIterator>
      inline void insert_in_sons(InputIterator begin, InputIterator end);

      //split the bucket by moving all points from the curent bucket to
      //the sons using the splitter rules. Pre: the sons were created.
      template <class InputIterator>
      inline void split_bucket(InputIterator begin, InputIterator end);

      //split the bucket by creating the sons and moving all points from
      //the curent bucket to the sons using the splitter rules
      inline void split_bucket(void);

      inline void remove_all_points(Point_container& points);

      //insert a point registered in the database in the tree (bucket or sons) and split the bucket if necessary.
      inline void insert_registered(unsigned i);

      //insert a point registered in the database in the tree (bucket or sons) and split the bucket if necessary.
      template <class InputIterator>
      inline void insert_indices(InputIterator begin, InputIterator end);

      inline const FT& get_distance_lower_bound(void)const;

      inline const FT& get_distance_upper_bound(void)const;
      
    public:

      //insert a point in the tree (bucket or sons) and split the bucket if necessary.
      inline void insert(const Point& p);

      //insert a range of points in the tree (bucket or sons) and split the bucket if necessary.
      template <class InputIterator>
      inline void insert(InputIterator begin, InputIterator end);

      //clear only the buckets: usefull when one wants to initialize the tree with a known distribution
      inline void clear_all_buckets(void);

      //totally clear the data structure
      inline void clear(void);

      //reset the data structure by collecting all the points and recreating the tree
      inline void reset(void);

      static inline void set_bucket_maximal_size(unsigned k);

      static inline void set_query_type(ANN_query_type query_type);

      static inline void set_number_of_neighbors(unsigned k);

      static inline void set_range(const FT& range);

      static inline void set_unbalanced_ratio(double d);

      //Queries 

    public:

      inline unsigned get_bucket_size(void)const;

      inline const Point& get_point(unsigned i)const;

      inline unsigned get_number_of_points(void)const;

      static inline unsigned get_bucket_maximal_size(void);

      static inline unsigned get_number_of_neighbors(void);
    
      static inline const FT& get_range(void);

      static inline double get_unbalanced_ratio(void);

      inline FT get_distance(const Point& p, const Point& q)const;

    private:

      inline void k_nearest_neighbors_in_bucket(unsigned k, const Point& p, bool self_allowed, std::multimap<FT, int>& nns)const;

      inline void k_nearest_neighbors_in_sons(unsigned k, const Point& p, bool self_allowed, std::multimap<FT, int>& nns)const;

      inline void k_nearest_neighbors(unsigned k, const Point& p, bool self_allowed, std::multimap<FT, int>& nns)const;

      template <class OutputIterator>
      inline OutputIterator range_nearest_neighbors(const Point& p, bool self_allowed, OutputIterator out)const;

      inline void get_nearest_neighbor_rec(const Point& p, bool self_allowed, int& nn)const;

    public:

      inline int get_nearest_neighbor(const Point& p, bool self_allowed)const;

      inline const Point& operator()(const Point& p, bool self_allowed)const;

      //Note that their operator for k NN cannot return more than tau neighbors (they return only the lead containing the query)
      template <class OutputIterator>
      inline OutputIterator operator()(const Point& p, bool self_allowed, OutputIterator out)const;

    };//end class T_NN_metric_tree

    //Implementation

    template<class DistanceFunction, template <class D, class S> class TNNEngine>
    T_Splitter_default<DistanceFunction, TNNEngine>::
    T_Splitter_default(const NN_metric_tree* pt) 
      : m_pt(pt),
	m_median(0)
    {
    }

    template<class DistanceFunction, template <class D, class S> class TNNEngine>
    T_Splitter_default<DistanceFunction, TNNEngine>::
    ~T_Splitter_default(void) 
    {
      this->m_pt = NULL;
    }

    template<class DistanceFunction, template <class D, class S> class TNNEngine>
    int
    T_Splitter_default<DistanceFunction, TNNEngine>::
    get_pivot(void)const
    {
      return this->m_pivot;
    }

    template<class DistanceFunction, template <class D, class S> class TNNEngine>
    void
    T_Splitter_default<DistanceFunction, TNNEngine>::
    set_random_seed(unsigned i)
    {
      std::srand(i);
    }

    //For the incremental version, no need to shuffle since only sets of size tau  are provided
    template<class DistanceFunction, template <class D, class S> class TNNEngine>
    template <class InputIterator>
    void
    T_Splitter_default<DistanceFunction, TNNEngine>::
    build(InputIterator begin, InputIterator end) 
    {
      assert(this->m_pt != NULL);
      unsigned index = std::rand() % NN_metric_tree::get_bucket_maximal_size();
      InputIterator it = begin;
      std::advance(it, index);
      this->m_pivot = *it;
      std::vector<FT> distances;
      unsigned i = 0;
      for(InputIterator it = begin; it != end && i < NN_metric_tree::get_bucket_maximal_size(); it++, i++)
	{
	  distances.push_back(this->m_pt->get_distance(this->m_pt->get_point(this->m_pivot), this->m_pt->get_point(*it)));
	}

      std::sort(distances.begin(), distances.end(), Is_less_number());
      this->m_median = distances[distances.size() / 2];

      assert(*distances.begin() != *distances.rbegin());;
      assert(CGAL::Uncertain<bool>(this->m_median > 0).is_certain() &&
	     CGAL::Uncertain<bool>(this->m_median > 0));
      this->m_uncertain_count = 0;
    }

    template<class DistanceFunction, template <class D, class S> class TNNEngine>
    typename T_Splitter_default<DistanceFunction, TNNEngine>::Side
    T_Splitter_default<DistanceFunction, TNNEngine>::
    operator()(const Point& p) const
    {
      assert(CGAL::Uncertain<bool>(this->m_median > 0).is_certain() &&
	     CGAL::Uncertain<bool>(this->m_median > 0));
      FT distance = this->m_pt->get_distance(p, this->m_pt->get_point(this->m_pivot));
      CGAL::Uncertain<bool> b_less(distance < this->m_median);
      CGAL::Uncertain<bool> b_greater(distance > this->m_median);
      if(b_less.is_certain() && b_less)
	return LEFT;
      else if(b_greater.is_certain() && b_greater)
	return RIGHT;
      else // uncertain or distance == median: alternate to keep both sides non-empty
	return (this->m_uncertain_count++ % 2 == 0) ? LEFT : RIGHT;
    }

    template<class DistanceFunction, class SplitterFunction>
    typename T_NN_metric_tree<DistanceFunction, SplitterFunction>::ANN_query_type
    T_NN_metric_tree<DistanceFunction, SplitterFunction>::s_query_type = T_NN_metric_tree<DistanceFunction, SplitterFunction>::ANN_BY_K;

    template<class DistanceFunction, class SplitterFunction>
    unsigned
    T_NN_metric_tree<DistanceFunction, SplitterFunction>::s_number_of_neighbors = 1;

    template<class DistanceFunction, class SplitterFunction>
    typename T_NN_metric_tree<DistanceFunction, SplitterFunction>::FT
    T_NN_metric_tree<DistanceFunction, SplitterFunction>::s_range = 1;

    template<class DistanceFunction, class SplitterFunction>
    unsigned
    T_NN_metric_tree<DistanceFunction, SplitterFunction>::s_bucket_maximal_size = 20;

    template<class DistanceFunction, class SplitterFunction>
    double
    T_NN_metric_tree<DistanceFunction, SplitterFunction>::s_unbalanced_ratio = -1;

    template<class DistanceFunction, class SplitterFunction>
    T_NN_metric_tree<DistanceFunction, SplitterFunction>::
    T_NN_metric_tree(Self* parent) 
      : m_parent(parent),
	m_left_son(NULL),
	m_right_son(NULL),
	m_lower_bound(-1),
	m_upper_bound(-1),
	m_database((parent == NULL) ? new std::vector<Point>() : parent->m_database),
	m_splitter(this),
	m_number_of_points(0),
	m_distance(new Distance()),
	m_is_internal_distance(true),
	m_is_maximal_right_leaf(true)
    {
    }

    template<class DistanceFunction, class SplitterFunction>
    T_NN_metric_tree<DistanceFunction, SplitterFunction>::
    T_NN_metric_tree(Distance& distance, Self* parent) 
      : m_parent(parent),
	m_left_son(NULL),
	m_right_son(NULL),
	m_lower_bound(-1),
	m_upper_bound(-1),
	m_database((parent == NULL) ? new std::vector<Point>() : parent->m_database),
	m_splitter(this),
	m_number_of_points(0),
	m_distance(&distance),
	m_is_internal_distance(false),
	m_is_maximal_right_leaf(true)
    {
    }

    template<class DistanceFunction, class SplitterFunction>
    T_NN_metric_tree<DistanceFunction, SplitterFunction>::
    T_NN_metric_tree(const Self& other) 
      : m_parent(NULL),
	m_left_son(NULL),
	m_right_son(NULL),
	m_lower_bound(-1),
	m_upper_bound(-1),
	m_database(new std::vector<Point>()),
	m_splitter(this),
	m_number_of_points(0),
	m_distance(new Distance(*other.m_distance)),
	m_is_internal_distance(true),
	m_is_maximal_right_leaf(true)
    {
    }

    template<class DistanceFunction, class SplitterFunction>
    T_NN_metric_tree<DistanceFunction, SplitterFunction>::
    ~T_NN_metric_tree(void) 
    {
      if(this->m_is_internal_distance && this->m_distance != NULL)
	delete this->m_distance;
      this->m_distance = NULL;
      this->clear();
    }
  
    template<class DistanceFunction, class SplitterFunction>
    bool
    T_NN_metric_tree<DistanceFunction, SplitterFunction>::
    is_overfull_bucket(void)const
    {
      return Self::get_bucket_maximal_size() < this->get_bucket_size();
    }
  
    template<class DistanceFunction, class SplitterFunction>
    bool
    T_NN_metric_tree<DistanceFunction, SplitterFunction>::
    is_balanced(void)const
    {
      if(Self::s_unbalanced_ratio <= 0)
	return true;
      if(this->is_split_bucket())
	return
	  this->m_left_son->get_number_of_points() < Self::s_unbalanced_ratio*this->m_right_son->get_number_of_points() &&
	  this->m_right_son->get_number_of_points() < Self::s_unbalanced_ratio*this->m_left_son->get_number_of_points();
      else
	return true;
    }
  
    template<class DistanceFunction, class SplitterFunction>
    bool
    T_NN_metric_tree<DistanceFunction, SplitterFunction>::
    is_split_bucket(void)const
    {
      return this->m_left_son != NULL;
    }
  
    template<class DistanceFunction, class SplitterFunction>
    void
    T_NN_metric_tree<DistanceFunction, SplitterFunction>::
    move_to_left_son(typename Point_container::iterator it)
    {
      assert(this->is_split_bucket());
      this->m_left_son->m_bucket.splice(this->m_left_son->m_bucket.begin(), this->m_bucket, it);
    }
  
    template<class DistanceFunction, class SplitterFunction>
    void
    T_NN_metric_tree<DistanceFunction, SplitterFunction>::
    move_to_right_son(typename Point_container::iterator it)
    {
      assert(this->is_split_bucket());
      this->m_right_son->m_bucket.splice(this->m_right_son->m_bucket.begin(), this->m_bucket, it);
    }
  
    template<class DistanceFunction, class SplitterFunction>
    void
    T_NN_metric_tree<DistanceFunction, SplitterFunction>::
    insert_in_bucket(unsigned i)
    {
      assert(!this->is_split_bucket());
      assert(this->m_number_of_points == 0 || !this->m_bucket.empty());
      this->m_bucket.push_back(i);
      if(this->is_overfull_bucket())
	this->split_bucket();
    }
  
    template<class DistanceFunction, class SplitterFunction>
    template <class InputIterator>
    void
    T_NN_metric_tree<DistanceFunction, SplitterFunction>::
    insert_in_bucket(InputIterator begin, InputIterator end)
    {
      assert(!this->is_split_bucket());
      std::copy(begin, end, std::back_inserter(this->m_bucket));
      if(this->is_overfull_bucket())
	this->split_bucket();
    }
  
    template<class DistanceFunction, class SplitterFunction>
    void
    T_NN_metric_tree<DistanceFunction, SplitterFunction>::
    insert_in_sons(unsigned i)
    {
      assert(this->is_split_bucket());
      FT d = this->get_distance(this->get_point(i), this->get_point(this->m_splitter.get_pivot()));
      if(d < this->m_lower_bound)
	this->m_lower_bound = d;
      if(d > this->m_upper_bound)
	this->m_upper_bound = d;
      
      switch(this->m_splitter((*this->m_database)[i]))
	{
	case Splitter::LEFT  : this->m_left_son->insert_registered(i); break;
	case Splitter::RIGHT : this->m_right_son->insert_registered(i); break;
	default              : assert(false);
	}
    }
  
    template<class DistanceFunction, class SplitterFunction>
    template <class InputIterator>
    void
    T_NN_metric_tree<DistanceFunction, SplitterFunction>::
    insert_in_sons(InputIterator begin, InputIterator end)
    {   
      Point_container left;
      Point_container right;
      for(InputIterator it = begin; it != end; it++)
	{
	  FT d = this->get_distance(this->get_point(*it), this->get_point(this->m_splitter.get_pivot()));
	  if(d < this->m_lower_bound)
	    this->m_lower_bound = d;
	  if(d > this->m_upper_bound)
	    this->m_upper_bound = d;
      
	  switch(this->m_splitter((*this->m_database)[*it]))
	    {
	    case Splitter::LEFT  : left.push_back(*it); break;
	    case Splitter::RIGHT : right.push_back(*it); break;
	    default              : assert(false);
	    }
	}

      this->m_left_son->insert_indices(left.begin(), left.end());
      this->m_right_son->insert_indices(right.begin(), right.end());
    }
  
    template<class DistanceFunction, class SplitterFunction>
    template <class InputIterator>
    void
    T_NN_metric_tree<DistanceFunction, SplitterFunction>::
    split_bucket(InputIterator begin, InputIterator end)
    {
      unsigned n = this->get_bucket_size();
      InputIterator it = begin;
      InputIterator next = it;
      while(next != end)
	{
	  next++;
	  FT d = this->get_distance(this->get_point(*it), this->get_point(this->m_splitter.get_pivot()));
	  switch(this->m_splitter((*this->m_database)[*it]))
	    {
	    case Splitter::LEFT  :
	      {
		this->move_to_left_son(it);
		if(this->m_left_son->m_lower_bound < 0 || (d < this->m_left_son->m_lower_bound && 0 < d))
		  this->m_left_son->m_lower_bound = d;
		if(this->m_left_son->m_upper_bound < 0 || (d > this->m_left_son->m_upper_bound))
		  this->m_left_son->m_upper_bound = d;
		break;
	      }
	    case Splitter::RIGHT :
	      {
		this->move_to_right_son(it);
		if(this->m_right_son->m_lower_bound < 0 || (d < this->m_right_son->m_lower_bound && 0 < d))
		  this->m_right_son->m_lower_bound = d;
		if(this->m_right_son->m_upper_bound < 0 || (d > this->m_right_son->m_upper_bound))
		  this->m_right_son->m_upper_bound = d;
		break;
	      }
	    default              : assert(false);
	    }
	  it = next;
	}      
      assert(this->m_left_son->get_bucket_size() + this->m_right_son->get_bucket_size() == n);
      assert(!this->m_left_son->m_bucket.empty());
      assert(!this->m_right_son->m_bucket.empty());
      assert(this->m_bucket.empty());
      this->m_left_son->m_number_of_points = this->m_left_son->get_bucket_size();
      this->m_right_son->m_number_of_points = this->m_right_son->get_bucket_size();
      if(this->m_left_son->is_overfull_bucket())
	this->m_left_son->split_bucket();
      if(this->m_right_son->is_overfull_bucket())
	this->m_right_son->split_bucket();
    }
  
    template<class DistanceFunction, class SplitterFunction>
    void
    T_NN_metric_tree<DistanceFunction, SplitterFunction>::
    split_bucket(void)
    {
      this->m_left_son  = new Self(*this->m_distance, this);
      this->m_right_son = new Self(*this->m_distance, this);
      this->m_left_son->m_is_maximal_right_leaf = false;
      this->m_is_maximal_right_leaf = false;
      
      this->m_splitter.build(this->m_bucket.begin(), this->m_bucket.end());

      this->split_bucket(this->m_bucket.begin(), this->m_bucket.end());
    }

    template<class DistanceFunction, class SplitterFunction>
    void
    T_NN_metric_tree<DistanceFunction, SplitterFunction>::
    remove_all_points(Point_container& points)
    {
      if(!this->is_split_bucket())
	points.splice(points.begin(), this->m_bucket, this->m_bucket.begin(), this->m_bucket.end());
      else
	{
	  this->m_left_son->remove_all_points(points);
	  this->m_right_son->remove_all_points(points);
	}
    }
  
    template<class DistanceFunction, class SplitterFunction>
    void
    T_NN_metric_tree<DistanceFunction, SplitterFunction>::
    insert_registered(unsigned i)
    {
      assert(i < this->m_database->size());
      
      // if(this->m_number_of_points > 0)
      // 	{
      // 	  const Point& q = (*this)((*this->m_database)[i], false);
      // 	  FT dist = this->get_distance((*this->m_database)[i], q);
      // 	  assert(CGAL::Uncertain<bool>(dist > 0).is_certain() &&
      // 		 CGAL::Uncertain<bool>(dist > 0));
      // 	}

      if(!this->is_split_bucket())
	this->insert_in_bucket(i);
      else
	this->insert_in_sons(i);
      this->m_number_of_points++;

      if(this->is_split_bucket() && this->m_parent == NULL && !this->is_balanced())
	this->reset();
      if(this->is_split_bucket() && this->is_balanced())
	{
	  if(!this->m_left_son->is_balanced())
	    this->m_left_son->reset();
	  else if(!this->m_right_son->is_balanced())
	    this->m_right_son->reset();
	}
    }
  
    template<class DistanceFunction, class SplitterFunction>
    void
    T_NN_metric_tree<DistanceFunction, SplitterFunction>::
    insert(const Point& p)
    {
      if(this->m_database == NULL)
	this->m_database = new std::vector<Point>();
      unsigned i = this->m_database->size();
      this->m_database->push_back(p);
      this->insert_registered(i);
    }
  
    template<class DistanceFunction, class SplitterFunction>
    template <class InputIterator>
    void
    T_NN_metric_tree<DistanceFunction, SplitterFunction>::
    insert_indices(InputIterator begin, InputIterator end)
    {
      if(!this->is_split_bucket())
        this->insert_in_bucket(begin, end);
      else
        this->insert_in_sons(begin, end);

      if(this->is_split_bucket())
        this->m_number_of_points = this->m_left_son->get_number_of_points() + this->m_right_son->get_number_of_points();
      else
        this->m_number_of_points = this->get_bucket_size();

      if(this->is_split_bucket() && this->m_parent == NULL && !this->is_balanced())
        this->reset();
      if(this->is_split_bucket() && this->is_balanced())
	{
	  if(!this->m_left_son->is_balanced())
	    this->m_left_son->reset();
	  else if(!this->m_right_son->is_balanced())
	    this->m_right_son->reset();
	}
    }
    
    template<class DistanceFunction, class SplitterFunction>
    const typename T_NN_metric_tree<DistanceFunction, SplitterFunction>::FT&
    T_NN_metric_tree<DistanceFunction, SplitterFunction>::
    get_distance_lower_bound(void)const
    {
      return this->m_lower_bound;
    }
    
    template<class DistanceFunction, class SplitterFunction>
    const typename T_NN_metric_tree<DistanceFunction, SplitterFunction>::FT&
    T_NN_metric_tree<DistanceFunction, SplitterFunction>::
    get_distance_upper_bound(void)const
    {
      return this->m_upper_bound;
    }
  
    //Constructing incrementally gives much more stable results than the
    //next variante. However, the precision is lower in general. For
    //stability reasons, we prefer this one for the moment
    //note: the random part seems to get more trouble. I found the same results without shuffling
    template<class DistanceFunction, class SplitterFunction>
    template <class InputIterator>
    void
    T_NN_metric_tree<DistanceFunction, SplitterFunction>::
    insert(InputIterator begin, InputIterator end)
    {
      if(this->m_database == NULL)
	this->m_database = new std::vector<Point>();
      std::copy(begin, end, std::back_inserter(*this->m_database));
      std::vector<unsigned> indices;
      for(unsigned i = 0; i < this->m_database->size(); i++)
	indices.push_back(i);
      std::shuffle(indices.begin(), indices.end(), std::mt19937(std::random_device()()));
      this->insert_indices(indices.begin(), indices.end());
    }

    template<class DistanceFunction, class SplitterFunction>
    void
    T_NN_metric_tree<DistanceFunction, SplitterFunction>::
    clear_all_buckets(void)
    {
      if(this->m_left_son != NULL)
	this->m_left_son->clear_all_buckets();
      if(this->m_right_son != NULL)
	this->m_right_son->clear_all_buckets();

      if(this->m_left_son == NULL && this->m_right_son == NULL)
	this->m_bucket.clear();

      this->m_lower_bound = -1;
      this->m_upper_bound = -1;
      assert(this->get_bucket_size() == 0);
    }
  
    template<class DistanceFunction, class SplitterFunction>
    void
    T_NN_metric_tree<DistanceFunction, SplitterFunction>::
    clear(void)
    {
      if(this->m_parent == NULL)
	delete this->m_database;
      this->m_database = NULL;
      this->m_parent = NULL;
      this->m_lower_bound = -1;
      this->m_upper_bound = -1;
      this->m_bucket.clear();
      if(this->is_split_bucket())
	{
	  delete this->m_left_son;
	  this->m_left_son = NULL;
	  delete this->m_right_son;
	  this->m_right_son = NULL;
	}
    }
  
    template<class DistanceFunction, class SplitterFunction>
    void
    T_NN_metric_tree<DistanceFunction, SplitterFunction>::
    reset(void)
    {
      //collect all the nodes
      Point_container points;
      this->remove_all_points(points);

      //clear the data structure
      this->m_number_of_points = 0;
      this->m_bucket.clear();
      this->m_lower_bound = -1;
      this->m_upper_bound = -1;
      if(this->is_split_bucket())
	{
	  delete this->m_left_son;
	  this->m_left_son = NULL;
	  delete this->m_right_son;
	  this->m_right_son = NULL;
	}

      //reinsert the points
      this->insert_indices(points.begin(), points.end());
    }
  
    template<class DistanceFunction, class SplitterFunction>
    void
    T_NN_metric_tree<DistanceFunction, SplitterFunction>::
    set_bucket_maximal_size(unsigned k)
    {
      assert(k > 0);
      Self::s_bucket_maximal_size = k;
    }
  
    template<class DistanceFunction, class SplitterFunction>
    void
    T_NN_metric_tree<DistanceFunction, SplitterFunction>::
    set_query_type(ANN_query_type query_type)
    {
      Self::s_query_type = query_type;
    }  
  
    template<class DistanceFunction, class SplitterFunction>
    void
    T_NN_metric_tree<DistanceFunction, SplitterFunction>::
    set_number_of_neighbors(unsigned k)
    {
      assert(k > 0);
      Self::s_number_of_neighbors = k;
    }
  
    template<class DistanceFunction, class SplitterFunction>
    void
    T_NN_metric_tree<DistanceFunction, SplitterFunction>::
    set_range(const FT& range)
    {
      assert(CGAL::Uncertain<bool>(range > 0).is_certain() &&
	     CGAL::Uncertain<bool>(range > 0));

      Self::s_range = range;
    }
  
    template<class DistanceFunction, class SplitterFunction>
    void
    T_NN_metric_tree<DistanceFunction, SplitterFunction>::
    set_unbalanced_ratio(double d)
    {
      Self::s_unbalanced_ratio = d;
    }
  
    template<class DistanceFunction, class SplitterFunction>
    unsigned
    T_NN_metric_tree<DistanceFunction, SplitterFunction>::
    get_bucket_size(void)const
    {
      return this->m_bucket.size();
    }
  
    template<class DistanceFunction, class SplitterFunction>
    unsigned
    T_NN_metric_tree<DistanceFunction, SplitterFunction>::
    get_bucket_maximal_size(void)
    {
      return Self::s_bucket_maximal_size;
    }
  
    template<class DistanceFunction, class SplitterFunction>
    const typename T_NN_metric_tree<DistanceFunction, SplitterFunction>::Point&
    T_NN_metric_tree<DistanceFunction, SplitterFunction>::
    get_point(unsigned i)const
    {
      return (*this->m_database)[i];
    }
    
    template<class DistanceFunction, class SplitterFunction>
    unsigned
    T_NN_metric_tree<DistanceFunction, SplitterFunction>::
    get_number_of_points(void)const
    {
      return this->m_number_of_points;
    }
  
    template<class DistanceFunction, class SplitterFunction>
    unsigned
    T_NN_metric_tree<DistanceFunction, SplitterFunction>::
    get_number_of_neighbors(void)
    {
      return Self::s_number_of_neighbors;
    }
  
    template<class DistanceFunction, class SplitterFunction>
    const typename DistanceFunction::FT&
    T_NN_metric_tree<DistanceFunction, SplitterFunction>::
    get_range(void)
    {
      return Self::s_range;
    }
  
    template<class DistanceFunction, class SplitterFunction>
    double
    T_NN_metric_tree<DistanceFunction, SplitterFunction>::
    get_unbalanced_ratio(void)
    {
      return Self::s_unbalanced_ratio;
    }
    
    template<class DistanceFunction, class SplitterFunction>
    typename DistanceFunction::FT
    T_NN_metric_tree<DistanceFunction, SplitterFunction>::
    get_distance(const Point& p, const Point& q)const
    {
      assert(this->m_distance != NULL);
      return (*this->m_distance)(p, q);
    } 
  
    template<class DistanceFunction, class SplitterFunction>
    void
    T_NN_metric_tree<DistanceFunction, SplitterFunction>::
    k_nearest_neighbors_in_bucket(unsigned k, const Point& p, bool self_allowed, std::multimap<FT, int>& nns)const
    {      
      assert(!this->is_split_bucket());
      
      Priority_queue pq;
      for(typename Point_container::const_iterator 
	    it = this->m_bucket.begin(); it != this->m_bucket.end(); it++)
	{
	  FT d = this->get_distance((*this->m_database)[*it], p);
	  if(nns.size() < k)
	    nns.insert(std::make_pair(d, *it));
	  else if(d < nns.rbegin()->first)
	    {
	      nns.insert(std::make_pair(d, *it));
	      nns.erase(std::prev(nns.end()));
	    }
	}
    }
  
    template<class DistanceFunction, class SplitterFunction>
    void
    T_NN_metric_tree<DistanceFunction, SplitterFunction>::
    k_nearest_neighbors_in_sons(unsigned k, const Point& p, bool self_allowed, std::multimap<FT, int>& nns)const
    {
      assert(this->is_split_bucket());

      FT tau = -1;
      if(nns.size() > 0)
	tau = nns.rbegin()->first;


      FT l = this->get_distance(p,  (*this->m_database)[this->m_splitter.get_pivot()]);
      
      if(nns.size() < k)
	{
	  nns.insert(std::make_pair(l, this->m_splitter.get_pivot()));
	  tau = l;
	}
      else if(l < tau)
	{
	  nns.insert(std::make_pair(l, this->m_splitter.get_pivot()));
	  nns.erase(std::prev(nns.end()));
	  tau = l;
	}
	  
      FT min_left = this->m_left_son->get_distance_lower_bound();
      if(min_left < tau)
	min_left = 0;
      else
	min_left -= tau;
      FT max_left = this->m_left_son->get_distance_upper_bound() +  tau;
      FT min_right = this->m_right_son->get_distance_lower_bound();
      if(min_right < tau)
	min_right = 0;
      else
	min_right -= tau;
      FT max_right = this->m_right_son->get_distance_upper_bound() + tau;
      if(!this->m_left_son->is_split_bucket() || (l >= min_left && l <= max_left))
	this->m_left_son->k_nearest_neighbors(k, p, self_allowed, nns);
      
      if(!this->m_right_son->is_split_bucket() || (l >= min_right && l <= max_right))
	this->m_right_son->k_nearest_neighbors(k, p, self_allowed, nns);
      
    }
  
    template<class DistanceFunction, class SplitterFunction>
    void
    T_NN_metric_tree<DistanceFunction, SplitterFunction>::
    k_nearest_neighbors(unsigned k, const Point& p, bool self_allowed, std::multimap<FT, int>& nns)const
    {
      if(!this->is_split_bucket())
	this->k_nearest_neighbors_in_bucket(k, p, self_allowed, nns);
      else
	this->k_nearest_neighbors_in_sons(k, p, self_allowed, nns);
    }

    template<class DistanceFunction, class SplitterFunction>
    template <class OutputIterator>
    OutputIterator
    T_NN_metric_tree<DistanceFunction, SplitterFunction>::
    range_nearest_neighbors(const Point& p, bool self_allowed, OutputIterator out)const
    {
      if(this->is_split_bucket())
	{
	  FT l = this->get_distance(p,  (*this->m_database)[this->m_splitter.get_pivot()]);
	  
	  FT min_left = this->m_left_son->get_distance_lower_bound();
	  if(min_left < Self::s_range)
	    min_left = 0;
	  else
	    min_left -= Self::s_range;
	  FT max_left = this->m_left_son->get_distance_upper_bound() +  Self::s_range;
	  FT min_right = this->m_right_son->get_distance_lower_bound();
	  if(min_right < Self::s_range)
	    min_right = 0;
	  else
	    min_right -= Self::s_range;
	  FT max_right = this->m_right_son->get_distance_upper_bound() +  Self::s_range;

	  if(!this->m_left_son->is_split_bucket() || (l >= min_left && l <= max_left))
	    out = this->m_left_son->range_nearest_neighbors(p, self_allowed, out);
	  
	  if(!this->m_right_son->is_split_bucket() || (l >= min_right && l <= max_right))
	    out = this->m_right_son->range_nearest_neighbors(p, self_allowed, out);
	}
      else
	for(typename Point_container::const_iterator 
	      it = this->m_bucket.begin(); it != this->m_bucket.end(); it++)
	  {
	    FT d = this->get_distance(p, (*this->m_database)[*it]);
	    if(!self_allowed)
	      {
		CGAL::Uncertain<bool> b1(d == 0);
		if(b1.is_certain() && b1)
		  continue;
	      }
	    CGAL::Uncertain<bool> b2(d <= Self::s_range);
	    if(b2.is_certain() && b2)
	      {
		*out = (*this->m_database)[*it];
		out++;
	      }

	  }
      return out;
    }


    template<class DistanceFunction, class SplitterFunction>
    void
    T_NN_metric_tree<DistanceFunction, SplitterFunction>::
    get_nearest_neighbor_rec(const Point& p, bool self_allowed, int& nn)const
    {  
      FT tau = -1;
      if(nn >= 0)
	tau = this->get_distance(p,  (*this->m_database)[nn]);

      if(tau == 0)
	return;
      
      if(this->is_split_bucket())
	{
	  FT l = this->get_distance(p,  (*this->m_database)[this->m_splitter.get_pivot()]);
	  	  
	  if(tau < 0 || l < tau)
	    {
	      if(self_allowed || l != 0)
		{
		  nn = this->m_splitter.get_pivot();
		  tau = l;
		}
	    }	  

	  bool visit_left = !this->m_left_son->is_split_bucket();
	  if(!visit_left)
	    {
	      FT min_left = this->m_left_son->get_distance_lower_bound();
	      if(min_left < tau)
		min_left = 0;
	      else
		min_left -= tau;
	      FT max_left = this->m_left_son->get_distance_upper_bound() + tau;
	      visit_left = (l >= min_left && l <= max_left);
	    }

	  bool visit_right = !this->m_right_son->is_split_bucket();
	  if(!visit_right)
	    {
	      FT min_right = this->m_right_son->get_distance_lower_bound();
	      if(min_right < tau)
		min_right = 0;
	      else
		min_right -= tau;
	      FT max_right = this->m_right_son->get_distance_upper_bound() + tau;
	      visit_right = (l >= min_right && l <= max_right);
	    }
	    
	  if(visit_left)
	    {
	      this->m_left_son->get_nearest_neighbor_rec(p, self_allowed, nn);
	    }
	  if(visit_right)
	    {
	      this->m_right_son->get_nearest_neighbor_rec(p, self_allowed, nn);
	    }
	      
	}
      else
	{
	  typename Point_container::const_iterator it = this->m_bucket.begin();
	  typename Point_container::const_iterator min_it = it;
	  FT min = tau;
	  for(; it != this->m_bucket.end(); it++)
	    {
	      FT dist = this->get_distance(p, (*this->m_database)[*it]);
	      if(!self_allowed)
		{
		  CGAL::Uncertain<bool> b2(dist == 0);
		  if(b2.is_certain() && b2)
		    continue;
		}
	      CGAL::Uncertain<bool> b3(min < 0 || dist < min);
	      if(b3.is_certain() && b3)
		{
		  min = dist;
		  min_it = it;
		}
	    }

	  if(min < tau)
	    nn = *min_it;
	}
    }
    
    template<class DistanceFunction, class SplitterFunction>
      int
      T_NN_metric_tree<DistanceFunction, SplitterFunction>::
      get_nearest_neighbor(const Point& p, bool self_allowed)const
    {
      int nn = -1;
      this->get_nearest_neighbor_rec(p, self_allowed, nn);
      return nn;
    }

    
    template<class DistanceFunction, class SplitterFunction>
    const typename DistanceFunction::Point&
    T_NN_metric_tree<DistanceFunction, SplitterFunction>::
    operator()(const Point& p, bool self_allowed)const
    {
      int nn = this->get_nearest_neighbor(p, self_allowed);
      if(nn < 0)
	return p;
      else
	return (*this->m_database)[nn];
    }
  
    template<class DistanceFunction, class SplitterFunction>
    template <class OutputIterator>
    OutputIterator
    T_NN_metric_tree<DistanceFunction, SplitterFunction>::
    operator()(const Point& p, bool self_allowed, OutputIterator out)const
    {
      switch(Self::s_query_type)
	{
	case ANN_BY_K    :
	  {
	    std::multimap<FT, int> nns;
	    this->k_nearest_neighbors(Self::get_number_of_neighbors(), p, self_allowed, nns);
	    for(typename std::multimap<FT, int>::const_iterator it = nns.begin(); it != nns.end(); it++) *out = this->get_point(it->second);
	    break;
	  }
	case ANN_BY_RANGE: out = this->range_nearest_neighbors(p, self_allowed, out); break;
	}
      return out;
    }

  }//end namespace GT

}//end namespace SBL

#endif


/*
            (100)

        (46)     (54)

      (19)(27) (17)(37)

                 (17)(20)

 */
