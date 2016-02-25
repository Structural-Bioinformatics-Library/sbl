#ifndef _CADS_NEAREST_NEIGHBOUR_QUERY_WITH_RTREE_HPP_
#define _CADS_NEAREST_NEIGHBOUR_QUERY_WITH_RTREE_HPP_

#include <string>
#include <iostream>
#include <fstream>

#include <cstdlib>
#include <set>

#include <boost/geometry.hpp>
#include <boost/geometry/index/rtree.hpp>
#include <boost/iterator/indirect_iterator.hpp>

namespace CADS{

  template <class SampleRep, class DistanceFunction> class T_Nearest_neighbour_query_with_rtree;

  template <class SampleRep, class DistanceFunction>
  class T_Nearest_neighbour_query_with_rtree{

  public:
    typedef T_Nearest_neighbour_query_with_rtree<SampleRep,
						 DistanceFunction>   Self;

    typedef DistanceFunction                                         Distance_function;

    typedef SampleRep                                                Sample_rep;

    typedef int                                                      Index_type;

    // typedef boost::geometry::index::rtree
    // <Sample_rep, boost::geometry::index::linear<16> >              RTree;
    // typedef boost::geometry::index::rtree
    // <Sample_rep, boost::geometry::index::quadratic<50> >           RTree;
    typedef boost::geometry::index::rtree
    <Sample_rep, boost::geometry::index::rstar<16> >                   RTree;

    typedef typename DistanceFunction::FT                                         NT;

  protected:

    RTree                                                                    m_rtree;

    DistanceFunction                                                             m_distance;

  public:

    static CGAL::Timer s_timer_query;

    static CGAL::Timer s_timer_insert;

  public:

    T_Nearest_neighbour_query_with_rtree(void) 
      : m_rtree()
    {
    }

    void init(const DistanceFunction& distance)
    {
      this->m_distance = distance;
      std::cout<<"----Created empty database for rtree"<<std::endl;
    }

    template<class InputIterator>
    void init(InputIterator begin, InputIterator end, const DistanceFunction& distance)
    {
      this->m_distance = distance;
      for(InputIterator it = begin; it != end; it++)
	this->m_rtree.insert(Sample_rep(*it));

      std::cout<<"----Created database for rtree"<<std::endl;

    }

    //!Functor
    template <class Sample>
    std::pair<Sample*, NT> operator()(Sample* sample){
      s_timer_query.start();
      Sample_rep rep(sample);
      std::list<Sample_rep>      results;
      //search neighbours for each sample      
      this->m_rtree.query(boost::geometry::index::nearest(rep, 1), std::back_inserter(results));
      s_timer_query.stop();
      return  std::make_pair(results.back()(), m_distance(sample, results.back()()));

    }

    template <class Sample>
    Index_type add_point_with_reinit(Sample* sample){
      s_timer_insert.start();
      Sample_rep rep(sample);
      this->m_rtree.insert(rep);
      s_timer_insert.stop();
      return this->m_rtree.size() - 1;
    }
 

  };

  template <class SampleRep, class DistanceFunction> 
  CGAL::Timer T_Nearest_neighbour_query_with_rtree<SampleRep, DistanceFunction>::s_timer_query;
  template <class SampleRep, class DistanceFunction> 
  CGAL::Timer T_Nearest_neighbour_query_with_rtree<SampleRep, DistanceFunction>::s_timer_insert;
}

#endif
