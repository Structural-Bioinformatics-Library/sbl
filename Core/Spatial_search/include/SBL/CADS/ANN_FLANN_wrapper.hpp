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

#ifndef _SBL_CADS_ANN_FLANN_WRAPPER_HPP_
#define _SBL_CADS_ANN_FLANN_WRAPPER_HPP_

#include <flann/flann.hpp>

namespace SBL
{

  namespace CADS
  {

    //List of classes
    template <class GetDistance, class GetPoint, class IndexParams, class SearchParams>
    class T_ANN_FLANN_wrapper;

    /**
       \sbl_add_package_main_class{Spatial_search, T_ANN_FLANN_wrapper,
       Nearest neighbor engine from FLANN library,
       \details ...
       }
    */
    template <class GetDistance, 
	      class GetPoint, 
	      class IndexParams = flann::LinearIndexParams,
	      class SearchParams = flann::SearchParams>
    class T_ANN_FLANN_wrapper
    {

    public:

      typedef T_ANN_FLANN_wrapper<GetDistance, GetPoint, IndexParams, SearchParams>     Self;

      typedef GetDistance                                                       Get_distance;

      typedef GetDistance                                                       Distance;

      typedef GetPoint                                                          Get_point;

      typedef typename GetDistance::FT            FT;

      typedef typename GetDistance::Point         Point;

      typedef flann::Index<GetDistance>           flann_index_type;

      enum ANN_query_type
	{
	  ANN_BY_K,
	  ANN_BY_RANGE
	};

    private:

      Get_distance*         m_distance;

      bool                  m_internal_distance;

      bool                  m_internal_get_point;

      Get_point*            m_get_point;

      std::vector<Point>    m_database;

      IndexParams           m_index_params;

      SearchParams          m_search_params;

      flann_index_type*     m_flann_index;

      ANN_query_type        m_query_type;

      unsigned              m_number_of_neighbors;

      FT                    m_range;
  
    public:

      inline T_ANN_FLANN_wrapper(unsigned k = 1, 
                                 const IndexParams& index_params = IndexParams(),
                                 const SearchParams& search_params = SearchParams());

      inline T_ANN_FLANN_wrapper(Get_distance& distance,
				 Get_point& get_point,
				 unsigned k = 1, 
				 const IndexParams& index_params = IndexParams(),
				 const SearchParams& search_params = SearchParams());

      inline T_ANN_FLANN_wrapper(const Self& other);

      inline ~T_ANN_FLANN_wrapper(void);

      inline const Point& get_point(unsigned i)const;

      inline FT get_distance(const Point& p, const Point& q)const;

      inline void set_query_type(ANN_query_type query_type);

      inline void set_number_of_neighbors(unsigned k);

      inline void set_range(const FT& range);

      inline void reset(void);

      inline void clear(void);

      inline void insert(const Point& p);

      template <class InputIterator>
      inline void insert(InputIterator begin, InputIterator end);

      inline int get_nearest_neighbor(const Point& p, bool self_allowed)const;
      
      inline const Point& operator()(const Point& p, bool self_allowed)const;

      template <class OutputIterator>
      inline OutputIterator operator()(const Point& p, bool self_allowed, OutputIterator out)const;  

    };//end class T_ANN_FLANN_wrapper

    //Implementation

    template <class GetDistance, class GetPoint, class IndexParams, class SearchParams>
    T_ANN_FLANN_wrapper<GetDistance, GetPoint, IndexParams, SearchParams>::
    T_ANN_FLANN_wrapper(unsigned k, 
                        const IndexParams& index_params,
                        const SearchParams& search_params)
      : m_index_params(),
        m_search_params(),
        m_distance(new Get_distance()),
        m_internal_distance(true),
        m_get_point(new Get_point()),
        m_internal_get_point(true),
        m_flann_index(NULL),
        m_number_of_neighbors(k),
        m_range(1),
	m_query_type(ANN_BY_K)
    {
    }

    template <class GetDistance, class GetPoint, class IndexParams, class SearchParams>
    T_ANN_FLANN_wrapper<GetDistance, GetPoint, IndexParams, SearchParams>::
    T_ANN_FLANN_wrapper(Get_distance& distance,
			Get_point& get_point,
			unsigned k, 
			const IndexParams& index_params,
			const SearchParams& search_params)
      : m_index_params(),
	m_search_params(),
	m_distance(&distance),
	m_internal_distance(false),
	m_get_point(&get_point),
	m_internal_get_point(false),
	m_flann_index(NULL),
        m_number_of_neighbors(k),
	m_range(1),
	m_query_type(ANN_BY_K)
    {
    }

    template <class GetDistance, class GetPoint, class IndexParams, class SearchParams>
    T_ANN_FLANN_wrapper<GetDistance, GetPoint, IndexParams, SearchParams>::
    T_ANN_FLANN_wrapper(const Self& other)
      : m_index_params(other.m_index_params),
	m_search_params(other.m_search_params),
	m_distance(other.m_internal_distance ? new Get_distance() : other.m_distance),
	m_internal_distance(other.m_internal_distance),
	m_get_point(other.m_internal_get_point ? new Get_point() : other.m_get_point),
	m_internal_get_point(other.m_get_point),
	m_flann_index(NULL),
	m_number_of_neighbors(other.m_number_of_neighbors),
	m_range(other.m_range),
	m_query_type(other.m_query_type)
    {
    }

    template <class GetDistance, class GetPoint, class IndexParams, class SearchParams>
    T_ANN_FLANN_wrapper<GetDistance, GetPoint, IndexParams, SearchParams>::
    ~T_ANN_FLANN_wrapper(void)
    {
      this->clear();
      if(this->m_internal_distance)
	delete this->m_distance;
      if(this->m_internal_get_point)
	delete this->m_get_point;
    }

    template <class GetDistance, class GetPoint, class IndexParams, class SearchParams>
    const typename GetDistance::Point&
    T_ANN_FLANN_wrapper<GetDistance, GetPoint, IndexParams, SearchParams>::
    get_point(unsigned i)const
    {
      return this->m_database[i];
    }

    template <class GetDistance, class GetPoint, class IndexParams, class SearchParams>
    typename GetDistance::FT
    T_ANN_FLANN_wrapper<GetDistance, GetPoint, IndexParams, SearchParams>::
    get_distance(const Point& p, const Point& q)const
    {
      return (*this->m_distance)(p, q);
    }

    template <class GetDistance, class GetPoint, class IndexParams, class SearchParams>
    void
    T_ANN_FLANN_wrapper<GetDistance, GetPoint, IndexParams, SearchParams>::
    set_query_type(ANN_query_type query_type)
    {
      this->m_query_type = query_type;
    }

    template <class GetDistance, class GetPoint, class IndexParams, class SearchParams>
    void
    T_ANN_FLANN_wrapper<GetDistance, GetPoint, IndexParams, SearchParams>::
    set_number_of_neighbors(unsigned k)
    {
      this->m_number_of_neighbors = k;
    }

    template <class GetDistance, class GetPoint, class IndexParams, class SearchParams>
    void
    T_ANN_FLANN_wrapper<GetDistance, GetPoint, IndexParams, SearchParams>::
    set_range(const FT& range)
    {
      this->m_range = range;
    }

    template <class GetDistance, class GetPoint, class IndexParams, class SearchParams>
    void
    T_ANN_FLANN_wrapper<GetDistance, GetPoint, IndexParams, SearchParams>::
    reset(void)
    {
      this->m_flann_index->buildIndex();
    }

    template <class GetDistance, class GetPoint, class IndexParams, class SearchParams>
    void
    T_ANN_FLANN_wrapper<GetDistance, GetPoint, IndexParams, SearchParams>::
    clear(void)
    {
      if(this->m_flann_index != NULL)
	delete this->m_flann_index;
      this->m_flann_index = NULL;
      this->m_database.clear();
    }

    template <class GetDistance, class GetPoint, class IndexParams, class SearchParams>
    void
    T_ANN_FLANN_wrapper<GetDistance, GetPoint, IndexParams, SearchParams>::
    insert(const Point& p)
    {
      this->m_database.push_back(p);
  
      flann::Matrix<FT> M = (*this->m_get_point)(p);
      if(this->m_flann_index == NULL)
	{
	  this->m_flann_index = new flann_index_type(M, this->m_index_params, *this->m_distance);
	  this->m_flann_index->buildIndex();
	}
      else
	this->m_flann_index->addPoints(M);
    }

    template <class GetDistance, class GetPoint, class IndexParams, class SearchParams>
    template <class InputIterator>
    void
    T_ANN_FLANN_wrapper<GetDistance, GetPoint, IndexParams, SearchParams>::
    insert(InputIterator begin, InputIterator end)
    {
      for(InputIterator it = begin; it != end; it++)
	this->m_database.push_back(*it);
  
      flann::Matrix<FT> M = (*this->m_get_point)(begin, end);
      if(this->m_flann_index == NULL)
	{
	  this->m_flann_index = new flann_index_type(M, this->m_index_params, *this->m_distance);
	  this->m_flann_index->buildIndex();
	}
      else
	this->m_flann_index->addPoints(M);
    }

    template <class GetDistance, class GetPoint, class IndexParams, class SearchParams>
    int
    T_ANN_FLANN_wrapper<GetDistance, GetPoint, IndexParams, SearchParams>::
    get_nearest_neighbor(const Point& p, bool self_allowed)const
    {
      if(this->m_database.empty())
	return -1;

      flann::Matrix<FT> query = (*this->m_get_point)(p);
      std::vector<std::vector<int> > results;
      std::vector<std::vector<FT> > distances;
      this->m_flann_index->knnSearch(query, results, distances, 1, this->m_search_params);
      if(!self_allowed && distances[p][results[0][0]] == 0)
	{
	  this->m_flann_index->knnSearch(query, results, distances, 2, this->m_search_params);     
	  return results[0][1];
	}
      else
	return results[0][0];
    }

    template <class GetDistance, class GetPoint, class IndexParams, class SearchParams>
    const typename GetDistance::Point&
    T_ANN_FLANN_wrapper<GetDistance, GetPoint, IndexParams, SearchParams>::
    operator()(const Point& p, bool self_allowed)const
    {
      int nn = this->get_nearest_neighbor(p, self_allowed);
      if(nn < 0)
	return p;
      else
	return this->m_database[nn];
    }

    template <class GetDistance, class GetPoint, class IndexParams, class SearchParams>
    template <class OutputIterator>
    OutputIterator
    T_ANN_FLANN_wrapper<GetDistance, GetPoint, IndexParams, SearchParams>::
    operator()(const Point& p, bool self_allowed, OutputIterator out)const
    {
      flann::Matrix<FT> query = (*this->m_get_point)(p);
      std::vector<std::vector<int> > results;
      std::vector<std::vector<FT> > distances;
      unsigned n = 0;
      switch(this->m_query_type)
	{
	case ANN_BY_K    : n = this->m_flann_index->knnSearch(query, results, distances, this->m_number_of_neighbors + self_allowed ? 0 : 1, this->m_search_params);break;
	case ANN_BY_RANGE: n = this->m_flann_index->radiusSearch(query, results, distances, this->m_range, this->m_search_params);break;
	default          : assert(false);
	}

      for(unsigned i = 0; i < n; i++)
	{
	  if(!self_allowed && distances[p][results[0][i]] == 0)
	    continue;
	  *out = this->m_database[results[0][i]];
	  out++;
	}
      return out;
    }

  }//end namespace CADS

}//end namespace SBL

#endif
