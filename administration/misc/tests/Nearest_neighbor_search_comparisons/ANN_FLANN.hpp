#ifndef _ANN_FLANN_HPP_
#define _ANN_FLANN_HPP_

#include <flann/flann.hpp>

//List of classes
template <class Distance, class IndexParams, class SearchParams>
class T_ANN_FLANN;

template <class Distance, 
	  class IndexParams = flann::AutotunedIndexParams,
	  class SearchParams = flann::SearchParams>
class T_ANN_FLANN
{

public:

  typedef T_ANN_FLANN<Distance, IndexParams, SearchParams>     Self;

  typedef typename Distance::FT            FT;

  typedef typename Distance::Point         Point;

  typedef flann::Index<Distance>           flann_index_type;

  enum ANN_query_type
    {
      ANN_BY_K,
      ANN_BY_RANGE
    };

private:

  std::vector<Point>    m_database;

  IndexParams           m_index_params;

  SearchParams          m_search_params;

  flann_index_type*     m_flann_index;

  ANN_query_type        m_query_type;

  unsigned              m_number_of_neighbors;

  FT                    m_range;
  
public:

  inline T_ANN_FLANN(unsigned k = 1, 
		     const IndexParams& index_params = IndexParams(),
		     const SearchParams& search_params = SearchParams());

  inline ~T_ANN_FLANN(void);

  inline void set_query_type(ANN_query_type query_type);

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

  inline void get_matrix_from_point(const Point& p, flann::Matrix<FT>& M)const;

  template<class InputIterator>
  inline void get_matrix_from_points(InputIterator begin, InputIterator end, flann::Matrix<FT>& M)const;

};//end class T_ANN_FLANN

//Implementation

template <class Distance, class IndexParams, class SearchParams>
T_ANN_FLANN<Distance, IndexParams, SearchParams>::
T_ANN_FLANN(unsigned k, 
	    const IndexParams& index_params,
	    const SearchParams& search_params)
  : m_index_params(),
    m_search_params(),
    m_flann_index(NULL),
    m_number_of_neighbors(k),
    m_range(1),
    m_query_type(ANN_BY_K)
{
}

template <class Distance, class IndexParams, class SearchParams>
T_ANN_FLANN<Distance, IndexParams, SearchParams>::
~T_ANN_FLANN(void)
{
  this->clear();
}

template <class Distance, class IndexParams, class SearchParams>
void
T_ANN_FLANN<Distance, IndexParams, SearchParams>::
set_query_type(ANN_query_type query_type)
{
  this->m_query_type = query_type;
}

template <class Distance, class IndexParams, class SearchParams>
void
T_ANN_FLANN<Distance, IndexParams, SearchParams>::
set_number_of_neighbors(unsigned k)
{
  this->m_number_of_neighbors = k;
}

template <class Distance, class IndexParams, class SearchParams>
void
T_ANN_FLANN<Distance, IndexParams, SearchParams>::
set_range(const FT& range)
{
  this->m_range = range;
}

template <class Distance, class IndexParams, class SearchParams>
void
T_ANN_FLANN<Distance, IndexParams, SearchParams>::
reset(void)
{
}

template <class Distance, class IndexParams, class SearchParams>
void
T_ANN_FLANN<Distance, IndexParams, SearchParams>::
clear(void)
{
  if(this->m_flann_index != NULL)
    delete this->m_flann_index;
  this->m_flann_index = NULL;
  this->m_database.clear();
}

template <class Distance, class IndexParams, class SearchParams>
void
T_ANN_FLANN<Distance, IndexParams, SearchParams>::
insert(const Point& p)
{
  this->m_database.push_back(p);
  
  flann::Matrix<FT> M(new FT[p.dimension()], 1, p.dimension());
  this->get_matrix_from_point(p, M);
  if(this->m_flann_index == NULL)
    {
      this->m_flann_index = new flann_index_type(M, this->m_index_params);
      this->m_flann_index->buildIndex();
    }
  else
    this->m_flann_index->addPoints(M);
}

template <class Distance, class IndexParams, class SearchParams>
template <class InputIterator>
void
T_ANN_FLANN<Distance, IndexParams, SearchParams>::
insert(InputIterator begin, InputIterator end)
{
  for(InputIterator it = begin; it != end; it++)
    this->m_database.push_back(*it);
  
  flann::Matrix<FT> M(new FT[std::distance(begin, end)*begin->dimension()], std::distance(begin, end), begin->dimension());
  this->get_matrix_from_points(begin, end, M);
  if(this->m_flann_index == NULL)
    {
      this->m_flann_index = new flann_index_type(M, this->m_index_params);
      this->m_flann_index->buildIndex();
    }
  else
    this->m_flann_index->addPoints(M);
}

template <class Distance, class IndexParams, class SearchParams>
const typename Distance::Point&
T_ANN_FLANN<Distance, IndexParams, SearchParams>::
operator()(const Point& p)const
{
  if(this->m_database.empty())
    return p;

  FT* query_tab = new FT[p.dimension()];
  flann::Matrix<FT> query(query_tab, 1, p.dimension());
  this->get_matrix_from_point(p, query);
  std::vector<std::vector<int> > results;
  std::vector<std::vector<FT> > distances;
  // this->m_flann_index->buildIndex();
  this->m_flann_index->knnSearch(query, results, distances, 1, this->m_search_params);
  delete query_tab;
  return this->m_database[results[0][0]];
}

template <class Distance, class IndexParams, class SearchParams>
template <class OutputIterator>
OutputIterator
T_ANN_FLANN<Distance, IndexParams, SearchParams>::
operator()(const Point& p, OutputIterator out)const
{
  FT* query_tab = new FT[p.dimension()];
  flann::Matrix<FT> query(query_tab, 1, p.dimension());
  this->get_matrix_from_point(p, query);
  std::vector<std::vector<int> > results;
  std::vector<std::vector<FT> > distances;
  unsigned n;
  switch(this->m_query_type)
    {
    case ANN_BY_K    : n = this->m_flann_index->knnSearch(query, results, distances, 1, this->m_search_params);
    case ANN_BY_RANGE: n = this->m_flann_index->radiusSearch(query, results, distances, 1, this->m_search_params);
    default          : assert(false);
    }

  for(unsigned i = 0; i < n; i++)
    {
      *out = this->m_database[results[i][0]];
      out++;
    }
  delete query_tab;
  return out;
}

template <class Distance, class IndexParams, class SearchParams>
void
T_ANN_FLANN<Distance, IndexParams, SearchParams>::
get_matrix_from_point(const Point& p, flann::Matrix<FT>& M)const
{
  for(unsigned i = 0; i < p.dimension(); i++)
    M[0][i] = p[i];
}

template <class Distance, class IndexParams, class SearchParams>
template <class InputIterator>
void
T_ANN_FLANN<Distance, IndexParams, SearchParams>::
get_matrix_from_points(InputIterator begin, InputIterator end, flann::Matrix<FT>& M)const
{
  unsigned i = 0;
  for(InputIterator it = begin; it != end; it++, i++)
    for(unsigned j = 0; j < (*it).dimension(); j++)
      M[i][j] = (*it)[j];
}



#endif
