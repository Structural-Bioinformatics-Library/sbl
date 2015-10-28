#ifndef _NEAREST_NEIGHBOUR_QUERY_ON_GRID_HPP_
#define _NEAREST_NEIGHBOUR_QUERY_ON_GRID_HPP_

#include <iostream>
#include <fstream>

#include <cstdlib>
#include <vector>

#include <complex>
#include <map>
#include <set>
#include <list>
#include <assert.h>
#include <algorithm>
#include <iterator>


template <class GridPointType,class DistanceFunction>
class T_Nearest_neighbour_query_on_grid{

public:

  typedef GridPointType                                                Grid_point_type;

  typedef DistanceFunction                                             Distance_function;

private:
  
  typedef std::vector<Grid_point_type*>                                Grid_point_ptr_vector;

  typedef typename Grid_point_type::Grid_position                      Grid_position;

  typedef int                                                          Index_type;
  
  struct Is_lower_grid_position;

  //typedef std::map<const Grid_position*, Index_type, 
  //		   Is_lower_grid_position>                             Grid_pos_to_index;
  typedef std::map<const Grid_position, Index_type>
		   Grid_pos_to_index;
  typedef typename Grid_pos_to_index::const_iterator                   Grid_pos_to_index_const_iterator;


private:
  //!\param m_cont the container of grid points on which the database is constructed

  Grid_point_ptr_vector    m_cont;

  //!\param m_pos2index mapping a grid position to the index of the grid point

  Grid_pos_to_index        m_pos2index;

  //!\param m_distance the distance function

  const Distance_function* m_distance;

  //!\param m_dim_d the dimensinality of the considered metric space

  unsigned                 m_dim_d;

public:
  T_Nearest_neighbour_query_on_grid(void): m_distance(NULL){};

  template <class InputIterator>
  void init(InputIterator begin, InputIterator end, const Distance_function& dist);

  ~T_Nearest_neighbour_query_on_grid(void){};
  
private:

  
  //!recursive calls
  template<class OutputIterator>
  OutputIterator collect_neighbouring_grid_pos(Index_type index_ref, 
                                               Index_type index_u,
                                               Grid_position& pos_u, 
                                               std::list<unsigned>& unvisited_dimensions, 
                                               OutputIterator out)const;

  //!recursive calls
  template<class OutputIterator>
  OutputIterator collect_neighbouring_grid_pos(Index_type index_ref, 
                                               Index_type index_u,
                                               Grid_position& pos_u, 
                                               std::set<unsigned>& unvisited_dimensions, 
                                               OutputIterator out)const;


  void collect_neighbouring_grid_pos(Grid_position& pos_u, 
				     std::set<Grid_position>& neighbours,
				     std::set<unsigned>& visited_dimensions)const;

  void set_distance(const Distance_function& distance)
    {
      m_distance = &distance;
    }
  

public:

  //! \param i num of the grid point in the vector
  //! \param k unused parameter since it is automatically deduced from the dimension.
  //!\tparam OutputIterator represents a pointer to a pair neighbour, distance to neighbour
  template<class OutputIterator>
  OutputIterator operator()(Index_type index_u, OutputIterator out)const;

};

//Implementation

template <class GridPointType,class DistanceFunction>
struct T_Nearest_neighbour_query_on_grid<GridPointType, DistanceFunction>::
Is_lower_grid_position
{
  bool operator()(const Grid_position* p_1, const Grid_position* p_2)const
  {
    return std::lexicographical_compare(p_1->begin(), p_1->end(), p_2->begin(), p_2->end());
  }
};

template <class GridPointType,class DistanceFunction>
template <class InputIterator>
void T_Nearest_neighbour_query_on_grid<GridPointType, DistanceFunction>::
init(InputIterator begin, InputIterator end, const Distance_function& dist)
{
  for(InputIterator it = begin; it != end; it++)
    m_cont.push_back(*it);
  set_distance(dist);
  m_dim_d = (begin != end) ? (*begin)->dimension() : 0;

  assert(begin != end);
  for (Index_type i = 0; i < this->m_cont.size(); i++)
    {
      Grid_position pos = (this->m_cont)[i]->get_grid_pos();
    
      // for(unsigned j = 0; j < this->m_dim_d; j++)
      // 	pos->push_back((*(this->m_cont)[i])[j]);
      this->m_pos2index.insert(std::make_pair(pos, i));
    }

}

template <class GridPointType,class DistanceFunction>
void T_Nearest_neighbour_query_on_grid<GridPointType, DistanceFunction>::
collect_neighbouring_grid_pos(Grid_position& pos_u, std::set<Grid_position>& neighbours, std::set<unsigned>& visited_dimensions)const{

    if (visited_dimensions.size() < m_dim_d){
      for(unsigned i = 0; i < m_dim_d ;i++){
	if(visited_dimensions.find(i) != visited_dimensions.end()) continue;
	visited_dimensions.insert(i);

        Grid_position pos_v1;
  	pos_v1 = pos_u;
  	pos_v1[i]++;
  	neighbours.insert(pos_v1);

	collect_neighbouring_grid_pos(pos_v1,neighbours, 
				      visited_dimensions);
  	pos_v1[i]--;pos_v1[i]--;
	collect_neighbouring_grid_pos(pos_v1,neighbours, 
				      visited_dimensions);
	visited_dimensions.erase(i);
      }
    }
  }

template <class GridPointType,class DistanceFunction>
template<class OutputIterator>
OutputIterator T_Nearest_neighbour_query_on_grid<GridPointType, DistanceFunction>::
collect_neighbouring_grid_pos(Index_type index_ref, Index_type index_u, 
                              Grid_position& pos_u,
                              std::set<unsigned>& unvisited_dimensions,
                              OutputIterator out)const{
  // std::cout<<"Collecting neighbours of "<<index_ref<<std::endl;  
  if(index_ref != index_u)
    {
      *out = std::make_pair(index_u, 
                            (*m_distance)
                            (*this->m_cont[index_ref],
			     *this->m_cont[index_u]));
      out++;
    }

   if (unvisited_dimensions.size() < m_dim_d){
      for(unsigned i = 0; i < m_dim_d ;i++){

	if(unvisited_dimensions.find(i) != unvisited_dimensions.end()) continue;
	unvisited_dimensions.insert(i);

  	Grid_position pos_v1;
  	pos_v1=pos_u;
  	pos_v1[i]++;

	Grid_pos_to_index_const_iterator jt = m_pos2index.find(pos_v1);
        if(jt == m_pos2index.end()) continue;
	out = collect_neighbouring_grid_pos(index_ref, (*jt).second, pos_v1, unvisited_dimensions, out);
  	pos_v1[i]  -= 2;
	jt = m_pos2index.find(pos_v1);
	if(jt == m_pos2index.end()) continue;
	out = collect_neighbouring_grid_pos(index_ref, (*jt).second, pos_v1, unvisited_dimensions, out);
	unvisited_dimensions.erase(i);
      }
    }

  return out;
}

template <class GridPointType,class DistanceFunction>
template<class OutputIterator>
OutputIterator T_Nearest_neighbour_query_on_grid<GridPointType, DistanceFunction>::
operator()(Index_type index_u, OutputIterator out)const{
  assert(index_u < this->m_cont.size());
    Grid_position pos_u;
    //for(unsigned i = 0; i < this->m_dim_d; i++)
    pos_u = (*this->m_cont[index_u]).get_grid_pos();

    //std::cout<<"Grid_pos of sample : "<<index_u<<" ";
    // copy(pos_u.begin(), pos_u.end(), std::ostream_iterator<unsigned>(std::cout, " "));
    //  std::cout<<std::endl;
    std::set<unsigned> visited_dimensions;

    std::set<Grid_position> neighbours;


    collect_neighbouring_grid_pos(pos_u, neighbours, visited_dimensions);

    typename std::set<Grid_position>::const_iterator it = neighbours.begin();

    for(;it != neighbours.end(); it++){
      Grid_position pos = *it;
      Grid_pos_to_index_const_iterator jt = m_pos2index.find(pos);

      if (jt == m_pos2index.end()) continue;
      Index_type index_v = jt->second;
      // copy(pos.begin(), pos.end(), std::ostream_iterator<unsigned>(std::cout, " "));
      //std::cout<<std::endl;
      *out = std::make_pair(index_v, (*m_distance)(*this->m_cont[index_u], *this->m_cont[index_v]));
      out++;
    }
    return out;
   
    
}

#endif
