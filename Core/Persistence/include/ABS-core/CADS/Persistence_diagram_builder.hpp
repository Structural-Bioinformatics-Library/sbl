#ifndef _PERSISTANCE_DIAGRAM_BUILDER_HPP_
#define _PERSISTANCE_DIAGRAM_BUILDER_HPP_

#include <map>

#include "boost/tuple/tuple.hpp"

#include <ABS-core/CADS/Union_find.hpp>

//List of classes
template <class DataType> class T_Persistance_diagram_builder;

template <class _DataType>
class T_Persistance_diagram_builder
{

  //Public Types

public:

  typedef _DataType                                 DataType;

  typedef T_Persistance_diagram_builder<DataType>  Self;

  typedef CADS::T_Union_find_contains<DataType>    Union_find;

  typedef typename Union_find::Vertex              Vertex;

  typedef std::map<DataType, Vertex*>              Data_to_vertex_map;

  typedef typename Data_to_vertex_map::iterator    Data_to_vertex_map_iterator;

  typedef typename Union_find::
  Independent_set_iterator                     Independent_set_iterator;

  //Attributes

private:

  Union_find         m_union_find;

  Data_to_vertex_map m_nn_to_uf_vertices;

  //Constructors

public:

  T_Persistance_diagram_builder(void);

  //Functors

public:

  template <class DataTriple, class OutputIterator, class GetWeight>
  OutputIterator operator()(const DataTriple& triple, 
			    OutputIterator out, const GetWeight& get_weight);

  template <class InputIterator, class OutputIterator, class GetWeight>
  OutputIterator operator()(InputIterator begin, InputIterator end, 
			    OutputIterator out, const GetWeight& get_weight);

  //Methods

private:

  Vertex* find_vertex(const DataType& data);

  template <class GetWeight>
  double get_min_weight_of_connected_component(Vertex* u, const GetWeight& get_weight);

};

//Implementation

template <class DataType> 
T_Persistance_diagram_builder<DataType>::T_Persistance_diagram_builder(void)
  : m_union_find(),
    m_nn_to_uf_vertices()
{
}

template <class DataType> 
template <class DataTriple, class OutputIterator, class GetWeight>
OutputIterator
T_Persistance_diagram_builder<DataType>::
operator()(const DataTriple& triple, OutputIterator out, const GetWeight& get_weight)
{
  Vertex* u = this->find_vertex(boost::get<0>(triple));
  Vertex* v = this->find_vertex(boost::get<2>(triple));
  assert(u != v);
  
  if(this->m_union_find.find_set(u) == this->m_union_find.find_set(v))
    return out;
  
  double min_u = this->get_min_weight_of_connected_component(u, get_weight);
  double min_v = this->get_min_weight_of_connected_component(v, get_weight);
  
  Vertex* max_weighted_vertex;
  if(min_u > min_v) 
    max_weighted_vertex = u;
  else
    if(min_v > min_u) 
      max_weighted_vertex = v;
    else
      max_weighted_vertex = (v < u) ? u : v;

  *out = std::make_pair(get_weight(boost::get<1>(triple)),
			get_weight(max_weighted_vertex->data()));
  out++;
  
  this->m_union_find.union_sets(u, v);
  
  return out;
}

template <class DataType> 
template <class InputIterator, class OutputIterator, class GetWeight>
OutputIterator
T_Persistance_diagram_builder<DataType>::
operator()(InputIterator begin, InputIterator end,
	   OutputIterator out, const GetWeight& get_weight)
{
  for(InputIterator it = begin; it != end; it++)
    out = (*this)(*it, out, get_weight);

  return out;
}

template <class DataType> 
typename T_Persistance_diagram_builder<DataType>::Vertex*
T_Persistance_diagram_builder<DataType>::
find_vertex(const DataType& data)
{
  Vertex* u = NULL;
  Data_to_vertex_map_iterator find_u = this->m_nn_to_uf_vertices.find(data);
  if(find_u == this->m_nn_to_uf_vertices.end())
    {
      u = this->m_union_find.make_set(data);
      this->m_nn_to_uf_vertices.insert(std::make_pair(data, u));
    }
  else
    u = (*find_u).second;

  return u;
}

template <class DataType> 
template <class GetWeight> 
double
T_Persistance_diagram_builder<DataType>::
get_min_weight_of_connected_component(Vertex* u, const GetWeight& get_weight)
{
  double min_weight = 0;
  for(Independent_set_iterator it = this->m_union_find.independent_set_begin(this->m_union_find.find_set(u));
      it != this->m_union_find.independent_set_end(this->m_union_find.find_set(u)); it++)

    if(it == this->m_union_find.independent_set_begin(this->m_union_find.find_set(u)) ||
       get_weight((*it)->data()) < min_weight)
      min_weight = get_weight((*it)->data());

  return min_weight;
}

#endif

