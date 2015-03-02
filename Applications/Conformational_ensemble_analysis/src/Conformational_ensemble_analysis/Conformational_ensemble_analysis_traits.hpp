#ifndef _CONFORMATIONAL_ENSEMBLE_ANALYSIS_TRAITS_HPP_
#define _CONFORMATIONAL_ENSEMBLE_ANALYSIS_TRAITS_HPP_

#include <SBL/Models/Sample_as_point_d.hpp>

#include <SBL/CADS/NN_naive.hpp>
#include <SBL/CADS/ANN_metric_space_proximity_tree.hpp>
#include <SBL/CADS/ANN_meta.hpp>

//List of classes
template <class Kernel, class DistanceFunction, template <class GraphType> class TDensityFunction>
class T_Conformational_ensemble_analysis_traits;

template <class Kernel, class DistanceFunction, template <class GraphType> class TDensityFunction>
class T_Conformational_ensemble_analysis_traits
{
public:

  typedef SBL::Models::T_Sample_as_point_d<typename Kernel::FT>               Conformation;

  class Distance : public DistanceFunction
  {
  public:
    typedef Conformation Point;
    typename DistanceFunction::FT operator()(const Point& p, const Point& q)
    {
      return DistanceFunction::operator()(p, q);
    }

  };//end class Distance

  typedef Distance                                                            Nearest_neighbors_distance;

  typedef boost::property<boost::edge_weight_t, typename Distance::FT>        Edge_property;

  typedef boost::adjacency_list<boost::vecS, boost::vecS, boost::undirectedS, 
				Conformation, Edge_property>                  Nearest_neighbors_graph;

  //  template <class DistanceType>
  //class Nearest_neighbors_query : public SBL::CADS::T_NN_naive<DistanceType>
  // {
  //public:
  //  inline Nearest_neighbors_query(DistanceType& dist) : SBL::CADS::T_NN_naive<DistanceType>(dist){}
    //  };//end class Nearest_neighbors_query     

  template <class DistanceType>
  class Nearest_neighbors_query : public SBL::CADS::T_ANN_meta<SBL::CADS::T_ANN_metric_space_proximity_tree<DistanceType> >
  {
  public:
    inline Nearest_neighbors_query(DistanceType& dist) : SBL::CADS::T_ANN_meta<SBL::CADS::T_ANN_metric_space_proximity_tree<DistanceType> >(dist){}
  };//end class Nearest_neighbors_query 

  class Distance_graph_function
  {
  public:
    typedef typename Kernel::FT FT;
    typedef typename boost::graph_traits<Nearest_neighbors_graph>::vertex_descriptor Point;
  private:
    const Nearest_neighbors_graph* m_graph;
  public:
    inline Distance_graph_function(const Nearest_neighbors_graph* graph = NULL)
      : m_graph(graph)
    {
      assert(graph != NULL);
    }
    inline FT operator()(const Point& u, const Point& v)const
    {
      return Nearest_neighbors_distance()((*this->m_graph)[u], (*this->m_graph)[v]);
    } 
  };

  typedef TDensityFunction<Nearest_neighbors_graph>                           Morse_function;

  //Required by sampling diversity: representation of an atom of the conformation
  typedef typename CGAL::Cartesian<typename Kernel::FT>::Point_3              Point_3;

  typedef typename Kernel::FT                                                 FT;


};//end Conformational_ensemble_analysis_traits

#endif
