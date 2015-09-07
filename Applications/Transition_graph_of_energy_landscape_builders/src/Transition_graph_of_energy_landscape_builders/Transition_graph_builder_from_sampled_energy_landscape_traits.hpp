#include <SBL/Models/Elevated_sample.hpp>

#include <SBL/CADS/ANN_metric_space_proximity_tree.hpp>
#include <SBL/CADS/ANN_meta.hpp>

#include <SBL/CSB/Transition_graph_traits_compressed.hpp>

#include <SBL/Models/Sample_manipulators.hpp>
#include <CGAL/Cartesian.h>

#include <SBL/IO/Index_wrapper.hpp>

template <class Kernel, class DistanceFunction, template <class GraphType> class TDensityFunction>
class T_Transition_graph_builder_from_sampled_energy_landscape_traits
{ 
public:

  typedef SBL::Models::T_Sample_as_point_d<typename Kernel::FT>   Sample;

  typedef SBL::Models::T_Elevated_sample<Sample>                  EL_sample;

  typedef Sample                                                  Sample_rep;

  typedef EL_sample                                               EL_sample_rep;

  class Distance : public DistanceFunction
  {
  public:
    typedef EL_sample_rep Point;
    typename Kernel::FT operator()(const Point& p, const Point& q)
    {
      return DistanceFunction::operator()(SBL::Models::get_sample(p), SBL::Models::get_sample(q));
    }

  };//end class Distance
  
  typedef Distance                                                            Nearest_neighbors_distance;
  
  typedef boost::property<boost::edge_weight_t, typename Kernel::FT>          Edge_property;
  
  typedef boost::adjacency_list<boost::vecS, boost::vecS, boost::undirectedS, 
				EL_sample_rep, Edge_property>                 Nearest_neighbors_graph;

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
    typedef typename boost::graph_traits<Nearest_neighbors_graph>::vertex_descriptor Vertex;
    typedef SBL::IO::T_Index_wrapper<Vertex>                                         Point;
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
      return Nearest_neighbors_distance()((*this->m_graph)[u.index()], (*this->m_graph)[v.index()]);
    } 
  };

  typedef TDensityFunction<Nearest_neighbors_graph>                           Morse_function;

  //Required by sampling diversity: representation of an atom of the conformation
  typedef typename CGAL::Cartesian<typename Kernel::FT>::Point_3              Point_3;

  typedef typename Kernel::FT                                                 FT;

  typedef SBL::CSB::T_Transition_graph_traits_compressed
  <EL_sample_rep, typename Kernel::FT, boost::vecS>                           Transition_graph_traits;
  typedef typename Transition_graph_traits::Graph                             Transition_graph;

};//end class T_Transition_graph_builder_from_sampled_energy_landscape_traits

// std::ostream& operator<<(std::ostream& out, const EL_sample_rep& p)
// {
//   out << p.first << " " << p.second;
//   return out;
// }

void operator>>(std::istream& in, std::pair<unsigned, unsigned>& p)
{
  in >> p.first;
  in >> p.second;
}
