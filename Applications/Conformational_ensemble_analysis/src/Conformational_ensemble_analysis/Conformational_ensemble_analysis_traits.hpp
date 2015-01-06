#ifndef _CONFORMATIONAL_ENSEMBLE_ANALYSIS_TRAITS_HPP_
#define _CONFORMATIONAL_ENSEMBLE_ANALYSIS_TRAITS_HPP_

#include <SBL/Models/Elevated_sample.hpp>
#include <SBL/Models/Conformations_file_loader.hpp>

#include <SBL/CADS/ANN_metric_space_proximity_tree.hpp>
#include <SBL/CADS/ANN_meta.hpp>
#include <SBL/CSB/Least_RMSD_cartesian.hpp>
#include <SBL/CSB/External_distance.hpp>

#include "Conformational_ensemble_density_functions.hpp"
#include <SBL/GT/Morse_theory_based_watershed_transform.hpp>

#include "Conformational_ensemble_sampling_diversity_analysis_module.hpp"
#include <SBL/Modules/Nearest_neighbors_graph_builder_module.hpp>
#include "Conformational_ensemble_MST_module.hpp"
#include <SBL/Modules/Morse_theory_based_analyzer_module.hpp>
#include "Conformational_ensemble_reference_samples_module.hpp"

//List of classes
struct Conformational_ensemble_analysis_traits;
class Sampling_diversity_input;
class NNG_input;
class MST_input;
class Watershed_transform_input;
class Maxima_to_reference_input;

template <class Kernel, class DistanceFunction, template <class GraphType> class TDensityfunction>
class T_Conformational_ensemble_analysis_traits
{
public:

  typedef SBL::Models::T_Elevated_sample<Kernel>                              Conformation;

  typedef DistanceFunction                                                    Distance;

  typedef DistanceFunction                                                    Nearest_neighbors_distance;

  typedef boost::property<boost::edge_weight_t, typename DistanceBase::FT>    Edge_property;

  typedef boost::adjacency_list<boost::vecS, boost::vecS, boost::undirectedS, 
				Point_d, Edge_property>                       Nearest_neighbors_graph;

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
  typedef CGAL::Cartesian<typename Kernel::FT>::Point_3                       Point_3;

  // typedef SBL::CSB::T_Least_RMSD_cartesian<Conformation>                                                     Distance;

  template <class DistanceType>
  struct Nearest_neighbors_query : public SBL::CADS::T_ANN_meta<SBL::CADS::T_ANN_metric_space_proximity_tree<DistanceType> >
  {
    inline Nearest_neighbors_query(DistanceType& dist) : SBL::CADS::T_ANN_meta<SBL::CADS::T_ANN_metric_space_proximity_tree<DistanceType> >(dist){}
  };//end struct Nearest_neighbors_query 

};//end Conformational_ensemble_analysis_traits

  
    
// typedef T_Conformational_ensemble_density_function_from_neighbors<K>              Elevated_graph_function;
// typedef T_Conformational_ensemble_density_function_from_distance_to_neighbors<K>  Elevated_graph_function;
typedef T_Conformational_ensemble_density_function_from_inverse_distance_to_neighbors<K>  Elevated_graph_function;
// typedef T_Conformational_ensemble_density_function_from_gaussian<K>               Elevated_graph_function;

#endif
