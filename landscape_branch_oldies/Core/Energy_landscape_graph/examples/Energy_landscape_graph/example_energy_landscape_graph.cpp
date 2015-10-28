#include "ABS-core/CADS/Nearest_neighbour_query_on_grid.hpp"

#include "ABS-core/GT/Energy_landscape_graph.hpp"
#include "ABS-core/CADS/Nearest_neighbours_graph.hpp"

#include <CGAL/Cartesian_d.h>
#include "ABS-models/Grid_point.hpp"

typedef CGAL::Cartesian_d<double>       Kernel_d;   

typedef Kernel_d::Squared_distance_d    Squared_distance_d;    
typedef T_Grid_point<Kernel_d>          Grid_point_d;    
typedef T_Nearest_neighbour_query_on_grid<Grid_point_d,Squared_distance_d>   NNG_query;
typedef T_ELSample<Grid_point_d>       EL_sample;
typedef T_NN_graph_traits<EL_sample, Squared_distance_d>   NNG_traits;     


int main(){

          
  std::vector<Grid_point_d*> samples;

  NNG_query query_grid(samples.begin(),samples.end(), Squared_distance_d());
  
  T_Nearest_neighbour_graph<NNG_traits>  nng_machine;
 
  std::vector<std::pair<int, Kernel_d::FT> >  indices;

  query_grid(0,1,std::back_inserter(indices));
  nng_machine.create_NNG<NNG_query>();

  return 0;
}
