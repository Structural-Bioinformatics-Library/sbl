//#include "ABS-core/CADS/Neareast_neighbour_graph.h"
#include "ABS-core/CADS/Nearest_neighbour_query_on_grid.hpp"
#include <CGAL/Cartesian_d.h>
#include "ABS-models/Grid_point.hpp"

typedef CGAL::Cartesian_d<double>       Kernel_d;   

typedef Kernel_d::Squared_distance_d    Squared_distance_d;    
typedef T_Grid_point<Kernel_d>          Grid_point_d;    


int main(){

          
  std::vector<Grid_point_d*> samples;

  T_Nearest_neighbour_query_on_grid<Grid_point_d,Squared_distance_d> query_grid(samples.begin(),samples.end(), Squared_distance_d());
  
  std::vector<std::pair<int, Kernel_d::FT> >  indices;

  query_grid(0,1,std::back_inserter(indices));

  return 0;
}
