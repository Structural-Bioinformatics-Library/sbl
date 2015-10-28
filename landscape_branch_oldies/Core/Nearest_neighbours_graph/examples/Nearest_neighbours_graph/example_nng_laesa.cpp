//#include "ABS-core/CADS/Neareast_neighbour_graph.h"
#include "ABS-core/CADS/Nearest_neighbour_query_with_LAESA.hpp"
#include <CGAL/Cartesian_d.h>
 
typedef CGAL::Cartesian_d<double>       Kernel_d;    
typedef Kernel_d::Point_d               Point_d;   

typedef Kernel_d::Squared_distance_d    Squared_distance_d;    

int main(){

          
  std::vector<Point_d*> samples;

  
  T_K_nearest_neighbour_query_with_LAESA<Point_d,Squared_distance_d> query_laesa(samples.begin(),samples.end());
  
  std::vector<std::pair<int,double> >  indices;

  query_laesa(0,1,std::back_inserter(indices));

  return 0;
}
