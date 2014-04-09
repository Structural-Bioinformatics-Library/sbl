#include "ABS-core/CADS/Nearest_neighbour_query_exact_naive.hpp"
#include <CGAL/Cartesian_d.h>
 
typedef CGAL::Cartesian_d<double>       Kernel_d;    
typedef Kernel_d::Point_d               Point_d;   

typedef Kernel_d::Squared_distance_d    Squared_distance_d;    

int main(){

          
  std::vector<Point_d*> samples;
  Squared_distance_d distance;
  
  T_Nearest_neighbour_query_exact_naive<Squared_distance_d> query_exact_naive(samples.begin(),samples.end(),distance );
  
  std::vector<std::pair<int,double> >  indices;

  query_exact_naive(0,1,std::back_inserter(indices));

  return 0;
}
