//#include "ABS-core/CADS/Neareast_neighbour_graph.h"
#include "ABS-core/CADS/Nearest_neighbour_query_with_ANN.hpp"
#include <CGAL/Cartesian_d.h>

typedef CGAL::Cartesian_d<double>::Point_d   Point_d;    

int main(){

          
  std::vector<Point_d> samples;

  Nearest_neighbour_query_with_ANN query_ann(samples.begin(),samples.end(),0);
  
  std::vector<std::pair<int,double> >  indices;

  query_ann(0,1,std::back_inserter(indices));

  return 0;
}
