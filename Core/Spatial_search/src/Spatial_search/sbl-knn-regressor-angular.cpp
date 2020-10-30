#include <SBL/Modules/knn_regressor.hpp>
#include <CGAL/Cartesian_d.h>
typedef CGAL::Cartesian_d<double>                                     K;
typedef K::Point_d                                     Point_type;
class Distance
{
public:
  typedef double     FT;
  typedef Point_type Point;

  FT operator()(const Point& p, const Point& q)const
  {
      FT dist=0;
      FT buffer=0;
      for(int i=0;i<p.dimension();i++)
      {

          buffer=p[i] > q[i] ? p[i] - q[i] : q[i] - p[i];
          while(buffer>M_PI)
            buffer+=-M_PI;
          buffer=buffer*buffer;
          dist+=buffer;
          buffer=0;
      }
      return std::sqrt(dist);
    ;
  }
};

int main( int argc, char **argv ){
    T_knn_regressor<Point_type,Distance,double>(argc,argv);
    return 0;
};
