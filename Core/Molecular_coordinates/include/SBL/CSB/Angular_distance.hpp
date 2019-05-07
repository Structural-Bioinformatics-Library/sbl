  template<Point_type>   class T_angular_distance_metric;
    /**
     \sbl_add_package_main_class{Molecular_coordinates, T_angular_distance_metric,
     Computes distance in angular space.,

     \details Computes distance in angular space.

     \tparam Point_cloud coordinates.
     }
    */
  template<Point_type>
  class T_angular_distance_metric
  {
      typedef double     FT;
      typedef Point_type Point;
      FT operator()(const Point& p, const Point& q)const
      {
        FT dist=0;
        FT cnt;
        for(unsigned i=0;i<Point.size();i++)
        {
            dist+=(p[i]-q[i])(p[i]-q[i]);
            cnt+=1;
        }
        return dist/cnt;
      }
  };
