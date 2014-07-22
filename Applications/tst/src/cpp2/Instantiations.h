#ifndef INSTANTIATIONS_H_
#define INSTANTIATIONS_H_



// Points in d-dimenions, and point cloud
//i===============================================================================

#include<CGAL/Cartesian_d.h>

typedef CGAL::Cartesian_d<double>                    Kernel_d;


//#include <CGAL/Gmpq.h>
//typedef  CGAL::Cartesian_d<CGAL::Gmpq>           Kernel_d;




// Selected geometric types
//typedef Kernel_d::FT                 FT;
//typedef Kernel_d::Point_d            Point_d;
//typedef Kernel_d::Vector_d           Vector_d; 


#include "Point_cloud.h"
typedef T_point_cloud<Kernel_d>        Point_cloud;
typedef T_point_cloud_slice<Point_cloud>  Point_cloud_slice;




//#include "mpreal.h"
//using mpfr::mpreal; 

#include "LogWeightProb.h"
    


#endif
