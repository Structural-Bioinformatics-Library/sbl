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


// Traits for the RPTree: see file RPTree.h
// The idea is to have one traits class for each version of the
// tree construction and statistic
//i===============================================================================
//#include "RPTree.h"
//#include "Splitters.h"
//#include "Representatives.h"
//#include "Pruning_criteria.h"
//#include "Codelength.h"


//typedef Codelength<Kernel_d> Codelength_functor;
//typedef T_Pruning_distance_to_flag_functor<Point_cloud_slice,Codelength_functor> Pruning_criterion;
//typedef T_Pruning_enc_ball_functor<Point_cloud_slice,Codelength_functor> Pruning_criterion;
//typedef T_Pruning_mut_info_functor<Point_cloud_slice> Pruning_criterion;


//typedef T_Pruning_seqcodelength_functor<Point_cloud_slice> Pruning_criterion;
//typedef T_NOPruning_functor<Point_cloud_slice> Pruning_criterion;


//#include "mpreal.h"
//using mpfr::mpreal; 

#include "LogWeightProb.h"
    

// A simple traits class
//ii-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=
///A traits class to define a standard RPTree as defined in Dasgupta and Freund 2009.
///not so clean: SplitType and Prunign_criterion should be instantiated with the same Point_cloud_slice that the one used here
template <class SplitType, class Pruning_criterion>
class RPTree_traits_level0{
public:
  // data handled
  typedef Point_cloud       Point_cloud_type;
  typedef Point_cloud_slice Point_cloud_slice_type;
  
  // the splitter to build the tree
  //typedef T_RP_splitter_functor<Point_cloud_slice_type> Splitter_functor_type;
  typedef SplitType Splitter_functor_type;
  
  // The statistics to be computed: to be added
  
  // Traits class used for the Nodes of the tree
  class Node_traits{
  public:
    //should be a log representation
    //typedef mpfr::mpreal WP;
    //typedef long double WP;
    typedef LogWeightProb<double> WP; 


    typedef Point_cloud       Point_cloud_type;
    typedef Point_cloud_slice Point_cloud_slice_type;
    typedef typename Splitter_functor_type::Cut_geom Cut_geometry_type;
//    typedef T_mean_representative<Point_cloud_slice_type> Representative_type;
//    typedef T_enc_ball_representative<Point_cloud_slice_type> Representative_type;

  };


  typedef Pruning_criterion Pruning_criterion_type;
 
  
};




//typedef T_RPTree<RPTree_traits_level0> RPTree;


// ///A traits class to define a KD Tree as defined in Dasgupta and Freund 2009.
// template <class Pruning_criterion>
// class RPTree_traits_KD{
// public:
//   // data handled
//   typedef Point_cloud       Point_cloud_type;
//   typedef Point_cloud_slice Point_cloud_slice_type;
//   
//   // the splitter to build the tree
//   typedef T_KD_splitter_functor<Point_cloud_slice_type> Splitter_functor_type;
//  
// //  typedef T_Median_Pivot_functor<Point_cloud_slice_type> Pivot_functor_type;
// //  typedef T_RPRule_Order_functor<Point_cloud_slice_type> Order_functor_type;
//   
//   // The statistics to be computed: to be added
//   
//   // Traits class used for the Nodes of the tree
//   class Node_traits{
//   public:
//     typedef Point_cloud       Point_cloud_type;
//     typedef Point_cloud_slice Point_cloud_slice_type;
//     typedef typename Splitter_functor_type::Cut_geom Cut_geometry_type;
// //    typedef T_mean_representative<Point_cloud_slice_type> Representative_type;
// 
//   };
// 
// // typedef Codelength_functor Codelength_functor_type;
//  typedef Pruning_criterion Pruning_criterion_type;
// 
// 
// };

//typedef T_RPTree<RPTree_traits_KD> KDTree;



#endif
