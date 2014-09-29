#ifndef _REPRESENTATIVES_H_
#define _REPRESENTATIVES_H_

#include "Dim_d_tools.h"
#include <CGAL/constructions_d.h>

// This file implements different representative object definitions for a point set
// It could be called statistics for a pointcloudslice

///This class defines the barycenter of a point set as its representative 
///and defines the distance to it as the squared euclidean distance
template <class Point_cloud_slice>
class T_mean_representative{
public:
  typedef typename Point_cloud_slice::K		Kernel;
  typedef typename Kernel::Point_d		Point_d;
  typedef typename Kernel::FT		FT;
  typedef typename Point_cloud_slice::point_d_iterator Iterator;
protected:
  Point_d center;
  Point_cloud_slice * slice_ptr;
public:
  T_mean_representative(Point_cloud_slice& slice){
    CGAL_assertion(slice.size()>0);
    slice_ptr=&slice;
    T_barycenter_d<Kernel, Iterator> barycentr;
    center=barycentr(slice.get_begin_point_d(),slice.get_end_point_d());
  }

  FT distance(Point_d p){
    return CGAL::squared_distance(center,p);
  }
  
  Point_d get_center(){
    return center;
  }
 
  Point_cloud_slice * get_slice_ptr(){
    return slice_ptr;
  }
    
};


///This class defines the bounding ball of a point set as its representative 
///and defines the distance to it as the squared euclidean distance to the ball center minus the squared radius if positive or zero otherwise
#include <CGAL/Min_sphere_d.h>
#include <CGAL/Optimisation_d_traits_d.h>

#include <CGAL/Gmpq.h>
#include <vector>

template <class Point_cloud_slice>
class T_enc_ball_representative{
public:
  typedef typename Point_cloud_slice::K		Kernel;
  typedef typename Kernel::FT		FT;

  typedef typename Kernel::Point_d		Point_d;
  typedef typename Point_cloud_slice::point_d_iterator Iterator;
  

//   typedef  CGAL::Gmpq                      exact_FT;
//   typedef  CGAL::Cartesian_d<exact_FT>           exact_Kernel_d;
//   typedef typename exact_Kernel_d::Point_d 	exact_Point_d;

//  typedef CGAL::Optimisation_d_traits_d<exact_Kernel_d>       Traits;
  typedef CGAL::Optimisation_d_traits_d<Kernel>       Traits;
  typedef CGAL::Min_sphere_d<Traits>             Min_sphere;

protected:
  Point_d center;
  FT squared_radius;
  FT log_volume;
  Point_cloud_slice * slice_ptr;

public:
  T_enc_ball_representative(Point_cloud_slice& slice){
    CGAL_assertion(slice.size()>0);
    slice_ptr=&slice;

/*    vector<exact_Point_d> v;
    v.reserve(slice.size());
    for(Iterator it=slice.get_begin_point_d();it!=slice.get_end_point_d();it++){
      exact_Point_d p(it->dimension()
      v.push_back(*it);
    }*/
    if(slice.size()>1){
      Min_sphere ms(slice.get_begin_point_d(),slice.get_end_point_d());
//        Min_sphere ms(v.begin(),v.end());
      center=ms.center();
      squared_radius=ms.squared_radius();
      //this validity check fails (due to inexact arithmetic, i think): --> sphere does not have all support points on boundary 
      //CGAL Note: Under inexact arithmetic, the result of the validation is not realiable, because the checker itself can suffer from numerical problems. 
  
      /*      if(!(ms.is_valid(true)))
	for(typename Point_cloud_slice::point_d_iterator it=slice.get_begin_point_d();it!=slice.get_end_point_d();it++)
	  cout<<*it<<endl;
      CGAL_assertion(ms.is_valid(true));*/
      
    }else{
      center=*(slice.get_begin_point_d());
      squared_radius=0;
      log_volume=0;
    }
  }

  FT distance(Point_d p){
    FT dist_to_ball=CGAL::squared_distance(center,p)-squared_radius;
    return (dist_to_ball>0?dist_to_ball:0);
  }
  
  Point_d get_center(){
    return center;
  }


  FT get_squared_radius(){
    return squared_radius;
  }
    
  FT get_log_volume(){
    return log_volume;
  }

  Point_cloud_slice * get_slice_ptr(){
    return slice_ptr;
  }

};


///in this case, just a dummy class that gives access to the slice
template <class Point_cloud_slice>
class T_mut_info_representative{
public:
  typedef typename Point_cloud_slice::K		Kernel;
  typedef typename Kernel::FT		FT;

  typedef typename Kernel::Point_d		Point_d;
  typedef typename Point_cloud_slice::point_d_iterator Iterator;

protected:
  Point_cloud_slice * slice_ptr;
  FT lambda; //shrinkage lambda

public:
    T_mut_info_representative(Point_cloud_slice& slice){
      CGAL_assertion(slice.size()>0);
      slice_ptr=&slice;
    }
  
  Point_cloud_slice * get_slice_ptr(){
    return slice_ptr;
  }
  
  FT get_lambda(){
     return lambda;
  }

  void set_lambda(FT l){
    lambda=l;
  }


};



///hypothesis object, learned distribution
template <class Point_cloud_slice>
class T_prob_representative{
public:
  typedef typename Point_cloud_slice::K		Kernel;
  typedef typename Point_cloud_slice::size_type		size_type;
  typedef typename Kernel::FT		FT;

  typedef typename Kernel::Point_d		Point_d;
  typedef typename Point_cloud_slice::point_d_iterator Iterator;

  typedef vector<FT> dist_type;
  typedef vector<size_type> CountVec; 

  typedef typename dist_type::iterator dist_type_iterator;

protected:
  Point_cloud_slice * slice_ptr;
  dist_type dist; 
  CountVec counts;


public:
    T_prob_representative(){}
  
    T_prob_representative(Point_cloud_slice& slice){
      //CGAL_assertion(slice.size()>0);
      slice_ptr=&slice;
    }
  
  Point_cloud_slice * get_slice_ptr(){
    return slice_ptr;
  }

  void set_slice_ptr(Point_cloud_slice* _slice_ptr){
    slice_ptr=_slice_ptr;
  }

  
  ///This returns the KT distribution
  dist_type get_rep(){
     return dist;
  }

  void set_rep(dist_type & d){
    dist=d;
  }

  CountVec get_counts(){
     return counts;
  }

  void set_counts(CountVec & c){
    counts=c;
  }

};

///we just store here points with associated color that were seen
template <class Point_cloud_slice>
class T_seenPoints_representative{
public:
  typedef typename Point_cloud_slice::K		Kernel;
  typedef typename Kernel::FT		FT;

  typedef typename Kernel::Point_d		Point_d;
  typedef typename Point_cloud_slice::point_d_iterator Iterator;
  typedef typename Point_cloud_slice::P_cloud Point_cloud;

protected:
  Point_cloud_slice * slice_ptr;
  Point_cloud seen_Points; 

public:
  T_seenPoints_representative(Point_cloud_slice& slice):seen_Points(slice.get_whole_pc().get_number_of_pops(),slice.get_whole_pc().get_dim(),slice.size()){
      //CGAL_assertion(slice.size()>0);
      slice_ptr=&slice;
    }
  
  Point_cloud_slice * get_slice_ptr(){
    return slice_ptr;
  }
 
  Point_cloud * get_rep(){
    return &seen_Points;
  }


};


#endif
