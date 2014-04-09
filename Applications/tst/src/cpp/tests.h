#include <vector>
#include <CGAL/Cartesian_d.h>
#include <iostream>
#include <CGAL/barycenter.h>

#include <CGAL/point_generators_d.h>

#include <algorithm>
#include "Dim_d_tools.h"


using namespace std;

typedef CGAL::Cartesian_d<double>           Kernel_d;
typedef Kernel_d::Point_d                   Point_d;
typedef Kernel_d::Vector_d                  Vector_d; 
typedef Kernel_d::FT   		            FT; 


typedef std::vector<Point_d>                Vector_of_point_d_type;
typedef std::vector<FT>         	    Vector_of_FT_type;

//typedef T_point_cloud<Kernel_d> point_cloud_type;
//typedef T_point_cloud<Kernel_d>::tuple tuple;
//typedef T_point_cloud_slice<Kernel_d,point_cloud_type> slice_type;

typedef boost::tuple<double,double,double> tup;

void test(){
  typedef vector<tup> Vec;
  typedef vector<tup>::iterator Iter;
  Vec myvector;


  for (int i=1; i<21; i++) myvector.push_back(boost::make_tuple(i*2.5,1.0/i,-999));   // (1,0.1) (2,0.2) (3,0.3) ...
  random_shuffle (myvector.begin(), myvector.end());
  
  Iter res= weighted_median<Iter,0,1,2>(myvector.begin(),myvector.end());

  cout<<"WM is: ("<<res->get<0>()<<","<<res->get<1>()<<")"<<endl;


  cout<<"FULL VECTOR"<<endl;
  for(Iter it=myvector.begin();it!=myvector.end();it++)
    cout<<"("<<it->get<0>()<<","<<it->get<1>()<<","<<it->get<2>()<<")";
  cout<<endl;



}


/* void test(){ */
/*   point_cloud_type pc; */
/*    pc.add_point(Point_d(2.0,2.0,-10.0,1.0)); */
/*    pc.add_point(Point_d(3.0,10.0,-50.9,1.0)); */
/*    pc.add_point(Point_d(2.0,100.0,34.5,1.0)); */
/*    pc.add_point(Point_d(15.0,1.0,99.7,1.0)); */
/*    pc.add_point(Point_d(2.5,-200.0,23.3,1.0)); */

/*    cout<<"pc point_d iterator:"<<endl; */
/*    for(point_cloud_type::point_d_iterator i=pc.get_begin_point_d();i!=pc.get_end_point_d();i++) */
/*      cout<<*i << endl; */

/*    std::vector<FT> proj; */
/*    proj.push_back(-56); */
/*    proj.push_back(23.56); */
/*    proj.push_back(52.5); */
/*    proj.push_back(0); */
/*    proj.push_back(-1); */
/*    T_variance_estimator< Kernel_d,typename std::vector<FT>::iterator > var_est; */
/*    cout<<"Estimated variance "<<var_est(proj.begin(),proj.end()); */

   
   
/*   T_sq_diameter_d<Kernel_d, slice_type::point_d_iterator> sq_diam_f; */
/*   FT sq_diam_brute=sq_diam_f(pc.get_begin_point_d(),pc.get_end_point_d()); */

/* //   T_sq_diameter_d_Har_Peled<Kernel_d, slice_type::point_d_iterator> sq_diam_f_peled; */
/* //   FT sq_diam_peled=sq_diam_f_peled(pc.get_begin_point_d(),pc.get_end_point_d()); */

/*   T_sq_diameter_d_JDB_GM<Kernel_d, slice_type::point_d_iterator> sq_diam_f_JDB_GM; */
/*   FT sq_diam_JDB_GM=sq_diam_f_JDB_GM(pc.get_begin_point_d(),pc.get_end_point_d()); */
  
  
/*   cout<<"BRUTE: "<<sq_diam_brute<<endl; */
/*   cout<<"JDB_GM: "<<sq_diam_JDB_GM<<endl; */
  
/* } */


// void test(){
//   point_cloud_type pc;
//   pc.add_point(Point_d(1.0,1.0));
//   pc.add_point(Point_d(2.0,2.0));
//   pc.add_point(Point_d(3.0,10.0));
// //  pc.add_point(Point_d(2.0,100.0));
//   pc.add_point(Point_d(15.0,1.0));
//   pc.add_point(Point_d(2.5,-200.0));
// 
//   cout<<"pc point_d iterator:"<<endl;
//   for(point_cloud_type::point_d_iterator i=pc.get_begin_point_d();i!=pc.get_end_point_d();i++)
//     cout<<*i << endl;
// 
//   
//   
//   slice_type all(pc);
//   cout<<"pc point_d iterator over slice:"<<endl;
//   for(slice_type::point_d_iterator i=all.get_begin_point_d();i!=all.get_end_point_d();i++)
//     cout<<*i << endl;
// 
//   
//   slice_type left(pc);
//   slice_type right(pc);
//   
// //  T_Median_splitter_functor<slice_type> splitter;
// //  T_Median_splitter_functor<slice_type>::set_constant_c(2.3);
// //  splitter(all,left,right);
// 
//   T_Median_Pivot_functor<slice_type> median_pivot;
//   typename slice_type::index_type pivot_rel_pos=median_pivot(all);
// 
//   //cout<<"Computing projections:"<<endl; 
//   T_RPRule_Order_functor<slice_type> RP_order;
//   RP_order.init_random_vec_gen(2);//dim=2
//   RP_order.set_constant_c(100);
//   RP_order(all);
//   
//   
//   //perform the quicksort-like step
//   std::nth_element<slice_type::iterator>(all.begin(), all.begin()+pivot_rel_pos, all.end(), lessTuple<tuple,1> );
// 
//   left.set_bounds_of_slice(all.get_bound_beg(),all.get_bound_beg()+pivot_rel_pos);
//   right.set_bounds_of_slice(all.get_bound_beg()+pivot_rel_pos+1,all.get_bound_end());
// 
//   
//   cout<<"All:"<<endl;
//   for(slice_type::iterator i=all.begin();i!=all.end();i++)
//     cout<<i->get<0>() <<" order: "<< i->get<1>() << endl;
// 
//   
//   cout<<"Left slice:"<<endl;
//   for(slice_type::iterator i=left.begin();i!=left.end();i++)
//     cout<<i->get<0>() <<" order: "<< i->get<1>() << endl;
// 
//   cout<<"Right slice:"<<endl;
//   for(slice_type::iterator i=right.begin();i!=right.end();i++)
//     cout<<i->get<0>() <<" order: "<< i->get<1>() << endl;
// 
//   
// }


void test2(){
   Vector_of_point_d_type v;

  v.push_back(Point_d(1.0,1.0));
  v.push_back(Point_d(2.0,2.0));
  v.push_back(Point_d(3.0,10.0));
  v.push_back(Point_d(2.0,100.0));
  v.push_back(Point_d(15.0,1.0));
  v.push_back(Point_d(2.5,-200.0));

  T_sq_diameter_d<Kernel_d ,  Vector_of_point_d_type::iterator > sq_diam;
  cout<< sq_diam(v.begin(),v.end()) << endl;

  T_barycenter_d<Kernel_d ,  Vector_of_point_d_type::iterator > barycentr;
  cout<< barycentr(v.begin(),v.end()) << endl;

  T_avg_sqdist_to_point_d<Kernel_d, Vector_of_point_d_type::iterator> avg_sqdist;
  cout<< avg_sqdist(Point_d(-1000,1000),v.begin(),v.end()) << endl;

  
  CGAL::Random_points_on_sphere_d<Point_d> g(2,1); //dimension 2, unit sphere (radius=1), default random number generator
  Vector_d random_unit_vec(*g-CGAL::ORIGIN);
  
  Vector_of_FT_type projected;
  for(Vector_of_point_d_type::iterator i=v.begin();i!=v.end();i++)
    projected.push_back((*i-CGAL::ORIGIN)*random_unit_vec);
  
  cout<<"Random projection direction "<<random_unit_vec<<endl;
  for(Vector_of_FT_type::iterator i=projected.begin();i!=projected.end();i++)
    cout<<"Projected: "<<*i<<endl;
  
  T_median<Kernel_d, Vector_of_FT_type::iterator> median;
  cout<<"Median is "<<median(projected.begin(),projected.end())<<endl;


//  std::vector<Kernel_d::FT> w;//weight vector
//  for(int i=0;i<6;i++)
//    w.push_back(1.0);//equal weight
//  cout<< CGAL::barycenter<Vector_of_point_d_type::iterator, Vector_of_FT_type::iterator ,Kernel_d>(v.begin(),v.end(),w.begin(),Kernel_d()) << endl;
  
  
}

// #include <CGAL/Cartesian.h>
// #include <CGAL/barycenter.h>
// 
// #include <list>
// #include <iostream>
// #include <utility>
// 
// typedef double               FT;
// typedef CGAL::Cartesian<FT>  K;
// typedef K::Point_2           Point_2;
// typedef K::Point_3           Point_3;
// 
// //===ADDED THIS ====================================
// #include <CGAL/Cartesian_d.h>
// typedef CGAL::Cartesian_d<FT>           Kernel_d;
// typedef Kernel_d::Point_d                   Point_d;
// //==================================================
// 
// 
// void test()
// {
//   // barycenter of 2D weighted points
//   std::list<std::pair<Point_2, FT> > points_2;
//   points_2.push_back(std::make_pair(Point_2(1.0, 0.0),  1.0));
//   points_2.push_back(std::make_pair(Point_2(2.0, 2.0),  2.0));
//   points_2.push_back(std::make_pair(Point_2(3.0, 5.0), -2.0));
// 
//   Point_2 c2 = CGAL::barycenter(points_2.begin(), points_2.end());
//   std::cout << c2 << std::endl;
// 
//   // barycenter of 3D weighted points
//   std::list<std::pair<Point_3, FT> > points_3;
//   points_3.push_back(std::make_pair(Point_3(1.0, 0.0, 0.5),  1.0));
//   points_3.push_back(std::make_pair(Point_3(2.0, 2.0, 1.2),  2.0));
//   points_3.push_back(std::make_pair(Point_3(3.0, 5.0, 4.5), -5.0));
// 
//   Point_3 c3 = CGAL::barycenter(points_3.begin(), points_3.end());
//   std::cout << c3 << std::endl;
// 
// 
//   //===ADDED THIS ====================================
//   std::list<std::pair<Point_d, FT> > points_d;
//   points_d.push_back(std::make_pair(Point_d(1.0, 0.0),  1.0));
//   points_d.push_back(std::make_pair(Point_d(2.0, 2.0),  2.0));
//   points_d.push_back(std::make_pair(Point_d(3.0, 5.0), -2.0));
// 
//   Point_d cd = CGAL::barycenter(points_d.begin(), points_d.end());
//   std::cout << cd << std::endl;
//   //==================================================
// 
//   
//   
// //  return 0;
// }
// 
