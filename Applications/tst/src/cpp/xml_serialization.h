//NON-INTRUSIVE XML SERIALIZATION

#include <boost/archive/xml_oarchive.hpp>
#include <boost/archive/xml_iarchive.hpp>
#include <boost/serialization/nvp.hpp>
#include <iostream>

#include <sstream>

//SERIALIZATION FOR STANDARD CLASSES
#include <boost/serialization/string.hpp>
#include <boost/serialization/vector.hpp>
#include "boost/serialization/variant.hpp" 

#include "Point_cloud.h"
#include "CGAL/Kernel_d/Hyperplane_d.h"
#include "Splitters.h"
#include <CGAL/GMP/Gmpq_type.h>
#include "LogWeightProb.h"

//CGAL::Point_d serialization 
namespace boost {
namespace serialization {

template<class Archive>
void serialize(Archive & ar, CGAL::Gmpq & ft, const unsigned int version){  
  double d=CGAL::to_double(ft);
  ar & boost::serialization::make_nvp("ft", d);
}

template<class Archive, class Kernel>
void serialize(Archive & ar, CGAL::Point_d<Kernel> & p, const unsigned int version)
{
    std::string s;
    std::ostringstream outs;  // Declare an output string stream.
    outs << p;   // Convert value into a string.
    s = outs.str();   
    ar & boost::serialization::make_nvp("Point_d", s);

}

//CGAL::Hyperplane_d serialization 
template<class Archive, class Kernel>
void serialize(Archive & ar, CGAL::Hyperplane_d<Kernel> & h, const unsigned int version)
{
    std::string s;
    std::ostringstream outs;  // Declare an output string stream.
    outs << h;   // Convert value into a string.
    s = outs.str();   
    ar & boost::serialization::make_nvp("Hyperplane_d", s);

}


//My_Sphere_d serialization 
template<class Archive, class Kernel>
void serialize(Archive & ar, My_Sphere_d<Kernel> & sp, const unsigned int version)
{
    ar & boost::serialization::make_nvp("My_Sphere_d_Center",  sp.center);
    ar & boost::serialization::make_nvp("My_Sphere_d_Squared_radius",  sp.squared_radius);    

}
}}



#include <boost/tuple/tuple.hpp>
#include <boost/preprocessor/repetition.hpp>

namespace boost { namespace serialization {

#define GENERATE_ELEMENT_SERIALIZE(z,which,unused) \
    ar & boost::serialization::make_nvp("element",t.get< which >());

#define GENERATE_TUPLE_SERIALIZE(z,nargs,unused)                        \
    template< typename Archive, BOOST_PP_ENUM_PARAMS(nargs,typename T) > \
    void serialize(Archive & ar,                                        \
                   boost::tuple< BOOST_PP_ENUM_PARAMS(nargs,T) > & t,   \
                   const unsigned int version)                          \
    {                                                                   \
      BOOST_PP_REPEAT_FROM_TO(0,nargs,GENERATE_ELEMENT_SERIALIZE,~)     \
    }

    BOOST_PP_REPEAT_FROM_TO(1,10,GENERATE_TUPLE_SERIALIZE,~);

}} 



namespace boost {
namespace serialization {

template<class Archive, class Point_cloud>
void serialize(Archive & ar, T_point_cloud_slice<Point_cloud> & sl, const unsigned int version)
{
  for(typename T_point_cloud_slice<Point_cloud>::iterator it=sl.begin();it!=sl.end();it++)
    ar & boost::serialization::make_nvp("cloud_tuple_0th", it->template get<0>() );

  
}

template <class Archive, class Point_cloud_slice>
void serialize(Archive & ar, T_mean_representative<Point_cloud_slice> & rep, const unsigned int version)
{
  typename Point_cloud_slice::Point_d p=rep.get_center();
  ar & boost::serialization::make_nvp("rep",p);
}

template <class Archive, class Point_cloud_slice>
void serialize(Archive & ar, T_enc_ball_representative<Point_cloud_slice> & rep, const unsigned int version)
{
  typename T_enc_ball_representative<Point_cloud_slice>::Point_d center=rep.get_center();
  ar & boost::serialization::make_nvp("center",center);
  typename T_enc_ball_representative<Point_cloud_slice>::FT radius=CGAL::sqrt(CGAL::to_double(rep.get_squared_radius()));
  ar & boost::serialization::make_nvp("radius",radius);
 
}


template <class Archive, class Point_cloud_slice>
void serialize(Archive & ar, T_mut_info_representative<Point_cloud_slice> & rep, const unsigned int version)
{
  typename T_mut_info_representative<Point_cloud_slice>::FT lambda=CGAL::sqrt(CGAL::to_double(rep.get_lambda()));
  ar & boost::serialization::make_nvp("lambda",lambda);
}

// template <class Archive, class Point_cloud_slice>
// void serialize(Archive & ar, T_prob_representative<Point_cloud_slice> & rep, const unsigned int version){
// 
//   typedef typename Point_cloud_slice::K Kernel;
//   typedef typename Kernel::FT FT;
//   typedef typename Point_cloud_slice::point_d_iterator  point_d_iterator;
// //  typedef typename Point_cloud_slice::Point_d Point_d;
//   typedef typename Point_cloud_slice::size_type 		size_type;
//   typedef typename T_prob_representative<Point_cloud_slice>::dist_type dist_type;
//   typedef typename T_prob_representative<Point_cloud_slice>::dist_type_iterator dist_type_iterator;
//   typedef typename T_prob_representative<Point_cloud_slice>::CountVec CountVec;
// 
//   if(rep.get_slice_ptr()->size()>1){
// 
//     point_d_iterator beg=rep.get_slice_ptr()->get_begin_point_d();
//     point_d_iterator end=rep.get_slice_ptr()->get_end_point_d();
// 
//     T_avg_sq_diameter_d<Kernel, point_d_iterator> avgSqDiam;
//     FT avg_sq_diam=avgSqDiam(beg,end);
// 
//     //*******PCA
//     RInside & R=RInside::instance();          // get the R instance 
//     size_type nrows=end-beg;
//     size_type ncols=beg->dimension();
//     Rcpp::NumericMatrix slice(nrows,ncols);
//   
//     point_d_iterator b=beg;
//     for(size_type i=0;i<nrows;i++){
//       for(size_type j=0;j<ncols;j++)
// 	slice(i,j)=(*b)[j];
//       b++;
//     }
//     R["slice"]=slice;
//   
//     std::string str0= "as.vector(prcomp(slice,scale=TRUE)[1]$sdev)";
//   
//     SEXP ans = R.parseEval(str0);
// 
//     Rcpp::NumericVector eigenvR(ans);
// 
//     vector<double> eigenvalues;
//   
//     std::copy(eigenvR.begin(),eigenvR.end(),std::back_inserter(eigenvalues));
// 
//     //*********PCA
// 
//     FT cell_weight=(FT)rep.get_slice_ptr()->size() / (FT)rep.get_slice_ptr()->get_whole_cloud_size() ;
//     
//     CountVec cellCounts=rep.get_counts();
// 
//     T_emp_entropy<Kernel,typename CountVec::iterator> entr;
//     FT cond_entropy=entr(cellCounts.begin(),cellCounts.end());
//     
// 
//     dist_type dist=rep.get_rep(); // this distribution corresponds to KT
//     T_entropy<Kernel,dist_type_iterator> dist_entr;
//     FT KT_cond_entropy=dist_entr(dist.begin(),dist.end());
//   
//     ar & boost::serialization::make_nvp("cell_counts",cellCounts);
//     ar & boost::serialization::make_nvp("avg_sq_diam",avg_sq_diam);
//     ar & boost::serialization::make_nvp("eigenvalues",eigenvalues);
//     ar & boost::serialization::make_nvp("first_eigenvalue",eigenvalues[0]);
//     if(eigenvalues.size()>1)
//       ar & boost::serialization::make_nvp("second_eigenvalue",eigenvalues[1]);
// 
//     ar & boost::serialization::make_nvp("ML_cond_entropy",cond_entropy);
//     ar & boost::serialization::make_nvp("KT_cond_entropy",KT_cond_entropy);
//     ar & boost::serialization::make_nvp("cell_weight",cell_weight);
//   }
// }

template <class Archive, class Point_cloud_slice>
void serialize(Archive & ar, T_prob_representative<Point_cloud_slice> & rep, const unsigned int version){

  typedef typename Point_cloud_slice::K Kernel;
  typedef typename Kernel::FT FT;
  typedef typename Point_cloud_slice::point_d_iterator  point_d_iterator;
//  typedef typename Point_cloud_slice::Point_d Point_d;
  typedef typename Point_cloud_slice::size_type                 size_type;
  typedef typename T_prob_representative<Point_cloud_slice>::dist_type dist_type;
  typedef typename T_prob_representative<Point_cloud_slice>::dist_type_iterator dist_type_iterator;
  typedef typename T_prob_representative<Point_cloud_slice>::CountVec CountVec;

  if(rep.get_slice_ptr()->size()>1){

    point_d_iterator beg=rep.get_slice_ptr()->get_begin_point_d();
    point_d_iterator end=rep.get_slice_ptr()->get_end_point_d();

    CountVec cellCounts=rep.get_counts();

    ar & boost::serialization::make_nvp("cell_counts",cellCounts);
 
  }
}



template <class Archive, class NodeTraits, class Representative>
void serialize(Archive & ar, T_RPTree_node<NodeTraits, Representative> & rpn, const unsigned int version)
{
  //typedef typename T_RPTree_node<NodeTraits, Representative>::Point_cloud_slice::size_type size_type;
  
  //size_type slice_size=rpn.slice->size();
  
  //ar & boost::serialization::make_nvp("slice_size",slice_size);
  //ar & boost::serialization::make_nvp("slice",*(rpn.slice));
  
  //slices can't be used when multiple trees are built since they share the same point cloud that is reordered each time
  //vector<size_type> cellCounts;
  //rpn.slice->getPopIdCounts(cellCounts);
  
  //for(typename vector<size_type>::iterator it=cellCounts.begin();it!=cellCounts.end();it++) {
  //      ar & boost::serialization::make_nvp("pop_size",*it);
  //}

  //ar & boost::serialization::make_nvp("cost",rpn.cost);
  //ar & boost::serialization::make_nvp("leaf_cost",rpn.leaf_cost);

  //  double internal_posterior_CTS= rpn.internal_posterior_CTS().getWeightProb();
  //  double leaf_posterior_CTS= rpn.leaf_posterior_CTS().getWeightProb();

  //  ar & boost::serialization::make_nvp("internal_posterior_CTS",internal_posterior_CTS);
  //ar & boost::serialization::make_nvp("leaf_posterior_CTS",leaf_posterior_CTS);

  ar & boost::serialization::make_nvp("leaf_posterior_CTW",rpn.leaf_posterior_CTW);


  ar & boost::serialization::make_nvp("leaf_dist", rpn.leaf_dist);


  ar & boost::serialization::make_nvp("cell_counts", rpn.cell_counts);

  ar & boost::serialization::make_nvp("representative",rpn.rep);

  //ar & boost::serialization::make_nvp("pruned",rpn.pruned);

  
  //if(!rpn.pruned)
  ar & boost::serialization::make_nvp("cut_geometry",rpn.cut_geom);
  ////else{
  ////  void* dummy=NULL;
  ////  ar & boost::serialization::make_nvp("cut_geometry",dummy);
  ////}
    

  if((rpn.left!=NULL)&&!rpn.pruned)
    //if(rpn.left!=NULL)
    ar & boost::serialization::make_nvp("left",*(rpn.left));
  if((rpn.right!=NULL)&&!rpn.pruned)
    //if(rpn.right!=NULL)
    ar & boost::serialization::make_nvp("right",*(rpn.right));


}

template <class Archive, class FT>
void serialize(Archive & ar, LogWeightProb<FT> & wp, const unsigned int version)
{
  FT _wp = wp.getWeightProb();
  ar & boost::serialization::make_nvp("wp",_wp);
}


template <class Archive, class Kernel>
void serialize(Archive & ar, Cut_geometry<Kernel> & cutg, const unsigned int version)
{
  if(cutg.which()==1)
    ar & boost::serialization::make_nvp("plane", cutg.getHyperplane() );
  else 
    ar & boost::serialization::make_nvp("sphere", cutg.getSphere() );
  
}


template <class Archive, class TreeTraits>
void serialize(Archive & ar, T_RPTree<TreeTraits> & rpt, const unsigned int version)
{
  if(rpt.get_root()!=NULL)
    ar & boost::serialization::make_nvp("root", *(rpt.get_root()) );
}

}}
