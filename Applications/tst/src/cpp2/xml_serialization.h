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
#include <CGAL/GMP/Gmpq_type.h>
#include "LogWeightProb.h"
#include "PFS.h"
#include "KNN_PFS.h"
#include "SVM_PFS.h"
#include "Instantiations.h"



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




template <class Archive, class FT>
void serialize(Archive & ar, LogWeightProb<FT> & wp, const unsigned int version)
{
  FT log2_wp = wp.getLog2();
  ar & boost::serialization::make_nvp("log2_wp",log2_wp);
}

template <class Archive>
void serialize(Archive & ar, PFSResult & er, const unsigned int version)
{
  ar & boost::serialization::make_nvp("PFS",er.pfs);
  ar & boost::serialization::make_nvp("cum_gain",er.cum_gain);
  ar & boost::serialization::make_nvp("pvalue",er.pvalue);
  ar & boost::serialization::make_nvp("total_prob",er.total_prob);
  ar & boost::serialization::make_nvp("alpha",er.alpha);
  ar & boost::serialization::make_nvp("stopping_time",er.stoppingTime);
}


// template <class Archive>
// void serialize(Archive & ar, PFSPtrVec & pfs_vec, const unsigned int version)
// {
//   for(PFSPtrVec::iterator it=pfs_vec.begin();it!=pfs_vec.end();it++){
//      std::string aux((*it)->toString());
//      ar & boost::serialization::make_nvp("PFS",aux);
//   }
//   
// }




}}
