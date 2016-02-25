#include <iostream>
#include <fstream>
#include <sys/types.h>
#include <dirent.h>
#include <errno.h>
#include <vector>
#include <string>
#include <limits>
#include <boost/format.hpp>
#include <boost/program_options.hpp>
#include "lrmsd.h"


#include "emd.h"

#include <boost/serialization/list.hpp>

#include <boost/archive/xml_iarchive.hpp>
#include <boost/archive/xml_oarchive.hpp>

#include<CGAL/Cartesian_d.h>
//namespace boost_po = boost::program_options;
#include "ABS-core/GT/Energy_landscape_graph.hpp"
#include "ABS-models/BLN_conformation.hpp"


typedef CGAL::Cartesian_d<double>                                             Kernel_d;

typedef T_BLN_conformation<Kernel_d>                                          BLN_conformation;

typedef T_ELSample<BLN_conformation>                                         EL_sample;


struct Distance{
public:

  typedef Kernel_d::FT                                             FT;
  typedef typename CGAL::Cartesian<FT>                             Kernel_3;
  typedef typename Kernel_3::Point_3                               Point_3;
  typedef std::list<Point_3>                                       Point_3_list;
  typedef T_lRMSD<Kernel_d,Point_3_list,Kernel_3>                  L_rmsd;
  
  L_rmsd lrmsd;

  FT operator()(const BLN_conformation& p1, const BLN_conformation& p2)const{

    Point_3_list struct_3n1, struct_3n2;
    
    for( unsigned int i=0; i < p1.dimension(); i+=3)
      struct_3n1.push_back(Point_3(p1.cartesian(i),p1.cartesian(i+1),p2.cartesian(i+2)));

    for( unsigned int i=0; i < p2.dimension(); i+=3)
      struct_3n2.push_back(Point_3(p2.cartesian(i),p2.cartesian(i+1),p2.cartesian(i+2))); 

    return lrmsd(struct_3n1,struct_3n2);
  }
};
//types related to the Earth Movers Distance

typedef feature_t                                                Feature;
typedef signature_t                                              Signature;
typedef float                                                    Weight;
typedef flow_t                                                   Flow;

float dist(Feature *F1,  Feature *F2)
{
  Distance distance; 
  return distance(*F1,*F2) ; 
}

template<class ELSampleContainer>
void load_xml_file(std::ifstream& in, ELSampleContainer& sigma_zero, ELSampleContainer& sigma_one)
{
  std::list<EL_sample> list_cpts;
  boost::archive::xml_iarchive* xml = new boost::archive::xml_iarchive(in);
  *xml >> boost::serialization::make_nvp("sigma_0",list_cpts);
  std::copy(list_cpts.begin(), list_cpts.end(), std::back_inserter(sigma_zero));
  list_cpts.clear();
  *xml >> boost::serialization::make_nvp("sigma_1",list_cpts);
  std::copy(list_cpts.begin(), list_cpts.end(), std::back_inserter(sigma_one));

  std::cout<<"Sample container loaded:"<<sigma_zero.size()<<" "<< sigma_one.size()<<std::endl;

  delete xml;
    
}
void parse_command_line(int argc, char *argv[],
			std::string& tomato_cp_file_name, 
			std::string& samdsiag_cp_file_name, 
			std::string& wales_cp_file_name, std::string& output_prefix){

  boost::program_options::variables_map vm;     
  try
    {

 
      typename boost::program_options::options_description desc("General options");
      desc.add_options()
	("tomato-critical-points,t", boost::program_options::value<std::string>(&tomato_cp_file_name), "File containing critical points")
	("samdisag-critical-points,s", boost::program_options::value<std::string>(&samdsiag_cp_file_name), "Maximal index of critical points sought ")
	("wales-critical-points,w", boost::program_options::value<std::string>(&wales_cp_file_name), "Maximal index of critical points sought ")
	("output-prefix,o", boost::program_options::value<std::string>(&output_prefix), "Ouput prefix of files to be generated ");

      boost::program_options::store(boost::program_options::parse_command_line(argc, argv, desc), vm);
      boost::program_options::notify(vm);

      std::cout<<"Tomato : "<<tomato_cp_file_name<<"; Wales: " <<wales_cp_file_name<<"; Samdiag"<<samdsiag_cp_file_name<<std::endl;
    }

  catch(std::exception& e) 
    {
      std::cerr << "Error: " << e.what() << "\n";
      std::exit(1);
    }
} 

int main(int argc, char *argv[])
 {
   std::string  tomato_cp_file_name = "";
   std::string  samsdiag_cp_file_name = "";
   std::string  wales_cp_file_name = "";
   std::string  output_prefix = "";

   parse_command_line(argc, argv, tomato_cp_file_name, samsdiag_cp_file_name, wales_cp_file_name, output_prefix);

   std::vector<EL_sample> tomato_zero_container,tomato_one_container ;
   std::vector<EL_sample> samsdiag_zero_container,samsdiag_one_container;
   std::vector<EL_sample> wales_zero_container, wales_one_container;

   bool loaded_tomato = false, loaded_samsdiag = false, loaded_wales = false;
   
   
   if (tomato_cp_file_name.compare("") != 0 && samsdiag_cp_file_name.compare("") != 0 ){
       //load tomato cpts
     std::ifstream in_tomato(tomato_cp_file_name.c_str());
     load_xml_file(in_tomato, tomato_zero_container,tomato_one_container);
     loaded_tomato = true;
     //load samsdiag cpts
     std::ifstream in_samsdiag(samsdiag_cp_file_name.c_str());
     load_xml_file(in_samsdiag, samsdiag_zero_container,samsdiag_one_container);
     loaded_samsdiag = true;
     
     Feature tomato_features[tomato_zero_container.size()];
     Feature samsdiag_features[samsdiag_zero_container.size()];
     
     Weight tomato_weights[tomato_zero_container.size()];//1./samsdiag_container.size();
     Weight samsdiag_weights[samsdiag_zero_container.size()];//

     for (unsigned i = 0 ; i< tomato_zero_container.size(); i++){
       tomato_features[i] = tomato_zero_container[i];
       tomato_weights[i] = 1./tomato_zero_container.size();
     }
     for (unsigned i = 0 ; i< samsdiag_zero_container.size(); i++){
       samsdiag_features[i] = samsdiag_zero_container[i];
       samsdiag_weights[i] =  1./samsdiag_zero_container.size();
     }
     Signature tomato_signature = {tomato_zero_container.size(), tomato_features, tomato_weights};
     Signature samsdiag_signature = {samsdiag_zero_container.size(), samsdiag_features, samsdiag_weights};

     Flow flow[tomato_zero_container.size()+samsdiag_zero_container.size() -1];
     int  flow_size;
     Weight e = emd(&tomato_signature, &samsdiag_signature, dist, flow, &flow_size);
     printf("emd=%f\n", e);
     printf("\nflow:\n");
     printf("from\tto\tamount\n");
     for (unsigned i = 0; i < tomato_zero_container.size()+samsdiag_zero_container.size()-1 ; i++)
       if (flow[i].amount > 0)
	 printf("%d\t%d\t%f\n", flow[i].from, flow[i].to, flow[i].amount);

   }
  exit(0);


 
 }
   // if (wales_cp_file_name.compare("") != 0 && samsdiag_cp_file_name.compare("") != 0){
   //   //load tomato cpts
   //   if (!loaded_wales){
   //     std::ifstream in_wales(wales_cp_file_name.c_str());
   //     load_xml_file(in_wales, wales_zero_container, wales_one_container);
   //     loaded_wales = true;

   //   }
   //   //load samsdiag cpts
   //   if (!loaded_samsdiag){
   //     std::ifstream in_samsdiag(samsdiag_cp_file_name.c_str());
   //     load_xml_file(in_samsdiag,samsdiag_zero_container,samsdiag_one_container);
   //     loaded_samsdiag = true;
   //   }
   //   CP_matcher samsdiag_wales_matcher_zero(samsdiag_zero_container,wales_zero_container, distance);
   //   CP_matcher samsdiag_wales_matcher_one(samsdiag_one_container,wales_one_container, distance);
   //   std::string out_samsdiag_wales = output_prefix+"_samsdiag_wales.xml";

   //   std::ofstream out(out_samsdiag_wales.c_str());
   //   boost::archive::xml_oarchive* xml = new boost::archive::xml_oarchive(out);

   //   samsdiag_wales_matcher_zero.write_to_xml_file_paired_cp(samsdiag_zero_container,
   // 							     wales_zero_container,
   // 							     xml,0);
   //   samsdiag_wales_matcher_one.write_to_xml_file_paired_cp(samsdiag_one_container,
   // 							    wales_one_container,
   // 							    xml,1);
   //   delete xml;

   // }
   // if (wales_cp_file_name.compare("") != 0 && tomato_cp_file_name.compare("") != 0){
   //   //load tomato cpts
   //   if (!loaded_tomato){
   //     std::ifstream in_tomato(tomato_cp_file_name.c_str());
   //     load_xml_file(in_tomato, tomato_zero_container, tomato_one_container);
   //     loaded_tomato = true;

   //   }
   //   //load samsdiag cpts
   //   if (!loaded_wales){
   //     std::ifstream in_wales(wales_cp_file_name.c_str());
   //     load_xml_file(in_wales, wales_zero_container, wales_one_container);
   //     loaded_wales = true;
   //   }
     
   //   CP_matcher tomato_wales_matcher_zero(samsdiag_zero_container,wales_zero_container, distance);
   //   CP_matcher tomato_wales_matcher_one(samsdiag_one_container,wales_one_container, distance);
   //   std::string out_tomato_wales = output_prefix+"_tomato_wales.xml";
   //   std::ofstream out(out_tomato_wales.c_str());
   //  boost::archive::xml_oarchive* xml = new boost::archive::xml_oarchive(out);

   //   tomato_wales_matcher_zero.write_to_xml_file_paired_cp(tomato_zero_container,
   // 							   wales_zero_container,
   // 							   xml,0);
   //   tomato_wales_matcher_one.write_to_xml_file_paired_cp(tomato_one_container,
   // 							  wales_one_container,
   // 							  xml,1);
   //  delete xml;

   // }

 
