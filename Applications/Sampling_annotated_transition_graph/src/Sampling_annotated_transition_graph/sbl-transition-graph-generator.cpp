
#include <SBL/Models/Points_d_file_loader.hpp>
#include "tinyxml.h"

//Types
typedef SBL::CADS::T_ANN_metric_space_proximity_tree<Lrmsd_distance>     ANN_lrmsd;
typedef double NT;
typedef CGAL::Cartesian_d<NT>          Kernel_d; 


struct Options
{

  std::bool quench;
  std::string samples_fn;
  std::string quenched_samples_fn;
  std::string reference_minima_fn;
  std::string reference_ts_fn;

  
};

struct Lrmsd_distance{
public:

  typedef Kernel_d::FT                                             FT;
  typedef EL_sample                                                Point;
  typedef typename CGAL::Cartesian<FT>                             Kernel_3;
  typedef typename Kernel_3::Point_3                               Point_3;
  typedef std::list<Point_3>                                       Point_3_list;
  typedef Kernel_d::Point_d                                        Point_d;
  typedef SBL::CSB::T_Least_RMSD_cartesian<Point_d, FT>            L_rmsd;
 

  
  L_rmsd lrmsd;
  //computes the lrmsd distance btw to samples
  FT operator()(const EL_sample& p1, const EL_sample& p2)const{
    return lrmsd(ELSampleConcept::get_sample(p1).get_point(),
		 ELSampleConcept::get_sample(p2).get_point());
  }
};


typedef SBL::CADS::T_ANN_metric_space_proximity_tree<Lrmsd_distance>     ANN_lrmsd;
typedef double NT;
typedef CGAL::Cartesian_d<NT>          Kernel_d; 

typedef SBL::CADS::T_ANN_metric_space_proximity_tree<Lrmsd_distance>     ANN_lrmsd;


void parse_command_line(int argc, char *argv[], Options& options)
{
  boost::program_options::options_description description("Options");

  description.add_options()
    ("samples-filename,s", boost::program_options::value<std::string>(&options.samples_fn), "Input xml file containing the samples")
    ("quenched-filename, q", boost::program_options::value<std::string>(&options.quenched_samples_fn), "Input xml file containing the minima for the samples")
 
    ("quenched-filename, ", boost::program_options::value<std::string>(&options.quenched_samples_fn), "Input xml file containing the minima for the samples")
  

  boost::program_options::variables_map vm; 
  boost::program_options::store(boost::program_options::parse_command_line(argc, argv, description), vm);
  boost::program_options::notify(vm);



} 

struct Options
{

  std::string samples_fn;
  std::string quenched_samples_fn;
  std::string reference_minima_fn;
  std::string reference_ts_fn;

  
};

template <class OutputIterator>
OutputIterator load_sample_coordinates(const std::string& file_name, OutputIterator out){
  
  std::ifstream in(file_name.c_str());
  std::copy(std::istream_iterator<Kernel_d::Point_d>(in), std::istream_iterator<Kernel_d::Point_d>(), out);
  in.close();
}

template <class OutputIterator>
OutputIterator load_reference_minima(const std::string& file_name, OutputIterator out){

  TiXmlDocument doc( "demo.xml" );
  doc.LoadFile();
  std::ifstream in(file_name.c_str());
  boost
  in.close();
 
}

void calculate_mass_of_minima(){
}

void compute_subgraph_transition_graph(){
}

int main(int argv, char** argc)
{
}
