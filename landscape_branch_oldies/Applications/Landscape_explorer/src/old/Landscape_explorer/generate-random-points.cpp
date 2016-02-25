//Geometry
#include <CGAL/Cartesian_d.h>
#include <CGAL/Cartesian.h>
#include <SBL/CSB/Least_RMSD_cartesian.hpp>

//BLN Model
#include <SBL/Models/BLN_conformation.hpp>
#include <SBL/Models/BLN_quencher_with_unconstrained_optimization.hpp>
#include "BLN_sample_generators.hpp"
#include "BLN_sample_extenders.hpp"

//Sample representation
#include <SBL/Models/Elevated_sample.hpp>
#include <SBL/Models/Sample_manipulators.hpp>

//Sample loading
#include <SBL/Models/File_loader_for_points_d_with_energy.hpp>
#include <SBL/Models/Points_d_file_loader.hpp>

//Spatial Search
#include <SBL/CADS/NN_naive.hpp>
#include <SBL/CADS/ANN_metric_space_proximity_tree.hpp>
#include <SBL/CADS/ANN_meta.hpp>

//Serialization and Archives
#include <boost/archive/binary_iarchive.hpp>
#include <boost/archive/binary_oarchive.hpp>
#include <boost/archive/xml_iarchive.hpp>
#include <boost/archive/xml_oarchive.hpp>
// #include <boost/serialization/list.hpp>

//Utils
#include <boost/graph/adjacency_iterator.hpp>
#include <boost/progress.hpp>
#include <boost/filesystem/path.hpp> 
#include <boost/format.hpp>
#include <boost/program_options.hpp>

using namespace SBL;
using namespace Models;

typedef double NT;

typedef CGAL::Cartesian_d<NT>          Kernel_d; 

typedef T_BLN_conformation<Kernel_d>      Sample_rep; 
typedef SBL::Models::T_Elevated_sample<Sample_rep>           EL_sample_rep;
typedef EL_sample_rep*                    EL_sample;


typedef Kernel_d::Squared_distance_d      Squared_distance;      

typedef SBL::CSB::T_Least_RMSD_cartesian<EL_sample_rep>            LRMSD;

typedef double NT;

typedef SBL::Models::BLN_quencher_with_unconstrained_optimization               Quencher;



                     
struct Euclidean_distance
{

  typedef Kernel_d             Kernel;
  typedef Squared_distance::FT    FT;
  typedef EL_sample               Point;

private:
  Squared_distance m_squared_distance;

  
public:
  inline FT operator()(const EL_sample_rep& p, const EL_sample_rep& q)const
  {
    return CGAL::sqrt(this->m_squared_distance(p.get_point(),q.get_point()));
  }
};
typedef T_BLN_sample_extender<EL_sample,Euclidean_distance >                 Sample_extender;

// typedef T_BLN_energy_evaluator<NT>                         BLN_energy_evaluator;
typedef T_BLN_sample_with_energy_generator<EL_sample, NT>  BLN_sample_generator;


// typedef CADS::T_K_nearest_neighbour_query_with_LAESA<Sample_rep,Lrmsd_distance>   NNG_query;
// typedef CADS::T_K_nearest_neighbour_query_with_LAESA<Sample_rep,Euclidean_distance>   NNG_query;


typedef SBL::CADS::T_ANN_metric_space_proximity_tree<Euclidean_distance>     ANN;
//typedef SBL::CADS::T_ANN_meta<ANN>                                           NNG_query;
typedef SBL::CADS::T_NN_naive<Euclidean_distance>                            NNG_query;


typedef SBL::CADS::T_ANN_metric_space_proximity_tree<LRMSD>     ANN_lrmsd;
//typedef SBL::CADS::T_ANN_meta<ANN_lrmsd>                                 NNG_query_lrmsd;
typedef SBL::CADS::T_NN_naive<LRMSD>                            NNG_query_lrmsd;


//typedef T_File_loader_for_points_d<BLN_conformation>                         File_loader;
typedef T_Points_d_file_loader<Kernel_d::Point_d>                             File_loader; 

struct Energy_cmp{
  public:
   bool operator()(EL_sample s, EL_sample t){
      return SBL::Models::get_sample(s).get_height() - 0.01 >

	SBL::Models::get_sample(t).get_height() ;
      
   }
  };
struct Options
{
  std::string filename_points;
  unsigned nb_points;
};

void parse_command_line(int argc, char *argv[], Options& options)
{
  boost::program_options::options_description description("Options");

  description.add_options()
    ("points-filename,f", boost::program_options::value<std::string>(&options.filename_points), "Output file of points")
    ("nb-points,n", boost::program_options::value<unsigned>(&options.nb_points), "Number of points to generate");

  boost::program_options::variables_map vm; 
  boost::program_options::store(boost::program_options::parse_command_line(argc, argv, description), vm);
  boost::program_options::notify(vm);


} 

void generate_points(const Options& options, BLN_sample_generator& s_gen)
{
  std::ofstream out(options.filename_points.c_str());
  // BLN_energy_evaluator e_eval;
  unsigned nb_samples_generated = 0;
  while(nb_samples_generated < options.nb_points)
    {
      EL_sample s = s_gen();

      out<< SBL::Models::get_sample(s).get_point()<<std::endl;
      
      nb_samples_generated++;
    }


}

int main(int argc, char *argv[])
{
  Options options;

  BLN_sample_generator s_gen;
  parse_command_line(argc, argv, options);
  generate_points(options,s_gen);
}
