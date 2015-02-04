//Geometry
#include <CGAL/Cartesian_d.h>
#include <CGAL/Cartesian.h>
#include <SBL/CSB/Least_RMSD_cartesian.hpp>

//BLN Model
#include <SBL/Models/BLN_conformation.hpp>
#include <BLN/BLN_energy_evaluator.hpp>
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
  typedef Squared_distance::FT FT;
  typedef EL_sample          Point;
  typedef FT                   ElementType;
  typedef FT                   ResultType;
  typedef bool                 is_kdtree_distance;

private:
  Squared_distance m_squared_distance;

  
public:
  inline FT operator()(const EL_sample& p, const EL_sample& q)const
  {
     return CGAL::sqrt(this->m_squared_distance(SBL::Models::get_sample(p).get_point(), 
						SBL::Models::get_sample(q).get_point()));
  }
}; 
     
typedef T_BLN_sample_extender<EL_sample,Euclidean_distance >                 Sample_extender;

typedef T_BLN_energy_evaluator<NT>                         BLN_energy_evaluator;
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
  std::string filename_minima;

  std::string filename_save_probes;
  double      delta_displace;
  unsigned    nb_neighbors;
  std::string extend_mode;
  unsigned generate;
  double energy_max;
  
};

void parse_command_line(int argc, char *argv[], Options& options)
{
  boost::program_options::options_description description("Options");

  description.add_options()
    ("points-filename,f", boost::program_options::value<std::string>(&options.filename_points), "Input file of points")
    ("minima-filename,m", boost::program_options::value<std::string>(&options.filename_minima), "Input file of minima")

    ("histograms-of-energies,h", boost::program_options::value<unsigned>(&options.nb_neighbors)->default_value(0), "Plots the histograms of energies around the samples; Precise the number of random points around a sample")
    ("delta-displace,d", boost::program_options::value<double>(&options.delta_displace)->default_value(-1), "Delta distance for generating energetic profile ")
    ("max-energy,e", boost::program_options::value<double>(&options.energy_max)->default_value(-100), "Max energy ")

    ("generate-probes,g", boost::program_options::value<unsigned>(&options.generate)->default_value(0), "Generate points instead of picking them frim a file");

  boost::program_options::variables_map vm; 
  boost::program_options::store(boost::program_options::parse_command_line(argc, argv, description), vm);
  boost::program_options::notify(vm);

  if(!vm.count("points-filename"))
    {
      std::cerr << "You should either load a file of probes or generate them (conflict -p -g)" << std::endl;
      exit(EXIT_FAILURE);
    }

} 

// template<class OutputIterator>
// OutputIterator generate_probes(const Options& options, BLN_sample_generator& s_gen, OutputIterator out)
// {
//   BLN_energy_evaluator e_eval;
//   unsigned nb_samples_generated = 0;
//   while(nb_samples_generated < options.generate)
//     {
//       EL_sample s = s_gen();
//       double energy = e_eval(SBL::Models::get_sample(s));
//       if (energy <=  options.emax)
// 	{
// 	  SBL::Models::get_sample(s).set_height(energy);
// 	  *out = s;
// 	  out++;
// 	  nb_samples_generated++;
// 	}
//     }

//   return out;

// }

template<class OutputIterator>
OutputIterator load_points(const Options& options, OutputIterator out)
{
  {
    BLN_energy_evaluator e_eval;

    File_loader file_loader;
    file_loader.get_file_names().push_back(options.filename_points.c_str());
    file_loader.load();
  
    for(unsigned i = 0; i < file_loader.get_data().size(); i++)
      {
	EL_sample p;
	SBL::Models::default_sample(p);
	SBL::Models::make_sample(file_loader.get_data()[i].dimension(),
				 file_loader.get_data()[i].cartesian_begin(),
				 file_loader.get_data()[i].cartesian_end(),
				 p);
 
	double energy = e_eval(SBL::Models::get_sample(p));
	SBL::Models::get_sample(p).set_height(energy);
	*out = p;
	out++;
	//	std::cout<<"Loading point: "<<SBL::Models::get_sample(p).get_point()<<std::endl;
      }


  }
  return out;
}


// int main(int argc, char *argv[])
// {
//   Options options;

//   Sample_extender extend;
//   BLN_energy_evaluator e_eval;
//   Quencher quench;
//   parse_command_line(argc, argv, options);
//   std::vector<EL_sample> samples;
//   std::set<EL_sample, Energy_cmp> minima;
//   Euclidean_distance dist;
//   if (options.filename_points.compare("")!= 0 ) load_points(options, std::back_inserter(samples));
//   boost::format sf("%s");sf % options.delta_displace;
//   std::string delta_string = sf.str();

//   std::replace( delta_string.begin(), delta_string.end(), '.', '_');

//   boost::progress_display show_progress(samples.size());

//   for (unsigned i = 0 ; i < samples.size(); i++){
//     ++show_progress ;
//     boost::format fp_a("hist_nmin_%s_extend_a_delta_%s.txt");
//     fp_a % i % delta_string;

//     boost::format fp_g("hist_nmin_%s_extend_g_delta_%s.txt");
//     fp_g % i % delta_string;
    
//     boost::format fp_i("hist_nmin_%s_extend_i_delta_%s.txt");
//     fp_i % i %  delta_string;

//     std::ofstream out_a(fp_a.str().c_str());
//     std::ofstream out_g(fp_g.str().c_str());
//     std::ofstream out_i(fp_i.str().c_str());

//     unsigned same_basin_a = 0;
//     unsigned same_basin_i = 0;
//     unsigned same_basin_g = 0;
//     bool same_basin_cond_a = false;
//     bool same_basin_cond_i = false;
//     bool same_basin_cond_g = false;
//     std::pair<bool,EL_sample> quench_nmin = quench(samples[i]);
//     double energy_quench_nmin = e_eval(SBL::Models::get_sample(quench_nmin.second));
//     for(unsigned j = 0 ; j< options.nb_neighbors; j++){
//       //  std::ofstream out_conf("conformation.txt");
//       std::cout<<j<<" extended samples generated"<<std::endl;
//       options.extend_mode = "a";
//       extend.set_extend_mode(options.extend_mode);
//       extend.set_delta(options.delta_displace);
//       EL_sample q_a = extend(samples[i]);
//       double energy_min = e_eval(SBL::Models::get_sample(samples[i]));
//       bool same_basin_cond_a = false;
//       std::pair<bool,EL_sample> quench_a = quench(q_a);
// 	if (quench_a.first)
// 	  same_basin_cond_a =  abs(e_eval(SBL::Models::get_sample(quench_a.second)) - energy_quench_nmin) < 0.01 ;
//       if (same_basin_cond_a) 
// 	same_basin_a++;
//       // std::cout<<"Distance a"<<dist(*q_a, *samples[i])<<std::endl;

//       out_a << e_eval(SBL::Models::get_sample(q_a))<<" ";

//       double nb_atoms_norm = sqrt(SBL::Models::get_sample(samples[i]).dimension()/3);
//       options.extend_mode = "g";

//       extend.set_extend_mode(options.extend_mode);
//       extend.set_delta(options.delta_displace);
      
//       EL_sample q_g = extend(samples[i]);
//       bool same_basin_cond_g = false;

//       std::pair<bool,EL_sample> quench_g = quench(q_g);
// 	if (quench_g.first)
// 	  same_basin_cond_g =  abs(e_eval(SBL::Models::get_sample(quench_g.second)) - energy_quench_nmin)  < 0.01 ;
//       if (same_basin_cond_g) 
// 	same_basin_g++;
//       // std::cout<<"Distance g"<<dist(*q_g, *samples[i])<<std::endl;
 
//       out_g << e_eval(SBL::Models::get_sample(q_g))<<" ";			 
     
//       options.extend_mode = "i";
//       extend.set_extend_mode(options.extend_mode);
//       extend.set_delta(options.delta_displace);
//       BLN_sample_generator s_gen;
//       extend.set_last_generated_sample(s_gen());
//       EL_sample q_i = extend(samples[i]);
//       bool same_basin_cond_i = false;
//       std::pair<bool,EL_sample> quench_i = quench(q_i);
// 	if (quench_i.first)
// 	  same_basin_cond_i =  abs(e_eval(SBL::Models::get_sample(quench_i.second)) - energy_quench_nmin)  < 0.01 ;
//       if (same_basin_cond_i) 
// 	same_basin_i++;
//       //   std::cout<<"Distance i"<<dist(*q_i, *samples[i])<<std::endl;

//       out_i << e_eval(SBL::Models::get_sample(q_i))<<" ";


//     }
//     out_a << std::endl;
//     out_a << same_basin_a<<" "<<options.nb_neighbors -same_basin_a<<std::endl ;

//     out_g << std::endl;
//     out_g << same_basin_g<<" "<<options.nb_neighbors -same_basin_g<<std::endl ;

//     out_i << std::endl;
//     out_i << same_basin_i<<" "<<options.nb_neighbors -same_basin_i<<std::endl ;

//     out_a.close();
//     out_g.close();
//     out_i.close();

//   }
    
    
    
    

//   return 0;
// }


int main(int argc, char *argv[])
{
  Options options;

  Sample_extender extend;
  BLN_energy_evaluator e_eval;
  Quencher quench;
  parse_command_line(argc, argv, options);
  std::vector<EL_sample> samples;

  if (options.filename_points.compare("")!= 0 ) load_points(options, std::back_inserter(samples));

  for (unsigned i = 0 ; i < samples.size(); i++){
    boost::format fp_a("near_point_min_%s_extend_a.txt");
    fp_a % i;
    boost::format fp_g("near_point_min_%s_extend_g.txt");
    fp_g % i;

    std::ofstream out_a(fp_a.str().c_str());
    std::ofstream out_g(fp_g.str().c_str());


    for(unsigned j = 0 ; j< options.nb_neighbors; j++){

      options.extend_mode = "a";
      extend.set_extend_mode(options.extend_mode);
      extend.set_delta(options.delta_displace);
      EL_sample q_a = extend(samples[i]);
      bool same_basin_cond = false;

      double energy_min = e_eval(SBL::Models::get_sample(samples[i]));

      
      same_basin_cond =  e_eval(SBL::Models::get_sample(quench(q_a).second)) - energy_min < 0.01 ;
		
      
      while(!same_basin_cond){

	q_a = extend(samples[i]);
	std::cout<<"a: "<<e_eval(SBL::Models::get_sample(q_a))<<std::endl;

	if (e_eval(SBL::Models::get_sample(q_a)) > options.energy_max) continue;
	
	if (!quench(q_a).first) continue;
	EL_sample quench_a = quench(q_a).second;
	same_basin_cond =  e_eval(SBL::Models::get_sample(quench_a)) - energy_min < 0.01;
	std::cout<<"Energy a : "<<e_eval(SBL::Models::get_sample(quench_a))<<std::endl;
		  
	}

      out_a << SBL::Models::get_sample(q_a).get_point()<<std::endl;

      double nb_atoms_norm = sqrt(SBL::Models::get_sample(samples[i]).dimension()/3);
      options.extend_mode = "g";

      extend.set_extend_mode(options.extend_mode);
      extend.set_delta(nb_atoms_norm*options.delta_displace);
      
      EL_sample q_g = extend(samples[i]);
      
      same_basin_cond =  e_eval(SBL::Models::get_sample(quench(q_g).second)) - energy_min  < 0.01 ;
				 
      while(!same_basin_cond){
	  q_g = extend(samples[i]);
	  std::cout<<"g: "<<e_eval(SBL::Models::get_sample(q_g))<<std::endl;
	  if (e_eval(SBL::Models::get_sample(q_g)) > options.energy_max) continue;


	  if (!quench(q_g).first) continue;
	  EL_sample quench_g = quench(q_g).second;
	  std::cout<<"Energy g : "<<e_eval(SBL::Models::get_sample(quench_g))<<std::endl;
	  same_basin_cond =  e_eval(SBL::Models::get_sample(quench_g)) - energy_min < 0.01;
	  
	}
      out_g << SBL::Models::get_sample(q_g).get_point()<<std::endl;

      
	//e_eval(SBL::Models::get_sample(q_g)) <<std::endl;


    }

    out_a.close();
    out_g.close();
  }
    
    
    
    

return 0;
}
