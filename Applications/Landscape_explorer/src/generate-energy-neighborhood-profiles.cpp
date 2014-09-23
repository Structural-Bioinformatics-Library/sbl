#include <CGAL/Cartesian_d.h>
#include <CGAL/Cartesian.h>

#include <SBL/Models/BLN_conformation.hpp>
#include <SBL/Models/File_loader_for_points_d_with_energy.hpp>
#include <SBL/Models/Points_d_file_loader.hpp>

#include "BLN_cfortran/BLN_toolbox.hpp"
#include <SBL/CADS/ANN_metric_space_proximity_tree.hpp>
#include <SBL/CADS/ANN_meta.hpp>
#include <SBL/CADS/NN_naive.hpp>
#include <SBL/CSB/Least_RMSD_cartesian.hpp>

#include "BLN_cfortran/MC_toolbox.hpp"
#include <boost/archive/binary_iarchive.hpp>
#include <boost/archive/binary_oarchive.hpp>
#include <boost/archive/xml_iarchive.hpp>
#include <boost/archive/xml_oarchive.hpp>
// #include <boost/serialization/list.hpp>
#include <boost/graph/adjacency_iterator.hpp>
#include <boost/progress.hpp>
#include "Sample_generators.hpp"
#include "Energy_landscape_sample.hpp"
#include <boost/filesystem/path.hpp> 
#include <SBL/CSB/Least_RMSD_cartesian.hpp>
#include "Sample_extenders.hpp"

#include<boost/format.hpp>

using namespace SBL;
using namespace Models;

typedef double NT;

typedef CGAL::Cartesian_d<NT>          Kernel_d; 

typedef T_BLN_conformation<Kernel_d>      Sample_rep; 
typedef T_EL_sample<Sample_rep>*          EL_sample;


typedef Kernel_d::Squared_distance_d      Squared_distance;      

typedef SBL::CSB::T_Least_RMSD_cartesian<EL_sample>            LRMSD;

typedef T_BLN_sample_extender<EL_sample, LRMSD>                 Sample_extender;
typedef double NT;

typedef T_BLN_quencher<EL_sample, NT>                                             Quencher;



                     
struct Euclidean_distance
{

  typedef Kernel_d             Kernel;
  typedef Squared_distance::FT    FT;
  typedef EL_sample               Point;

private:
  Squared_distance m_squared_distance;

  
public:
  inline FT operator()(const EL_sample& p, const EL_sample& q)const
  {
     return CGAL::sqrt(this->m_squared_distance(ELSampleConcept::get_sample(p).get_point(), 
						ELSampleConcept::get_sample(q).get_point()));
  }
};

typedef T_BLN_energy_evaluator<EL_sample, NT>              BLN_energy_evaluator;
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
      return ELSampleConcept::get_sample(s).get_energy() - 0.01 >

	ELSampleConcept::get_sample(t).get_energy() ;
      
   }
  };
struct Options
{
  std::string filename_points;
  std::string filename_save_probes;
  double      delta_displace;
  unsigned    nb_neighbors;
  std::string extend_mode;
  unsigned generate;
  
};

void parse_command_line(int argc, char *argv[], Options& options)
{
  boost::program_options::options_description description("Options");

  description.add_options()
    ("points-filename,f", boost::program_options::value<std::string>(&options.filename_points), "Output file of probes")
    ("histograms-of-energies,h", boost::program_options::value<unsigned>(&options.nb_neighbors)->default_value(0), "Plots the histograms of energies around the samples; Precise the number of random points around a sample")
    ("delta-displace,d", boost::program_options::value<double>(&options.delta_displace)->default_value(-1), "Delta distance for generating energetic profile ")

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
//       double energy = e_eval(s);
//       if (energy <=  options.emax)
// 	{
// 	  ELSampleConcept::get_sample(s).set_energy(energy);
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
	ELSampleConcept::default_sample(p);
	ELSampleConcept::make_sample(file_loader.get_data()[i], p);
 
	double energy = e_eval(p);
	ELSampleConcept::get_sample(p).set_energy(energy);
	*out = p;
	out++;
	std::cout<<"Loading point: "<<ELSampleConcept::get_sample(p).get_point()<<std::endl;
      }


  }
  return out;
}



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

      double energy_min = e_eval(samples[i]);

				 
      same_basin_cond =  e_eval(quench(q_a).second) - energy_min < 0.01 ;
				
      while(!same_basin_cond){

	q_a = extend(samples[i]);
	
	if (!quench(q_a).first) continue;
	EL_sample quench_a = quench(q_a).second;
	same_basin_cond =  e_eval(quench_a) - energy_min < 0.01;
	std::cout<<"Energy a : "<<e_eval(quench_a)<<std::endl;
		  
	}

      out_a << ELSampleConcept::get_sample(q_a).get_point()<<std::endl;

      double nb_atoms_norm = sqrt(ELSampleConcept::get_sample(samples[i]).dimension()/3);
      options.extend_mode = "g";

      extend.set_extend_mode(options.extend_mode);
      extend.set_delta(nb_atoms_norm*options.delta_displace);
      
      EL_sample q_g = extend(samples[i]);
      
      same_basin_cond =  e_eval(quench(q_g).second) - energy_min  < 0.01 ;
				 
      while(!same_basin_cond){
	  q_g = extend(samples[i]);
	  if (!quench(q_g).first) continue;
	  EL_sample quench_g = quench(q_g).second;
	  std::cout<<"Energy g : "<<e_eval(quench_g)<<std::endl;
	  same_basin_cond =  e_eval(quench_g) - energy_min < 0.01;
	  
	}
      out_g << ELSampleConcept::get_sample(q_g).get_point()<<std::endl;

      
	//e_eval(q_g) <<std::endl;


    }

    out_a.close();
    out_g.close();
  }
    
    
    
    

  return 0;
}
