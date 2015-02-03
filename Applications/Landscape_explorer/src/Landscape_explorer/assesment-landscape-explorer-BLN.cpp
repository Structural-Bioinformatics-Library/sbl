#include <CGAL/Cartesian_d.h>
#include <CGAL/Cartesian.h>

#include <SBL/Models/BLN_conformation.hpp>
#include <SBL/Models/Elevated_sample.hpp>
#include <SBL/Models/Sample_manipulators.hpp>
#include <SBL/Models/File_loader_for_points_d_with_energy.hpp>
#include <SBL/Models/Points_d_file_loader.hpp>

#include <BLN/BLN_toolbox.hpp>
#include <SBL/CADS/ANN_metric_space_proximity_tree.hpp>
#include <SBL/CADS/ANN_meta.hpp>
#include <SBL/CADS/NN_naive.hpp>
#include <SBL/CSB/Least_RMSD_cartesian.hpp>

#include <BLN/MC_toolbox.hpp>
#include <boost/archive/binary_iarchive.hpp>
#include <boost/archive/binary_oarchive.hpp>
#include <boost/archive/xml_iarchive.hpp>
#include <boost/archive/xml_oarchive.hpp>
// #include <boost/serialization/list.hpp>
#include <boost/graph/adjacency_iterator.hpp>
#include <boost/progress.hpp>
#include "Sample_generators.hpp"
#include <boost/filesystem/path.hpp> 
#include <SBL/CSB/Least_RMSD_cartesian.hpp>

using namespace SBL;
using namespace Models;

typedef double NT;
//typedef CGAL::Interval_nt<> NT;
namespace boost
{
  namespace serialization
  {
    template <class Archive, bool PROTECTED>
    void serialize(Archive& ar, CGAL::Interval_nt<PROTECTED>& x, const unsigned BOOST_PFTO int version)
    {
      double y = CGAL::to_double(x);
      ar &  boost::serialization::make_nvp("value", y);;
      x = y;
      // double lx = x.inf();
      // double ux = x.sup();
      // ar & boost::serialization::make_nvp("lower", lx);
      // ar & boost::serialization::make_nvp("upper", ux);
      // x = CGAL::Interval_nt<PROTECTED>(lx, ux);
    }
  }
}

typedef CGAL::Cartesian_d<NT>          Kernel_d; 

typedef T_BLN_conformation<Kernel_d>      Sample_rep; 
typedef T_Elevated_sample<Sample_rep>*          EL_sample;


typedef Kernel_d::Squared_distance_d      Squared_distance;      

typedef SBL::CSB::T_Least_RMSD_cartesian<Sample_rep>            LRMSD;


                     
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
     return CGAL::sqrt(this->m_squared_distance(SBL::Models::get_sample(p).get_point(), 
						SBL::Models::get_sample(q).get_point()));
  }
};
// struct Lrmsd_distance{
// public:

//   typedef Kernel_d::FT                                             FT;
//   typedef typename CGAL::Cartesian<FT>                             Kernel_3;
//   typedef typename Kernel_3::Point_3                               Point_3;
//   typedef std::list<Point_3>                                       Point_3_list;
//   typedef T_lRMSD<Kernel_d,Point_3_list,Kernel_3>                  L_rmsd;
//   typedef EL_sample                                            Point;

  
//   L_rmsd lrmsd;
//   //computes the lrmsd distance btw to samples
//   FT operator()(const EL_sample& p1, const EL_sample& p2)const{

//     Point_3_list struct_3n1, struct_3n2;
//     for( unsigned int i=0; i < SBL::Models::get_sample(p1).dimension(); i+=3)
//       struct_3n1.push_back(Point_3(SBL::Models::get_sample(p1).cartesian(i),
// 				   SBL::Models::get_sample(p1).cartesian(i+1),
// 				   SBL::Models::get_sample(p1).cartesian(i+2)));

//     for( unsigned int i=0; i < SBL::Models::get_sample(p2).dimension(); i+=3)
//       struct_3n2.push_back(Point_3(SBL::Models::get_sample(p2).cartesian(i),
// 				   SBL::Models::get_sample(p2).cartesian(i+1),
// 				   SBL::Models::get_sample(p2).cartesian(i+2))); 

//     return lrmsd(struct_3n1,struct_3n2);
//   }
// };
// struct Lrmsd_distance{
// public:

//   typedef Kernel_d             Kernel;
//   typedef EL_sample                                            Point;
//   typedef Kernel_d::FT                                         FT;
//   typedef SBL::CSB::T_Least_RMSD_cartesian<Kernel_d::Point_d>  L_rmsd;
 

  
//   L_rmsd lrmsd;
//   //computes the lrmsd distance btw to samples
//   FT operator()(const EL_sample& p1, const EL_sample& p2)const{
//     return lrmsd(SBL::Models::get_sample(p1).get_point(),
// 		 SBL::Models::get_sample(p2).get_point());
//   }
// };    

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

struct Options
{
  std::string filename_random;
  std::string filename_save_probes;
  std::string filename_sample;
  std::string wales_filename_sample;
  double      emax;
  unsigned    generate;
  double      delta_displace;
  unsigned    nb_neighbours;
  std::string extend_mode;
  bool mirror_test;
};

void parse_command_line(int argc, char *argv[], Options& options)
{
  boost::program_options::options_description description("Options");

  description.add_options()
    ("output-probe-filename,o", boost::program_options::value<std::string>(&options.filename_save_probes)->default_value("output-probes.txt"), "Output file of probes")
    ("probe-filename,p", boost::program_options::value<std::string>(&options.filename_random)->default_value(""), "File containing a list of probes")
    ("sample-filename,s", boost::program_options::value<std::string>(&options.filename_sample)->default_value(""), "Sample txt file")
    ("wales-sample-filename,w", boost::program_options::value<std::string>(&options.wales_filename_sample)->default_value(""), "Wales minima file")
    ("generate-probes,g", boost::program_options::value<unsigned>(&options.generate)->default_value(0), "Generate a number of probes")
    ("energy-max,e", boost::program_options::value<double>(&options.emax)->default_value(-1), "Treshold for energy")
    ("delta-displace,d", boost::program_options::value<double>(&options.delta_displace)->default_value(-1), "Delta distance for generating energetic profile ")
    ("histograms-of-energies,h", boost::program_options::value<unsigned>(&options.nb_neighbours)->default_value(0), "Plots the histograms of energies around the samples; Precise the number of random points around a sample")
    ("extend-mode,m", boost::program_options::value<std::string>(&options.extend_mode)->default_value("a"), "Plots the histograms of energies around the samples; Precise the number of random points around a sample");
    ("mirror-mode,M", boost::program_options::value<bool>(&options.mirror_test)->default_value(true), "Consider the mirror point also when comparing with wales minima, default true");

  boost::program_options::variables_map vm; 
  boost::program_options::store(boost::program_options::parse_command_line(argc, argv, description), vm);
  boost::program_options::notify(vm);

  if(!vm.count("probe-filename") && !vm.count("generate-probes"))
    {
      std::cerr << "You should either load a file of probes or generate them (conflict -p -g)" << std::endl;
      exit(EXIT_FAILURE);
    }

  if(options.emax < 0 && options.generate != 0 )
    {
      std::cerr << "You should provide a maximum energy (option -e)" << std::endl;
      exit(EXIT_FAILURE);
    }

  if((options.delta_displace != -1 && options.nb_neighbours == 0) || (options.delta_displace == -1  && options.nb_neighbours != 0))
    {
      std::cerr << "You should provide both a delta displace and a nb of samples to generate around a probe or a sample (-d and -h)" << std::endl;
      exit(EXIT_FAILURE);
    }

} 

template<class OutputIterator>
OutputIterator generate_probes(const Options& options, BLN_sample_generator& s_gen, OutputIterator out)
{
  BLN_energy_evaluator e_eval;
  unsigned nb_samples_generated = 0;
  while(nb_samples_generated < options.generate)
    {
      EL_sample s = s_gen();
      double energy = e_eval(s);
      if (energy <=  options.emax)
	{
	  SBL::Models::get_sample(s).set_energy(energy);
	  *out = s;
	  out++;
	  nb_samples_generated++;
	}
    }

  return out;

}
template<class InputIterator>
void save_probes(const Options& options, InputIterator begin, InputIterator end)

{
  std::ofstream out(options.filename_save_probes.c_str());
  if(!out.is_open())
    {
      std::cerr << "Cannot open saved probes file !" << std::endl;
      exit(EXIT_FAILURE);
      
    }

  out<<std::distance(begin,end)<<" "<<(*begin)->dimension()<<std::endl;

  for(InputIterator it = begin; it != end; it++)
    {
      EL_sample p = *it;
      unsigned dim = SBL::Models::get_sample(p).dimension();
      for (unsigned i = 0; i< dim; i++) out<< SBL::Models::get_sample(p).cartesian(i) <<" ";
      out<<std::endl;
    }

  out.close();


}

template<class OutputIterator>
OutputIterator load_probes(const Options& options, OutputIterator out)
{
  BLN_energy_evaluator e_eval;
  std::ifstream in(options.filename_random.c_str());
  if(!in.is_open())
    {
      std::cerr << "Cannot open probes file !" << std::endl;
      exit(EXIT_FAILURE);

    }

  std::vector<EL_sample> samples;
  std::cout<<"Samples : "<<samples.size()<<std::endl;
  for(unsigned i =0; i< samples.size(); i++)
    {
      double energy = e_eval(samples[i]);
      SBL::Models::get_sample(samples[i]).set_energy(energy);
      *out = samples[i];
      out++;
    }

  in.close();

  return out;

}

template<class OutputIterator>
OutputIterator load_from_bin(const Options& options, OutputIterator out)
{
  BLN_energy_evaluator e_eval;
  std::ifstream in(options.filename_sample.c_str());
  if(!in.is_open())
    {
      std::cerr << "Cannot open samples file !" << std::endl;
      exit(EXIT_FAILURE);

    }
  // std::string bin_filename;
  //  boost::archive::xml_iarchive* xml = new boost::archive::xml_iarchive(in);
  // *xml >> boost::serialization::make_nvp("samples_file_name", bin_filename);
 std::ifstream in_bin(options.filename_sample.c_str(), std::ios::binary);

  boost::archive::binary_iarchive* bin = new boost::archive::binary_iarchive(in_bin);
  std::cout<<"Opened"<<std::endl;
  std::list<EL_sample> samples;
  *bin >> samples;
  delete bin;
  in_bin.close();
  // delete xml;

  for(typename std::list<EL_sample>::const_iterator 
	it = samples.begin(); it != samples.end(); it++)
    {
      double energy = e_eval(*it);

      if (energy <=  options.emax){
	SBL::Models::get_sample(*it).set_energy(energy);
	*out = *it;
	out++;}
    }
  return out;
}

template<class OutputIterator>
OutputIterator load_from_samples(const Options& options, OutputIterator out)
{
  BLN_energy_evaluator e_eval;



  // std::string wales_100 ="wales_threshold_m100.txt";
  // std::ofstream out_wales_100(wales_100.c_str());

  File_loader file_loader;
  file_loader.m_file_names.push_back(options.wales_filename_sample.c_str());
  file_loader.load();

  std::vector<EL_sample> samples;
  
  for(unsigned i = 0; i < file_loader.get_data().size(); i++)
    {
      EL_sample p;
      SBL::Models::default_sample(p);
      SBL::Models::make_sample(file_loader.get_data()[i].dimension(),
			       file_loader.get_data()[i].cartesian_begin(),
			       file_loader.get_data()[i].cartesian_end(),
			       p);
      samples.push_back(p);
    }
  for(unsigned i =0; i< samples.size(); i++)
    {
      double energy = e_eval(samples[i]);

      //   std::cout<<"Wales energy"<<energy<< "of point"<<samples[i].get_point()<< std::endl;

      if (energy <=  options.emax)
	{
	  // out_wales_100 << samples[i].get_point()<<std::endl;
	  SBL::Models::get_sample(samples[i]).set_energy(energy);
	  *out = samples[i];
	  //std::cout<<"Wales energy under 100"<<energy<<std::endl;
	  out++;
	}
    }
  
  //  out_wales_100.close();
  return out;
}
template<class InputIterator, class OutputIterator>
OutputIterator select_samples (unsigned nb_profiles, InputIterator begin, InputIterator end, OutputIterator out){	
  std::set<unsigned> rand_pos;					  
  while(rand_pos.size() < nb_profiles)
    rand_pos.insert(rand() % std::distance(begin,end) + 1);
  unsigned cont = 0;
  for(InputIterator it = begin; it != end; it++){
    if (rand_pos.find(cont) != rand_pos.end()){
      out = *it;
      out++; }
    cont++;}
  return out;
}
int main(int argc, char *argv[])
{
  BLN_sample_generator s_gen;
  Options options;

  std::multiset<EL_sample> sample2energy_map_probes;
  std::multiset<EL_sample> sample2energy_map_samples;
  parse_command_line(argc, argv, options);
  


  if(options.wales_filename_sample.compare("") != 0){

    LRMSD dist;

    boost::filesystem::path wales_path(options.wales_filename_sample);
    boost::filesystem::path sample_path(options.filename_sample);
    std::string comp_fn = sample_path.stem().string() + "_vs_" + wales_path.stem().string() + ".txt";
    std::ofstream out_comp(comp_fn.c_str());

    std::cout<<"Comparison to wales minima in file: "<<comp_fn<<std::endl;

    load_from_samples(options, std::inserter(sample2energy_map_probes, sample2energy_map_probes.begin()));
    std::cout<<"Loaded the wales minima under threshold: "<<options.emax<<" "<< 
      sample2energy_map_probes.size()<<std::endl;

    load_from_bin(options, std::inserter(sample2energy_map_samples, sample2energy_map_samples.begin()));
    std::cout<<"Loaded the quenched minima"<<std::endl;

    //construct the database
    //NNG_query_lrmsd nng(dist);
    NNG_query_lrmsd nng(dist);
    boost::progress_display show_progress_database(sample2energy_map_probes.size());
    for(typename std::multiset<EL_sample>::iterator 
	  it = sample2energy_map_probes.begin(); it != sample2energy_map_probes.end(); it++)
      {
	++show_progress_database;
	if(nng.get_number_of_points() == 0 || 
	   (CGAL::Uncertain<bool>(nng.get_distance(*it, nng(*it)) > 0).is_certain() && 
	    CGAL::Uncertain<bool>(nng.get_distance(*it, nng(*it)) > 0)))
	  nng.insert(*it);
      }

    //queries
    boost::progress_display show_progress(sample2energy_map_samples.size());
    unsigned cont_common = 0;
    std::set<EL_sample> matched_minima;
    for(typename std::multiset<EL_sample>::iterator 
	it = sample2energy_map_samples.begin(); it != sample2energy_map_samples.end(); it++)
      {
	++show_progress;
	EL_sample p =  nng(*it);

	EL_sample mirror;
	SBL::Models::default_sample(mirror);
	SBL::Models::make_sample(SBL::Models::get_sample(*it).get_mirror_point().dimension(),
				 SBL::Models::get_sample(*it).get_mirror_point().cartesian_begin(), 
				 SBL::Models::get_sample(*it).get_mirror_point().cartesian_end(), 
				 mirror);
	EL_sample p_mirror =  nng(mirror);
	// out_comp << dist(*it, p) << " " << it->get_energy() << " " << p.get_energy() <<std::endl;
	typename std::set<EL_sample>::iterator found = matched_minima.find(p);
	double dista = nng.get_distance(*it, p);
	double dist_mirror = nng.get_distance(mirror, p_mirror);
	std::cout<< SBL::Models::get_sample(*it)<<std::endl<< SBL::Models::get_sample(mirror)<< std::endl<< "dist : "<< nng.get_distance(mirror, *it)<<" " << dist(p_mirror, p)<<std::endl;
	out_comp << dista << " " << dist_mirror<<" "<< SBL::Models::get_sample(*it).get_energy() << " " << SBL::Models::get_sample(p).get_energy() <<std::endl;

	if ((dista <= 1e-3 || dist_mirror <= 1e-3) && found == matched_minima.end()){
	  cont_common++;
	  matched_minima.insert(p);
	  
	}
	std::cout<< dista << " " << dist(*it, p)<<" "<< dist_mirror<<" "<<dist(mirror, p_mirror)<<std::endl;

	SBL::Models::delete_sample(mirror);
      }   

    out_comp << cont_common<<" "<<  sample2energy_map_samples.size() - cont_common << " " << sample2energy_map_probes.size() - cont_common ;

      return 0; 
  }

    

  //probes work
  if(options.generate > 0)
    {
      generate_probes(options, s_gen, std::inserter(sample2energy_map_probes, sample2energy_map_probes.begin()));
      std::cout<<"Generated samples:"<<sample2energy_map_probes.size()<<std::endl;
      assert(sample2energy_map_probes.size() == options.generate);
      save_probes(options, sample2energy_map_probes.begin(), sample2energy_map_probes.end());
    }
  else if(options.filename_random.compare("") != 0)
    load_probes(options, std::inserter(sample2energy_map_probes, sample2energy_map_probes.begin()));

  //samples to compare work
  if(options.filename_sample.compare("") != 0)
    load_from_samples(options, std::inserter(sample2energy_map_samples, sample2energy_map_samples.begin()));

  else return 0;   
  //samples to compare work
  Euclidean_distance dist;
  NNG_query knn;
  unsigned nb_pivots = 10;
  std::cout << "number of samples: " << sample2energy_map_samples.size() << std::endl;
  std::cout << "number of probes: " << sample2energy_map_probes.size() << std::endl;
  if (options.delta_displace != -1){

    std::string samples_string1 = "samples_energy_profile_atomic.xml";

    std::string samples_string2 = "samples_energy_profile_global.xml";

    std::ofstream fp_hist_s1(samples_string1.c_str());
    std::ofstream fp_hist_s2(samples_string2.c_str());

    srand (time(NULL));
    unsigned nb_profiles = 100;

    std::multiset<EL_sample> selected_samples;
    select_samples(nb_profiles, sample2energy_map_samples.begin(), sample2energy_map_samples.end(), std::inserter(selected_samples, selected_samples.begin()));
    assert(selected_samples.size() == nb_profiles);

    options.extend_mode = "a";
    options.delta_displace = .01;
    options.delta_displace = .083;

    options.extend_mode = "g";
    
    fp_hist_s1.close(); fp_hist_s2.close();
    
    //ar just dump the xml with histograms temp!
    return 0;

    std::string  samples_string = "random_samples_energy_profile.xml";
    std::ofstream fp_hist_p(samples_string.c_str());
    fp_hist_p.close();
  }
  
  // knn.build(sample2energy_map_samples.begin(), sample2energy_map_samples.end(), nb_pivots);
    for(typename std::multiset<EL_sample>::iterator it = sample2energy_map_samples.begin(); it != sample2energy_map_samples.end(); it++)
      if(knn.get_number_of_points() == 0 || 
	 (CGAL::Uncertain<bool>(knn.get_distance(*it, knn(*it)) > 0).is_certain() && 
	  CGAL::Uncertain<bool>(knn.get_distance(*it, knn(*it)) > 0)))
	knn.insert(*it);

  double average = 0;
  std::cout<<"Distances :"<<std::endl;

  for(typename std::multiset<EL_sample>::iterator 
	it = sample2energy_map_probes.begin(); it != sample2energy_map_probes.end(); it++)
    {
      EL_sample p = knn(*it);
      average += dist(*it, p);
      std::cout<<"Distance :"<<dist(*it, p)<<std::endl;
    }
  average /= sample2energy_map_probes.size();
  std::cout << "Average shortest distance: " << average << std::endl;
   



  
  return 0;
}
