#include <CGAL/Cartesian_d.h>
#include <CGAL/Cartesian.h>

#include <SBL/Models/BLN_conformation.hpp>
#include <SBL/Models/File_loader_for_points_d_with_energy.hpp>
#include <SBL/Models/Points_d_file_loader.hpp>

#include "BLN_cfortran/BLN_toolbox.hpp"
#include <SBL/CADS/ANN_metric_space_proximity_tree.hpp>
#include <SBL/CADS/ANN_meta.hpp>
#include <SBL/CSB/Least_RMSD_cartesian.hpp>

#include "BLN_cfortran/MC_toolbox.hpp"
#include <boost/archive/binary_iarchive.hpp>
#include <boost/archive/binary_oarchive.hpp>
#include <boost/archive/xml_iarchive.hpp>
#include <boost/archive/xml_oarchive.hpp>
// #include <boost/serialization/list.hpp>
#include <boost/graph/adjacency_iterator.hpp>
#include <boost/progress.hpp>
#include <SBL/IO/Hierarchical_serialization_xml_archive.hpp>
#include "Sample_generators.hpp"
#include "Sample_generators.hpp"

using namespace SBL;
using namespace Models;


typedef CGAL::Cartesian_d<double>          Kernel_d; 

typedef T_BLN_conformation<Kernel_d>      Sample_rep; 

class Sample_rep_with_energy : public Sample_rep{


public:

  typedef Sample_rep                                    Base;
  typedef double                                        NT;

protected:

  //!Function value associated with the sample
  NT m_energy;
  bool m_has_energy;

public:
  Sample_rep_with_energy(): Base(), m_has_energy(false){}
public:
  // Construction
  Sample_rep_with_energy(const Sample_rep_with_energy& sample): Base(sample), m_energy(sample.m_energy),m_has_energy(sample.m_has_energy){}
  Sample_rep_with_energy(const Base& sample, double energy): Base(sample), m_energy(energy), m_has_energy(true){}
  Sample_rep_with_energy(const Base& sample): Base(sample), m_has_energy(false){}
  template<class InputIterator>
  Sample_rep_with_energy(unsigned dim, InputIterator begin, InputIterator end): Base(dim, begin, end), m_has_energy(false){}
  double& get_energy() {return m_energy;}
  double get_energy() const {return m_energy;}

  void set_energy(double energy){ 
    m_has_energy = true;
    m_energy = energy;
  }
  bool has_energy(){
    return m_has_energy;
  }

  friend inline std::ostream& operator <<(std::ostream& out, const Sample_rep_with_energy& s){
    out<<" "<< (Base)s<<" "<<s.get_energy();
    return out;
  }

  friend inline bool operator <(const Sample_rep_with_energy& s, const Sample_rep_with_energy& t){
    return s.get_energy() < t.get_energy();
  }

  //Serialization
      
public:

  friend class access;

  template <class Archive>
  inline void serialize(Archive& ar, const unsigned BOOST_PFTO int version)
  {
    if(!SBL::IO::is_hierarchical_archive(ar))
      {
	ar & boost::serialization::make_nvp("base", boost::serialization::base_object<Sample_rep>(*this));
	ar & boost::serialization::make_nvp("energy", get_energy());
      }
    else{
      ar & boost::serialization::make_nvp("sample_index", Base::get_index());
      ar & boost::serialization::make_nvp("energy", get_energy());
    }

  }

}; 

typedef Kernel_d::Squared_distance_d      Squared_distance;      



                     
struct Euclidean_distance
{

  typedef Squared_distance::FT    FT;
  typedef Sample_rep_with_energy* Point;

private:
  Squared_distance m_squared_distance;

  
public:
  inline double operator()(const Sample_rep_with_energy& p, const Sample_rep_with_energy& q)const
  {
    return CGAL::sqrt(this->m_squared_distance(p.get_point(), q.get_point()));
  }
  inline double operator()(const Sample_rep_with_energy* p, const Sample_rep_with_energy* q)const
  {
    return (*this)(*p, *q);
  }
};

struct Lrmsd_distance{
public:

  typedef Sample_rep_with_energy*                              Point;
  typedef double                                               FT;
  typedef SBL::CSB::T_Least_RMSD_cartesian<Kernel_d::Point_d>  L_rmsd;
 

  
  L_rmsd lrmsd;
  //computes the lrmsd distance btw to samples
  FT operator()(const Sample_rep_with_energy& p1, const Sample_rep_with_energy& p2)const{
    return lrmsd(p1.get_point(),p2.get_point());
  }
  FT operator()(const Sample_rep_with_energy* p1, const Sample_rep_with_energy* p2)const{
    return (*this)(*p1, *p2);
  }
};    


typedef T_BLN_energy_evaluator<Sample_rep_with_energy>              BLN_energy_evaluator;
typedef T_BLN_sample_with_energy_generator<Sample_rep_with_energy>  BLN_sample_generator;


// typedef CADS::T_K_nearest_neighbour_query_with_LAESA<Sample_rep,Lrmsd_distance>   NNG_query;
// typedef CADS::T_K_nearest_neighbour_query_with_LAESA<Sample_rep,Euclidean_distance>   NNG_query;


typedef SBL::CADS::T_ANN_metric_space_proximity_tree<Euclidean_distance>     ANN;
typedef SBL::CADS::T_ANN_meta<ANN>                                           NNG_query;


typedef SBL::CADS::T_ANN_metric_space_proximity_tree<Lrmsd_distance>     ANN_lrmsd;
typedef SBL::CADS::T_ANN_meta<ANN_lrmsd>                                 NNG_query_lrmsd;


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
      Sample_rep_with_energy* s = new Sample_rep_with_energy(s_gen());
      double energy = e_eval(*s);
      if (energy <=  options.emax)
	{
	  *out = new Sample_rep_with_energy(*(Sample_rep*)s, energy);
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
      Sample_rep_with_energy* p = *it;
      unsigned dim = p->dimension();
      for (unsigned i = 0; i< dim; i++) out<< p->cartesian(i) <<" ";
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

  std::vector<Sample_rep_with_energy> samples;
  std::cout<<"Samples : "<<samples.size()<<std::endl;
  for(unsigned i =0; i< samples.size(); i++)
    {
      double energy = e_eval(samples[i]);
      *out = new Sample_rep_with_energy((Sample_rep)samples[i], energy);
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
  std::list<Sample_rep_with_energy> samples;
  *bin >> samples;
  delete bin;
  in_bin.close();
  // delete xml;

  for(typename std::list<Sample_rep_with_energy>::const_iterator 
	it = samples.begin(); it != samples.end(); it++)
    {
      double energy = e_eval(*it);

      if (energy <=  options.emax){
	*out = new Sample_rep_with_energy(*it, energy);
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
  file_loader.build();

  std::vector<Sample_rep_with_energy> samples;
  
  for(unsigned i = 0; i < file_loader.get_data().size(); i++)
    samples.push_back(Sample_rep_with_energy(file_loader.get_data()[i]));

  for(unsigned i =0; i< samples.size(); i++)
    {
      double energy = e_eval(samples[i]);

      //   std::cout<<"Wales energy"<<energy<< "of point"<<samples[i].get_point()<< std::endl;

      if (energy <=  options.emax)
	{
	  // out_wales_100 << samples[i].get_point()<<std::endl;
	  *out = new Sample_rep_with_energy((Sample_rep)samples[i], energy);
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

  std::multiset<Sample_rep_with_energy*> sample2energy_map_probes;
  std::multiset<Sample_rep_with_energy*> sample2energy_map_samples;
  parse_command_line(argc, argv, options);
  


  if(options.wales_filename_sample.compare("") != 0){

    Lrmsd_distance dist;

    unsigned pos = options.filename_sample.find(".bin"); 
    unsigned pos2 = options.wales_filename_sample.find("/"); 
    std::string wales_fn = options.wales_filename_sample;
    std::cout<<"pos2"<<pos2<<std::endl;
    wales_fn.replace(wales_fn.begin(),wales_fn.begin()+ pos2+1, "");

    std::string  comp_fn = options.filename_sample ;
    comp_fn.resize(pos);
    comp_fn =  comp_fn +"_vs_"+ wales_fn;
    std::ofstream out_comp(comp_fn.c_str());

    std::cout<<"Comparison to wales minima in file: "<<comp_fn<<" "<<options.wales_filename_sample<<std::endl;

    load_from_samples(options, std::inserter(sample2energy_map_probes, sample2energy_map_probes.begin()));
    std::cout<<"Loaded the wales minima under threshold: "<<options.emax<<" "<< 
      sample2energy_map_probes.size()<<std::endl;

    load_from_bin(options, std::inserter(sample2energy_map_samples, sample2energy_map_samples.begin()));
    std::cout<<"Loaded the quenched minima"<<std::endl;

    //construct the database
    //NNG_query_lrmsd nng(dist);
    NNG_query_lrmsd nng(dist, 5);
    boost::progress_display show_progress_database(sample2energy_map_probes.size());
    for(typename std::multiset<Sample_rep_with_energy*>::iterator 
	  it = sample2energy_map_probes.begin(); it != sample2energy_map_probes.end(); it++)
      {
	++show_progress_database;
	nng.insert(*it);
      }

    //queries
    boost::progress_display show_progress(sample2energy_map_samples.size());
    unsigned cont_common = 0;
    std::set<Sample_rep_with_energy*> matched_minima;
    for(typename std::multiset<Sample_rep_with_energy*>::iterator 
	it = sample2energy_map_samples.begin(); it != sample2energy_map_samples.end(); it++)
      {
	++show_progress;
	Sample_rep_with_energy* p =  nng(*it);
	// out_comp << dist(*it, p) << " " << it->get_energy() << " " << p.get_energy() <<std::endl;
	out_comp << nng.get_distance(*it, p) << " " << (*it)->get_energy() << " " << p->get_energy() <<std::endl;

	typename std::set<Sample_rep_with_energy*>::iterator found = matched_minima.find(p);
	
	if (nng.get_distance(*it, p) <= 1e-3 && found == matched_minima.end()){
	  cont_common++;
	  matched_minima.insert(p);
	  
	}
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
    
  NNG_query query;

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

    std::multiset<Sample_rep_with_energy*> selected_samples;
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
  knn.insert(sample2energy_map_samples.begin(), sample2energy_map_samples.end());

  double average = 0;
  std::cout<<"Distances :"<<std::endl;

  for(typename std::multiset<Sample_rep_with_energy*>::iterator 
	it = sample2energy_map_probes.begin(); it != sample2energy_map_probes.end(); it++)
    {
      Sample_rep_with_energy* p = knn(*it);
      average += dist(*it, p);
      std::cout<<"Distance :"<<dist(*it, p)<<std::endl;
    }
  average /= sample2energy_map_probes.size();
  std::cout << "Average shortest distance: " << average << std::endl;
   



  
  return 0;
}
