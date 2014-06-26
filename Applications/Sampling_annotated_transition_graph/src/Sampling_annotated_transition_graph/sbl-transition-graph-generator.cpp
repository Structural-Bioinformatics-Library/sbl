#include <CGAL/Cartesian_d.h>
#include <CGAL/Cartesian.h>
#include <SBL/Models/BLN_conformation.hpp>
#include <SBL/CSB/Least_RMSD_cartesian.hpp>
#include <boost/tuple/tuple.hpp>
#include <boost/program_options.hpp>
#include <SBL/CSB/Transition_graph_traits_with_edge_transitions.hpp>
#include <SBL/CADS/ANN_metric_space_proximity_tree.hpp>
#include <SBL/CADS/ANN_meta.hpp>
#include <boost/archive/binary_iarchive.hpp>
#include <SBL/IO/Hierarchical_serialization_xml_archive.hpp>
#include <boost/graph/adj_list_serialize.hpp>
#include <SBL/Models/BLN_quencher_with_unconstrained_optimization.hpp>
#include <SBL/Models/Elevated_sample.hpp>
#include <boost/progress.hpp>
#include "Energy_landscape_sample.hpp"

using namespace SBL;

//TODO: check the format of generated binary or txt files...

//Types
typedef double NT;
typedef CGAL::Cartesian_d<NT>           Kernel_d;

//typedef SBL::Models::T_Sample_as_point_d<NT>       Sample;
// typedef SBL::Models::T_Elevated_sample<Sample>       EL_sample;
typedef T_BLN_conformation<Kernel_d>                 Sample;
typedef T_EL_sample<Sample>                          EL_sample;
typedef Sample*                                      Sample_rep;
typedef EL_sample*                                   EL_sample_rep;

struct Energy_comparator{

  bool operator()(const EL_sample_rep& s1, const EL_sample_rep& s2){
    return (SBL::Models::get_sample(s1).get_height() > SBL::Models::get_sample(s2).get_height());
  }

};

typedef std::map<EL_sample_rep, int ,Energy_comparator>  Energy_order_samples_to_mass_map;


typedef SBL::CSB::T_Transition_graph_traits_with_edge_transitions<EL_sample_rep, double> Transition_graph_traits;
typedef Transition_graph_traits::Graph                                                        Transition_graph;

typedef SBL::IO::T_Hierarchical_serialization_xml_iarchive<EL_sample,
							   boost::archive::binary_iarchive>                  EL_sample_archive;

struct Options
{

  std::string samples_fn;
  std::string quenched_samples_fn;
  std::string reference_minima_fn;
  std::string reference_ts_fn;

  
};

struct Distance{
public:

  typedef Kernel_d::FT                                             FT;
  typedef EL_sample_rep                                            Point;
  typedef SBL::CSB::T_Least_RMSD_cartesian<EL_sample, FT>          L_rmsd;
  
private:
  L_rmsd lrmsd;
  
public:

  //computes the lrmsd distance btw to samples
  FT operator()(const Point& p1, const Point& p2)const{
    return lrmsd(SBL::Models::get_sample(p1), SBL::Models::get_sample(p2));
  }
};


typedef SBL::CADS::T_ANN_metric_space_proximity_tree<Distance>     ANN_base;
typedef SBL::CADS::T_ANN_meta<ANN_base>                            ANN;

void parse_command_line(int argc, char *argv[], Options& options)
{
  boost::program_options::options_description description("Options");

  description.add_options()
    ("samples-filename,s", boost::program_options::value<std::string>(&options.samples_fn), "Input xml file containing the samples")
    ("reference_minima,m", boost::program_options::value<std::string>(&options.reference_minima_fn), "Input xml file containing the reference minima")
    ("reference_ts,t", boost::program_options::value<std::string>(&options.reference_ts_fn), "Input xml file containing the reference transition states")
    ;

  boost::program_options::variables_map vm; 
  boost::program_options::store(boost::program_options::parse_command_line(argc, argv, description), vm);
  boost::program_options::notify(vm);



} 

template <class OutputIterator>
OutputIterator load_samples_from_xml(const std::string& file_name, OutputIterator out){
  
  std::ifstream sec_in(file_name.c_str(), std::ios::binary);
  EL_sample_archive::get_data(sec_in, out);
  sec_in.close();
  return out;
}

// template <class OutputIterator>
// OutputIterator load_samples_from_bin(const std::string& file_name, OutputIterator out){
  
//   std::ifstream sec_in(file_name.c_str());
//   std::ifstream in("fake.xml");
//   boost::iarchiveEL_sample_archive* archive = new EL_sample_archive(in, sec_in);
//   archive->get_data(out);
//   delete archive;
//   in.close();
//   sec_in.close();
  
//   return out;
// }
void compute_quenched_samples(std::vector<EL_sample_rep>& samples, Energy_order_samples_to_mass_map& quenched_samples){
  
  SBL::Models::BLN_quencher_with_unconstrained_optimization quench;
  
  for (unsigned i = 0; i < 100 ; i++){

    std::pair<bool, EL_sample_rep> quench_q = quench((EL_sample_rep)samples[i]);
    
    if(quench_q.first)
      {
	std::cout<<"quenched sample: "<<i<<std::endl;

	EL_sample_rep q = quench_q.second;
	//just for compiling
	// assert(false);
	// Energy_order_samples_to_mass_map quenches_samples;

	typename Energy_order_samples_to_mass_map::iterator it = quenched_samples.find(q);

	if (it != quenched_samples.end())
	  {
	    (it->second)++;
	  }

	else
	  {
	    unsigned mass = 0; 
	    quenched_samples.insert(std::make_pair(q, mass));
	  }

      }
  }
  
}


template <class OutputIterator>
OutputIterator load_sample_coordinates(const std::string& file_name, OutputIterator out){
  
  std::ifstream in(file_name.c_str());
  std::cout << file_name << std::endl;
  assert(in.is_open());
  while(!in.eof())
    {
      EL_sample_rep s;
      SBL::Models::make_sample(s);
      in >> (Sample&)SBL::Models::get_sample(s);
      if(in.eof())
	SBL::Models::delete_sample(s);
      else
	*out = s;
    }
  in.close();

  return out;
}

template <class OutputIterator>
OutputIterator load_reference_minima(const std::string& mins_file_name, OutputIterator out){

  std::vector<EL_sample_rep> samples;
  std::vector<double> energies;

  std::ifstream in(mins_file_name.c_str());

  std::string filename;
  in >> filename;
  std::copy(std::istream_iterator<double>(in), 
	    std::istream_iterator<double>(), 
	    std::back_inserter(energies));
  in.close();

  load_sample_coordinates(filename, std::back_inserter(samples));
  std::cout << samples.size() << " " << energies.size() << std::endl;
  assert(samples.size() == energies.size());
  for(unsigned i = 0; i < samples.size(); i++)
    {
      EL_sample_rep p = samples[i];
      SBL::Models::get_sample(p).set_height(energies[i]);
      *out = p;
    }
  
  return out;
}

struct Transition_path_entry
{
  unsigned i1;unsigned i2;double   e;
  friend inline std::istream&  operator>>(std::istream& in, Transition_path_entry& entry){in >> entry.i1 >> entry.i2 >> entry.e;return in;}
};

template <class OutputIterator>
OutputIterator load_reference_transitions(const std::string& ts_file_name, OutputIterator out){

  std::vector<EL_sample_rep> samples;

  std::vector<Transition_path_entry> energies;

  std::ifstream in(ts_file_name.c_str());

  std::string filename;
  in >> filename;
  std::copy(std::istream_iterator<Transition_path_entry>(in), 
	    std::istream_iterator<Transition_path_entry>(), 
	    std::back_inserter(energies));//energies.begin()
  in.close();

  load_sample_coordinates(filename, std::back_inserter(samples));

  assert(samples.size() == energies.size());
  for(unsigned i = 0; i < samples.size(); i++)
    {
      EL_sample_rep p = samples[i];
      SBL::Models::get_sample(p).set_height(energies[i].e);
      *out = boost::make_tuple(p, energies[i].i1, energies[i].i2);
    }

  return out;
 
}

template <class MinContainer, class TSContainer>
void make_transition_graph(MinContainer& mins, TSContainer& ts, Transition_graph& G){

  for(unsigned i = 0; i < mins.size(); i++)
    Transition_graph_traits::add_minimum(mins[i], G);

  for(unsigned i = 0; i < ts.size(); i++)
    Transition_graph_traits::add_transition_state(ts[i].get<0>(), ts[i].get<1>(), ts[i].get<2>(), G);
}

void save_transition_graph(const std::string& filename, const Transition_graph& G){

  std::ofstream out(filename.c_str());
  boost::archive::xml_oarchive* archive = new boost::archive::xml_oarchive(out);
  *archive << boost::serialization::make_nvp("transition_graph", G);
  delete archive;
  out.close();

}


template <class MassContainer, class MinimaContainer>
void calculate_mass_of_minima(MassContainer& masses, MinimaContainer& minima, Energy_order_samples_to_mass_map& quenched_samples){

  std::cout << "Making database for ann" << std::endl;
  Distance dist;
  ANN ann(dist);
  boost::progress_display show_progress(minima.size());
  for(typename MinimaContainer::iterator it = minima.begin(); it != minima.end(); it++)
    {
      ann.insert(*it);
      ++show_progress;
    }

  // std::map<EL_sample, unsigned> minimum_to_index_quenched_samples;

  // assert(0);
  // Energy_order_samples_to_mass_map quenched_samples;
  typename Energy_order_samples_to_mass_map::iterator it =  quenched_samples.begin();

  std::cout << "Attributing the masses" << std::endl;
    for(; it != quenched_samples.end(); it++){

      EL_sample_rep ref_min = ann(it->first);
      unsigned i = 0;
      while(i < minima.size() &&
	    (SBL::Models::get_sample(minima[i]) < SBL::Models::get_sample(ref_min) || 
	     SBL::Models::get_sample(ref_min) < SBL::Models::get_sample(minima[i])))
	i++;
      // assert(ELSampleConcept::get_sample(minima[i]) == ELSampleConcept::get_sample(ref_min));
      masses[i]+= it->second;
      
    }
}

template <class MassContainer>
void compute_subgraph_transition_graph(MassContainer& masses, Transition_graph& G){

  for(Transition_graph_traits::Minima_iterator it = Transition_graph_traits::minima(G).first;
      it != Transition_graph_traits::minima(G).second; it++)
    if(masses[*it] > 0)
      Transition_graph_traits::set_weight(G, *it, masses[*it]);
    else
      //removing a minimum consists on removing all incident transition states, then the minimum itself.
      Transition_graph_traits::remove_minimum(*it, G);
}

// void dump_subgraph_to_xml(){
//   std::string filename_ts_graph ="ts_graph.xml";
//   std::ofstream out_bin(filename_bin.c_str());

//   boost::archive::xml_oarchive* ar_ts = new boost::archive::binary_oarchive(out_ts);

// }

template <class InputIterator>
void experimental_compute_transition_graph_from_samples(InputIterator begin, InputIterator end, Transition_graph& G)
{
  std::cout << "Making database for ann" << std::endl;
  Distance dist;
  ANN query(dist);
  Nearest_neighbors_graph nng;
  Nearest_neighbors_graph_builder nng_builder;
  boost::progress_display show_progress(std::distance(begin, end));
  for(typename MinimaContainer::iterator it = minima.begin(); it != minima.end(); it++)
    {
      ann.insert(*it);
      ++show_progress;
    }



  SBL::Models::BLN_quencher_with_unconstrained_optimization quench;
  
  for (unsigned i = 0; i < 100 ; i++){

    std::pair<bool, EL_sample_rep> quench_q = quench((EL_sample_rep)samples[i]);
    
    if(quench_q.first)
      {
	std::cout<<"quenched sample: "<<i<<std::endl;

	EL_sample_rep q = quench_q.second;
	//just for compiling
	// assert(false);
	// Energy_order_samples_to_mass_map quenches_samples;

	typename Energy_order_samples_to_mass_map::iterator it = quenched_samples.find(q);

	if (it != quenched_samples.end())
	  {
	    (it->second)++;
	  }

	else
	  {
	    unsigned mass = 0; 
	    quenched_samples.insert(std::make_pair(q, mass));
	  }

      }
  }

}



int main(int argv, char** argc){

  Options options;
  parse_command_line(argv, argc, options);

  Energy_order_samples_to_mass_map quenched_samples;
  std::cout << "Loading the samples" << std::endl;
  //samples to load here
  std::vector<EL_sample_rep> loaded_samples;
  load_samples_from_xml(options.samples_fn, std::back_inserter(loaded_samples));

  std::cout << "Quenching the samples" << std::endl;

  compute_quenched_samples(loaded_samples, quenched_samples);
  std::cout<<"Loaded "<<loaded_samples.size()<<" samples"<<std::endl;

  std::vector<EL_sample_rep> minima;
  if(options.reference_minima_fn.size() > 0)
    {
      std::cout << "Loading the reference minima" << std::endl;
      load_reference_minima(options.reference_minima_fn, std::back_inserter(minima));
    }

  std::vector<boost::tuple<EL_sample_rep, Transition_graph_traits::Minimum, Transition_graph_traits::Minimum> > transitions;
  if(options.reference_ts_fn.size() > 0)
    {
      std::cout << "Loading the reference transitions" << std::endl;
      load_reference_transitions(options.reference_ts_fn, std::back_inserter(transitions));
    }

  std::cout << "Making the Transition Graph" << std::endl;
  Transition_graph G;
  make_transition_graph(minima, transitions, G);

  // Energy_order_samples_to_mass_map quenched_samples;

  // //samples to load here
  // std::vector<EL_sample> loaded_samples;
  // load_samples_from_xml(options.samples_fn, std::back_inserter(loaded_samples));


  // compute_quenched_samples(loaded_samples, quenched_samples);

  std::cout << "Computing the mass of minima" << std::endl;
   std::vector<unsigned> minima_weights(minima.size(), 0);
  calculate_mass_of_minima(minima_weights, minima, quenched_samples);
  
  std::cout << "Computing the Transition subgraph" << std::endl;
  compute_subgraph_transition_graph(minima_weights, G);

  std::cout << "Saving the Transition subgraph" << std::endl;
  save_transition_graph("new_transition_graph.xml", G);
 
}
