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
#include <BLN/BLN_toolbox.hpp>
#include <SBL/Models/Elevated_sample.hpp>
#include <boost/progress.hpp>
#include <boost/graph/subgraph.hpp>
#include "Energy_landscape_sample.hpp"
#include <SBL/IO/Transition_graph_serialize.hpp>

using namespace SBL;

//TODO: check the format of generated binary or txt files...

//Types
typedef double NT;
typedef CGAL::Cartesian_d<NT>           Kernel_d;

typedef SBL::Models::T_Sample_as_point_d<NT>       Sample;
typedef SBL::Models::T_Elevated_sample<Sample>       EL_sample;
// typedef T_BLN_conformation<Kernel_d>                 Sample;
// typedef T_EL_sample<Sample>                          EL_sample;
typedef Sample*                                      Sample_rep;
typedef EL_sample*                                   EL_sample_rep;

struct Energy_comparator{

  bool operator()(const EL_sample_rep& s1, const EL_sample_rep& s2){
    return (SBL::Models::get_sample(s1).get_height() + 0.01 < SBL::Models::get_sample(s2).get_height());
  }

};

typedef std::map<EL_sample_rep, int ,Energy_comparator>  Energy_order_samples_to_mass_map;


typedef SBL::CSB::T_Transition_graph_traits_with_edge_transitions<EL_sample_rep, int> Transition_graph_traits;
// typedef SBL::CSB::T_Transition_graph_traits_with_edge_transitions<EL_sample_rep, int, boost::listS, boost::listS> Transition_graph_traits;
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
  typedef SBL::CSB::T_Least_RMSD_cartesian<EL_sample>              L_rmsd;
  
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
    ("samples-filename,s", boost::program_options::value<std::string>(&options.samples_fn)->default_value(""), "Input binary file containing the samples")
    ("reference_minima,m", boost::program_options::value<std::string>(&options.reference_minima_fn)->default_value(""), "Input plain txt file containing on the first line the name of the file containing the conformations and the energies starting from the second line")
    ("reference_ts,t", boost::program_options::value<std::string>(&options.reference_ts_fn)->default_value(""), "Input plain txt file containing on the first line the name of the file containing the conformations and the indices of the minima the saddle point links and energies of the saddle starting from the second line")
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
  
  T_BLN_toolbox<> bln_toolbox;
  SBL::Models::BLN_quencher_with_unconstrained_optimization quench;
  
  //  for (unsigned i = 0; i < 100 ; i++){
  for (unsigned i = 0; i < samples.size() ; i++){

    std::pair<bool, EL_sample_rep> quench_q = quench((EL_sample_rep)samples[i]);
    
    if(quench_q.first)
      {
	std::cout<<"quenched sample: "<<i<<std::endl;

	EL_sample_rep q = quench_q.second;
	double* coords = new double[SBL::Models::get_sample(quench_q.second).dimension()];
	for(unsigned j = 0; j < SBL::Models::get_sample(quench_q.second).dimension(); j++)
	  coords[j] = SBL::Models::get_sample(quench_q.second)[j];
	SBL::Models::get_sample(quench_q.second).set_height(bln_toolbox.get_energy_c(coords));
	delete coords;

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

  std::vector<typename Transition_graph_traits::Minimum> vertices;
  for(unsigned i = 0; i < mins.size(); i++)
    vertices.push_back(Transition_graph_traits::add_minimum(mins[i], G));

  for(unsigned i = 0; i < ts.size(); i++)
    {
      if(SBL::Models::get_sample(Transition_graph_traits::get_sample(G, vertices[ts[i].get<1>()])).get_height() >=
	 SBL::Models::get_sample(ts[i].get<0>()).get_height())
	std::cerr << "WARNING: transition state under minimum !!! (" 
		  << vertices[ts[i].get<1>()] << ", " 
		  << SBL::Models::get_sample(Transition_graph_traits::get_sample(G, vertices[ts[i].get<1>()])).get_height()
		  << ") AND (" 
		  << vertices[ts[i].get<2>()] << ", " 
		  << SBL::Models::get_sample(Transition_graph_traits::get_sample(G, vertices[ts[i].get<2>()])).get_height()
		  << ") JOINED AT "
		  << SBL::Models::get_sample(ts[i].get<0>()).get_height() << std::endl;
      std::cerr << "Not inserting this transition state !!!"  << std::endl;
      else
	Transition_graph_traits::add_transition_state(vertices[ts[i].get<1>()], vertices[ts[i].get<2>()], ts[i].get<0>(), G);
    }
}

void save_transition_graph(const std::string& filename, Transition_graph& G){

  std::ofstream out(filename.c_str());
  boost::archive::xml_oarchive* archive = new boost::archive::xml_oarchive(out);
  *archive << boost::serialization::make_nvp("transition_graph", G);
  // SBL::IO::save<EL_sample_rep, int, boost::vecS, boost::vecS>(*archive, G);
  // SBL::IO::save<EL_sample_rep, int, boost::listS, boost::listS>(*archive, G);
  delete archive;
  out.close();

}

void calculate_mass_of_minima(Transition_graph& G, Energy_order_samples_to_mass_map& quenched_samples){

  std::cout << "Making database for ann" << std::endl;
  Distance dist;
  ANN ann(dist, 1);
  boost::progress_display show_progress(Transition_graph_traits::num_minima(G));
  for(Transition_graph_traits::Minima_iterator it = Transition_graph_traits::minima(G).first; 
      it != Transition_graph_traits::minima(G).second; it++)
    {
      ann.insert(Transition_graph_traits::get_sample(G, *it));
      ++show_progress;
    }

  // std::map<EL_sample, unsigned> minimum_to_index_quenched_samples;

  // assert(0);
  // Energy_order_samples_to_mass_map quenched_samples;

  std::cout << "number of quenched samples: " << quenched_samples.size() << std::endl;

  typename Energy_order_samples_to_mass_map::iterator it =  quenched_samples.begin();
  for(; it != quenched_samples.end(); it++)
    {
      
      std::cout << "looking ref minimum of sample with energy: " <<  SBL::Models::get_sample((*it).first).get_height() << std::endl;
      EL_sample_rep ref_min = ann(it->first);
      std::cout << "found ref of energy: " <<  SBL::Models::get_sample(ref_min).get_height() << std::endl;
      Transition_graph_traits::Minima_iterator jt = Transition_graph_traits::minima(G).first;
      while(jt != Transition_graph_traits::minima(G).second &&
	    (SBL::Models::get_sample(Transition_graph_traits::get_sample(G, *jt)) < SBL::Models::get_sample(ref_min) || 
	     SBL::Models::get_sample(ref_min) < SBL::Models::get_sample(Transition_graph_traits::get_sample(G, *jt))))
	jt++;
      if(jt != Transition_graph_traits::minima(G).second)
	Transition_graph_traits::set_weight(G, *jt, Transition_graph_traits::get_weight(G, *jt) + 1);
      
    }
}

void compute_subgraph_transition_graph(Transition_graph& G){

  Transition_graph_traits::Minima_iterator it = Transition_graph_traits::minima(G).first;
  while(it != Transition_graph_traits::minima(G).second)
    if(Transition_graph_traits::get_weight(G, *it) == 0)
      {
	Transition_graph_traits::Minima_iterator last = it;
	it++;
	Transition_graph_traits::remove_minimum(*last, G);
      }
    else
      it++;
}

void dump_stats_on_tg(Transition_graph& G)
{

  std::cout << "Input Transition graph: "<< Transition_graph_traits::num_minima(G) << " " << Transition_graph_traits::num_transition_states(G) << std::endl;

  std::map<Transition_graph_traits::Minimum, std::vector<double> > bananas;
  std::vector<double> distances;
  unsigned nb_bananas = 0;

  for(Transition_graph_traits::Transition_states_iterator 
	it = Transition_graph_traits::transition_states(G).first; it != Transition_graph_traits::transition_states(G).second; it++)
    {
      std::pair<Transition_graph_traits::Minimum, Transition_graph_traits::Minimum> 
	incident_minima = Transition_graph_traits::minima(*it, G);
      if(incident_minima.first == incident_minima.second)
	{
	  nb_bananas++;
	  std::map<Transition_graph_traits::Minimum, std::vector<double> >::iterator find = bananas.find(incident_minima.first);
	  if(find == bananas.end())
	    find = bananas.insert(std::make_pair(incident_minima.first, std::vector<double>())).first;
	  EL_sample_rep saddle = Transition_graph_traits::get_sample(G, *it);
	  
	  EL_sample_rep min = Transition_graph_traits::get_sample(G, incident_minima.first);

	  find->second.push_back(Distance()(saddle, min));
	  distances.push_back(find->second.back());
	}
    }

  std::cout << "Number of bananas: " << nb_bananas << std::endl;
  std::cout << "Number of minima with bananas: " << bananas.size() << std::endl;
  if (distances.size() != 0){
  std::sort(distances.begin(), distances.end());
  
  std::cout << "min / median / max distances saddle-min in bananas: " << distances.front() << " " << distances[distances.size() / 2] << " " << distances.back() << std::endl;
  
  unsigned min, median, max;
  unsigned i = 0;
  for(std::map<Transition_graph_traits::Minimum, std::vector<double> >::iterator it = bananas.begin(); it != bananas.end(); it++, i++)
    if(it == bananas.begin())
      {
	min = it->second.size();
	max = it->second.size();
      }
    else 
      {
	if(min > it->second.size())
	  min = it->second.size();
	if(max < it->second.size())
	  max = it->second.size();
	if(i == bananas.size() / 2)
	  median = it->second.size();
      }
      
  
  std::cout << "min / median / max nb bananas per minimum with bananas: " << min << " " << median << " " << max << std::endl;

  }
  std::cout << "dumping distances to incident saddles into a file" << std::endl;
  std::ofstream out("distances_mins_to_saddles.txt");
  for(Transition_graph_traits::Minima_iterator 
	it = Transition_graph_traits::minima(G).first; it != Transition_graph_traits::minima(G).second; it++)
    if(Transition_graph_traits::get_sample(G, *it)->get_height() < -104)
      {

	out << std::setprecision(3);
	double energy_min = Transition_graph_traits::get_sample(G, *it)->get_height() ;
	std::map<double, EL_sample_rep> distances;
	std::map<double, double> delta_energies_to_distances;

	unsigned index = *it;
	index++;
	boost::format name("deltaE_min%s.txt");
	name % index;
	std::set<double> delta_energies;
	  
	out << index << " & " <<std::distance(Transition_graph_traits::transition_states(*it, G).first,Transition_graph_traits::transition_states(*it, G).second)<<" ";
	for(Transition_graph_traits::Incident_transition_states_iterator 
	      jt = Transition_graph_traits::transition_states(*it, G).first; jt != Transition_graph_traits::transition_states(*it, G).second; jt++){
	  distances.insert(std::make_pair(Distance()(Transition_graph_traits::get_sample(G, *it), 
						     Transition_graph_traits::get_sample(G, *jt)),
					  Transition_graph_traits::get_sample(G, *jt)));
	  delta_energies.insert(Transition_graph_traits::get_sample(G, *jt)->get_height() - energy_min);
	  delta_energies_to_distances.insert(std::make_pair(Transition_graph_traits::get_sample(G, *jt)->get_height() - energy_min,
							    Distance()(Transition_graph_traits::get_sample(G, *it), 
								       Transition_graph_traits::get_sample(G, *jt))));

	}
	
	out << "& (" << distances.begin()->first << ", " << distances.begin()->second->get_height()- energy_min << ") ";
	std::map<double, EL_sample_rep>::const_iterator median_dist = distances.begin();
	std::advance(median_dist, distances.size() / 2);
	out << "& (" << median_dist->first << ", " << median_dist->second->get_height()- energy_min << ") ";
	out << "& (" << distances.rbegin()->first << ", " << distances.rbegin()->second->get_height()- energy_min << ") ";
	out << "& (" << delta_energies_to_distances.begin()->first << ", " << delta_energies_to_distances.begin()->second << ") ";
	std::map<double, double>::const_iterator median_delta_energy = delta_energies_to_distances.begin();
	std::advance(median_delta_energy, delta_energies_to_distances.size() / 2);
	out << "& (" << median_delta_energy->first << ", " << median_delta_energy->second << ") ";
	out << "& (" << delta_energies_to_distances.rbegin()->first << ", " << delta_energies_to_distances.rbegin()->second << ") "<<"\\\\";

	out << std::endl<<"\\hline"<<std::endl;

	std::ofstream out_delta(name.str().c_str());
	std::copy(delta_energies.begin() , delta_energies.end(), std::ostream_iterator<double>(out_delta, " "));
	out_delta.close();


      }
  out.close();


}

template <class InputIterator>
void compute_minimal_subgraph_connecting_vertices(InputIterator begin, InputIterator end, Transition_graph& G)
{

}

// void dump_subgraph_to_xml(){
//   std::string filename_ts_graph ="ts_graph.xml";
//   std::ofstream out_bin(filename_bin.c_str());

//   boost::archive::xml_oarchive* ar_ts = new boost::archive::binary_oarchive(out_ts);

// }

int main(int argv, char** argc){

  Options options;
  parse_command_line(argv, argc, options);

  std::vector<EL_sample_rep> minima;
  if(options.reference_minima_fn.size() > 0)
    {
      std::cout << "Loading the reference minima" << std::endl;
      load_reference_minima(options.reference_minima_fn, std::back_inserter(minima));
    }

  std::vector<boost::tuple<EL_sample_rep, unsigned, unsigned> > transitions;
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

  dump_stats_on_tg(G);
  if (options.samples_fn == "") {
    //    save_transition_graph("all_transition_graph.xml", G);
    return 0;
  }
  
  Energy_order_samples_to_mass_map quenched_samples;
  std::cout << "Loading the samples" << std::endl;
  //samples to load here
  std::vector<EL_sample_rep> loaded_samples;
  load_samples_from_xml(options.samples_fn, std::back_inserter(loaded_samples));

  std::cout << "Quenching the samples" << std::endl;

  compute_quenched_samples(loaded_samples, quenched_samples);
  std::cout<<"Loaded "<<loaded_samples.size()<<" samples"<<std::endl;

  std::cout << "Computing the mass of minima" << std::endl;
  calculate_mass_of_minima(G, quenched_samples);
  
  std::cout << "Computing the Transition subgraph" << std::endl;
  compute_subgraph_transition_graph(G);
  std::cout << "Output Transition graph: "<< Transition_graph_traits::num_minima(G) << " " << Transition_graph_traits::num_transition_states(G) << std::endl;
  std::cout << "Saving the Transition subgraph" << std::endl;
  save_transition_graph("new_transition_graph.xml", G);
 
}
