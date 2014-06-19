
#include <boost/tuple/tuple.hpp>
#include <Transition_graph_traits_with_edge_transitions.hpp>
#include <SBL/CADS/ANN_metric_space_proximity_tree.hpp>
#include <SBL/CADS/ANN_meta.hpp>
#include <SBL/IO/Hierarchical_serialization_xml_archive.hpp>
#include <boost/graph/adj_list_serialize.hpp>
#include <SBL/Applications/Landscape_explorer/Sample_generators.hpp>

//Types
typedef double NT;
typedef CGAL::Cartesian_d<NT>           Kernel_d;
typedef Kernel_d::Point_d               Sample;
typedef std::pair<Sample, double>       EL_sample; 
struct Energy_comparator{

  bool operator()(const EL_sample& s1, const EL_sample& s2){
    return (s1.second > s2.second);
  }

}
  std::map<EL_sample, int ,Energy_comparator>  Energy_order_set;

typedef T_BLN_quencher<EL_sample, NT>    Quencher;           

typedef SBL::CSB::T_Transition_graph_traits_with_edge_transitions<Sample_with_energy, double> Transition_graph_traits;
typedef Transition_graph_traits::Graph                                                        Transition_graph;

typedef SBL::IO::T_Hierarchial_serialization_xml_iarchive<EL_sample>                  EL_sample_archive;

struct Options
{

  std::bool quench;
  std::string samples_fn;
  std::string quenched_samples_fn;
  std::string reference_minima_fn;
  std::string reference_ts_fn;

  
};

struct Distance{
public:

  typedef Kernel_d::FT                                             FT;
  typedef Transition_graph_traits::Minimum                         Point;
  typedef SBL::CSB::T_Least_RMSD_cartesian<Sample, FT>             L_rmsd;
  
private:
  L_rmsd lrmsd;
  Transition_graph* graph;
  
public:

  inline Lrmsd_distance(Transition_graph* G = NULL)
    : graph(G)
  {
    assert(graph != NULL);
  }
  //computes the lrmsd distance btw to samples
  FT operator()(const Point& p1, const Point& p2)const{
    assert(graph != NULL);
    return lrmsd((*graph)[p1].first, (*graph)[p2].first);
  }
};


typedef SBL::CADS::T_ANN_metric_space_proximity_tree<Distance>     ANN_base;
typedef SBL::CADS::T_ANN_meta<ANN_base>                            ANN;

void parse_command_line(int argc, char *argv[], Options& options)
{
  boost::program_options::options_description description("Options");

  description.add_options()
    ("samples-filename,s", boost::program_options::value<std::string>(&options.samples_fn), "Input xml file containing the samples")
    ("reference_minima, m", boost::program_options::value<std::string>(&reference_minima_fn), "Input xml file containing the reference minima")
    ("reference_ts, t", boost::program_options::value<std::string>(&reference_ts_fn), "Input xml file containing the reference transition states")
    ;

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
OutputIterator load_quenched_samples(const std::string& file_name, OutputIterator out){
  
  std::ifstream in(file_name.c_str());
  EL_sample_archive* archive = new EL_sample_archive(in);
  std::copy(archive->get_data().begin(), archive->get_data().end(), out);
  delete archive;
  in.close();
  
  return out;
}

template <class OutputIterator>
OutputIterator compute_quenched_samples(std::vector<EL_sample>& samples, OutputIterator out){
  
  Quencher quench;
  for (unsigned i = 0; i < samples.size() ; i++){

    EL_sample quench_q = quench(samples[i]);

    typename Energy_order_samples_to_mass_set it = quenches_samples.find(quench_q);

    if (it != quenches_samples.end()){
      (it->second)++;
    }

    else{
      unsigned mass = 0; 
      out = std::make_pair(quench_q, mass)
	}
  }
  
  return out;
}


template <class OutputIterator>
OutputIterator load_sample_coordinates(const std::string& file_name, OutputIterator out){
  
  std::ifstream in(file_name.c_str());
  std::copy(std::istream_iterator<Sample>(in), std::istream_iterator<Sample>(), out);
  in.close();

  return out;
}

template <class OutputIterator>
OutputIterator load_reference_minima(const std::string& mins_file_name, OutputIterator out){

  std::vector<Sample> samples;
  std::vector<double> energies;

  std::ifstream in(mins_file_name.c_str());

  std::string filename;
  in >> filename;
  std::copy(std::istream_iterator<double>(in), 
	    std::istream_iterator<double>(), 
	    std::back_inserter(energies));
  in.close();

  load_sample_coordinates(filename, std::back_inserter(samples));

  assert(samples.size() == energies.size());
  for(unsigned i = 0; i < samples.size(); i++)
    *out = EL_sample(samples[i], energies[i].get<1>());
 
  return out;
}

template <class OutputIterator>
OutputIterator load_reference_transitions(const std::string& ts_file_name, OutputIterator out){

  std::vector<Sample> samples;
  std::vector<std::tuple<unsigned, unsigned, double> > energies;

  std::ifstream in(ts_file_name.c_str());

  std::string filename;
  in >> filename;
  std::copy(std::istream_iterator<boost::tuple<unsigned, unsigned, double> >(in), 
	    std::istream_iterator<boost::tuple<unsigned, unsigned, double>(), 
	    std::back_inserter(energies));
  in.close();

  load_sample_coordinates(filename, std::back_inserter(samples));

  assert(samples.size() == energies.size());
  for(unsigned i = 0; i < samples.size(); i++)
    *out = boost::make_tuple(EL_sample(samples[i], energies.get<2>()), energies[i].get<1>(), energies[i].get<2>());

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
  boost::archive::xml_oarchive* archive = new boost::xml_oarchive(out);
  *archive << boost::serialization::make_nvp("transition_graph", G);
  delete archive;
  out.close();

}


template <class MassContainer>
void calculate_mass_of_ref_minima(MassContainer& masses, Transition_graph& G){

  Distance dist(&G);
  ANN ann(dist);
  ann.insert(Transition_graph_traits::minima(G).first, Transition_graph_traits::minima(G).second);

  std::map<Transition_graph_traits::Minimum, unsigned> vertex_to_index_quenched_samples;


  for(unsigned i = 0; i < quenched_samples.size(); i++){

    Transition_graph_traits::Minimum ref_min = ann(quenched_samples[i]);
    masses[ref_min]+ = masses_quenched_samples[i];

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

int main(int argv, char** argc)
{
  std::vector<EL_sample> minima;
  load_reference_minima(options.reference_minima_fn, std::back_inserter(minima));

  std::vector<boost::tuple<EL_sample, Transition_graph_traits::Minimum, Transition_graph_traits::Minimum> > transitions;
  load_reference_transitions(options.reference_ts_fn, std::back_inserter(transitions));
  
  Transition_graph G;
  make_transition_graph(minima, transitions, G);

  Energy_order_samples_to_mass_map quenched_samples;

  compute_quenched_samples(std::back_inserter(quenched_samples));

  std::vector<unsigned> vertex_weights(Transition_graph_traits::num_minima(G), 0);
  calculate_mass_of_minima(masses, G);
  
  compute_subgraph_transition_graph(masses, G);

  save_transition_graph("new_transition_graph.xml", G);
 
}
