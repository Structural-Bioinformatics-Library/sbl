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
#include <boost/graph/subgraph.hpp>
#include <boost/graph/adj_list_serialize.hpp>
#include "Energy_landscape_sample.hpp"
#include "SBL/GT/Betti_numbers_1_tmp.hpp"
using namespace SBL;

//TODO: check the format of generated binary or txt files...

//Types
typedef double NT;
typedef CGAL::Cartesian_d<NT>           Kernel_d;
typedef Kernel_d::Point_d               Sample;
typedef T_BLN_conformation<Kernel_d>      Sample_rep; 

typedef T_EL_sample<Sample_rep>*          EL_sample;

struct Energy_comparator{

  bool operator()(const EL_sample& s1, const EL_sample& s2){
    return (s1->get_energy() > s2->get_energy());
  }

};



typedef SBL::CSB::T_Transition_graph_traits_with_edge_transitions<EL_sample, double> Transition_graph_traits;
typedef Transition_graph_traits::Graph                                                        Transition_graph;
typedef SBL::GT::T_Betti_numbers_1<Transition_graph>                        Betti_numbers_1;


typedef SBL::CADS::Union_find_default            Union_find;
typedef boost::graph_traits<Transition_graph>    Graph_traits;
typedef Graph_traits::vertex_descriptor Vertex;
typedef Graph_traits::vertex_iterator   Vertices_iterator;
typedef Graph_traits::edge_iterator     Edges_iterator;


typedef SBL::IO::T_Hierarchical_serialization_xml_iarchive<T_EL_sample<Sample_rep>,
							   boost::archive::binary_iarchive>                  EL_sample_archive;

struct Options
{

  std::string reference_minima_fn;
  std::string reference_ts_fn;

  
};

struct Distance{
public:

  typedef Kernel_d::FT                                             FT;
  typedef EL_sample                                                Point;
  typedef SBL::CSB::T_Least_RMSD_cartesian<Sample, FT>             L_rmsd;
  
private:
  L_rmsd lrmsd;
  
public:

  //computes the lrmsd distance btw to samples
  FT operator()(const Point& p1, const Point& p2)const{
    return lrmsd(ELSampleConcept::get_sample(p1).get_point(), 
		 ELSampleConcept::get_sample(p2).get_point());
  }
};


typedef SBL::CADS::T_ANN_metric_space_proximity_tree<Distance>     ANN_base;
typedef SBL::CADS::T_ANN_meta<ANN_base>                            ANN;

void parse_command_line(int argc, char *argv[], Options& options)
{
  boost::program_options::options_description description("Options");

  description.add_options()
    ("reference_minima,m", boost::program_options::value<std::string>(&options.reference_minima_fn), "Input xml file containing the reference minima")
    ("reference_ts,t", boost::program_options::value<std::string>(&options.reference_ts_fn), "Input xml file containing the reference transition states")
    ;

  boost::program_options::variables_map vm; 
  boost::program_options::store(boost::program_options::parse_command_line(argc, argv, description), vm);
  boost::program_options::notify(vm);



} 
template <class OutputIterator>
OutputIterator load_sample_coordinates(const std::string& file_name, OutputIterator out){
  
  std::ifstream in(file_name.c_str());
  std::cout << file_name << std::endl;
  assert(in.is_open());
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
  std::cout << samples.size() << " " << energies.size() << std::endl;
  assert(samples.size() == energies.size());
  for(unsigned i = 0; i < samples.size(); i++)
    {
      EL_sample p;
      ELSampleConcept::default_sample(p);
      ELSampleConcept::make_sample(samples[i], p);
      ELSampleConcept::get_sample(p).set_energy(energies[i]);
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

  std::vector<Sample> samples;

  std::vector<Transition_path_entry> energies;

  std::ifstream in(ts_file_name.c_str());

  std::string filename;
  in >> filename;
  std::copy(std::istream_iterator<Transition_path_entry>(in), 
	    std::istream_iterator<Transition_path_entry>(), 
	    std::back_inserter(energies));
  in.close();

  load_sample_coordinates(filename, std::back_inserter(samples));

  assert(samples.size() == energies.size());
  for(unsigned i = 0; i < samples.size(); i++)
    {
      EL_sample p;
      ELSampleConcept::default_sample(p);
      ELSampleConcept::make_sample(samples[i], p);
      ELSampleConcept::get_sample(p).set_energy(energies[i].e);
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



int main(int argv, char** argc){

  Options options;
  parse_command_line(argv, argc, options);

  std::vector<EL_sample> minima;
  if(options.reference_minima_fn.size() > 0)
    load_reference_minima(options.reference_minima_fn, std::back_inserter(minima));

  std::vector<boost::tuple<EL_sample, Transition_graph_traits::Minimum, Transition_graph_traits::Minimum> > transitions;
  if(options.reference_ts_fn.size() > 0)
    load_reference_transitions(options.reference_ts_fn, std::back_inserter(transitions));
  
  Transition_graph G;
  make_transition_graph(minima, transitions, G);
  Betti_numbers_1 betti;
  // Betti_numbers_1::result_type res = betti(G);
  std::vector<unsigned> ccs;
  Betti_numbers_1::result_type res = betti(G,std::back_inserter(ccs));

  //std::cout << "Nb of connected components "  << res.get<0>() << " and number of cycles:  " << res.get<1>() << std::endl;

  for (unsigned i = 0; i < ccs.size(); i++)
    std::cout<<ccs[i] <<" ";
  std::cout<<std::endl;

  Union_find union_find;
  for(Vertices_iterator it = boost::vertices(G).first; it != boost::vertices(G).second; it++)
    union_find.make_set();
  for(Edges_iterator it = boost::edges(G).first; it != boost::edges(G).second; it++)
    union_find.union_sets(union_find[boost::source(*it, G)], union_find[boost::target(*it, G)]);
  
  
  for(Union_find::Leaders_iterator it = union_find.leaders_begin(); it != union_find.leaders_end(); it++)
    {
      Transition_graph subgraph;
      std::map<Vertex, Vertex> vertices;
      for(Union_find::Independent_set_iterator jt = union_find.independent_set_begin(*it); jt != union_find.independent_set_end(*it); jt++)
	vertices.insert(std::make_pair((*jt)->get_union_find_index(), boost::add_vertex(subgraph)));
      unsigned nb_edges =  0 ;
      for(Edges_iterator jt = boost::edges(G).first; jt != boost::edges(G).second; jt++)
	if(vertices.find(boost::source(*jt, G)) != vertices.end() &&
	   vertices.find(boost::target(*jt, G)) != vertices.end()){
	  boost::add_edge(vertices.find(boost::source(*jt, G))->second, vertices.find(boost::target(*jt, G))->second, subgraph);
	  nb_edges++;
	}
      
      //std::cout << betti(subgraph).get<1>() << " cycles for cc of size " <<
      std::cout<<union_find.get_size_of_independent_set(*it) <<"nb of edges: "<<nb_edges<< std::endl;
    }
  

}
