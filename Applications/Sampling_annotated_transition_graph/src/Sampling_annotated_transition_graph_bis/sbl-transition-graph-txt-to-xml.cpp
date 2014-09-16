#include <boost/tuple/tuple.hpp>
#include <boost/program_options.hpp>
#include <SBL/Models/Sample_manipulators.hpp>
#include <SBL/Models/Elevated_sample.hpp>
#include <SBL/CSB/Transition_graph_traits_with_edge_transitions.hpp>
// #include <SBL/IO/Transition_graph_serialize.hpp>
#include <SBL/IO/Hierarchical_serialization_xml_archive.hpp>
#include <boost/graph/adj_list_serialize.hpp>
#include <boost/serialization/list.hpp>

//Types
typedef double                                     NT;
typedef SBL::Models::T_Sample_as_point_d<NT>       Sample;
typedef SBL::Models::T_Elevated_sample<Sample>     EL_sample;
typedef Sample*                                    Sample_rep;
typedef EL_sample*                                 EL_sample_rep;

typedef SBL::CSB::T_Transition_graph_traits_with_edge_transitions<EL_sample_rep, double> Transition_graph_traits;
typedef Transition_graph_traits::Graph                                                   Transition_graph;

struct Options
{
  bool help;

  std::string graph_fn;
  std::string energies_minima_fn;
  std::string energies_transitions_fn;
  std::string minima_fn;
  std::string transitions_fn;
  std::string output_fn;
  bool        discard_loops;
  
  inline Options(void)
    : help(false),
      graph_fn(""),
      energies_minima_fn(""),
      energies_transitions_fn(""),
      minima_fn(""),
      transitions_fn(""),
      output_fn("output_transition_graph.xml"),
      discard_loops(false)
  {
  }
};

void parse_command_line(int argc, char *argv[], Options& options)
{
  boost::program_options::options_description description("Options");

  description.add_options()
    ("help,h", boost::program_options::value<bool>(&options.help)->implicit_value(true)->default_value(false), "Print this help message")
    ("graph,g", boost::program_options::value<std::string>(&options.graph_fn), "List of transitions between minima (Mandatory)")
    ("energies-minima,e", boost::program_options::value<std::string>(&options.energies_minima_fn), "List of energies by minimum (Optional)")
    ("energies-transition-states,E", boost::program_options::value<std::string>(&options.energies_transitions_fn), "List of energies by transition state (Optional)")
    ("minima,m", boost::program_options::value<std::string>(&options.minima_fn), "Conformation ensemble of minima (Optional)")
    ("transition-states,t", boost::program_options::value<std::string>(&options.transitions_fn), "Conformation ensemble of transitions (Optional)")
    ("output-filename,o", boost::program_options::value<std::string>(&options.output_fn), "Name of the output XML file containing the transition graph.")
    ("discard-loops,d", boost::program_options::value<bool>(&options.discard_loops)->default_value(false)->implicit_value(true), "Discard all the transition states incident to only one minimum.");

  boost::program_options::variables_map vm; 
  boost::program_options::store(boost::program_options::parse_command_line(argc, argv, description), vm);
  boost::program_options::notify(vm);

  if(options.help)
    {
      std::cout << description << std::endl;
      exit(EXIT_SUCCESS);
    }
} 

template <class OutputIterator>
OutputIterator load_graph(const std::string& file_name, OutputIterator out)
{
  std::ifstream in(file_name.c_str());
  assert(in.is_open());
  while(!in.eof())
    {
      unsigned i, j;
      in >> i;
      if(in.eof())
	continue;
      in >> j;
      if(in.eof())
	continue;
      *out = std::make_pair(i, j);
    }
  in.close();
  
  return out;
}

template <class OutputIterator>
OutputIterator load_energies(const std::string& file_name, OutputIterator out)
{
  std::ifstream in(file_name.c_str());
  assert(in.is_open());
  while(!in.eof())
    {
      NT energy;
      in >> energy;
      if(!in.eof())
	*out = energy;
    }
  in.close();
  
  return out;
}

template <class OutputIterator>
OutputIterator load_conformations(const std::string& file_name, OutputIterator out)
{
  std::ifstream in(file_name.c_str());
  assert(in.is_open());
  while(!in.eof())
    {
      EL_sample_rep s;
      SBL::Models::default_sample(s); 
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

template <class InputIterator>
unsigned get_number_of_vertices(InputIterator begin, InputIterator end)
{  
  std::set<unsigned> vertices;
  for(InputIterator it = begin; it != end; it++)
    {
      vertices.insert((*it).first);
      vertices.insert((*it).second);
    }
  return *vertices.rbegin() + 1;
}

void build_minima(unsigned n, const std::vector<NT>& energies, std::vector<EL_sample_rep>& samples, Transition_graph& G)
{
  for(unsigned i = 0; i < n; i++)
    {
      Transition_graph_traits::Minimum m;
      if(samples.empty())
	{
	  m = Transition_graph_traits::add_minimum(G);
	  SBL::Models::default_sample(G[m]); 
	}
      else
	{
	  SBL::Models::get_sample(samples[i]).set_height(energies[i]);
	  m = Transition_graph_traits::add_minimum(samples[i], G);
	}
      Transition_graph_traits::set_weight(G, m, 1./n);
    }
}

void build_transitions(const std::vector<std::pair<unsigned, unsigned> >& graph, 
		       const std::vector<NT>& energies, std::vector<EL_sample_rep>& samples, Transition_graph& G, bool discard_loops){

  for(unsigned i = 0; i < graph.size(); i++)
    if(!discard_loops || graph[i].first != graph[i].second)
      if(samples.empty())
	{
	  SBL::Models::default_sample(G[Transition_graph_traits::add_transition_state(graph[i].first, graph[i].second, G).first]);
	}
      else
	{
	  SBL::Models::get_sample(samples[i]).set_height(energies[i]);
	  Transition_graph_traits::add_transition_state(graph[i].first, graph[i].second, samples[i], G);
	}
}

void save_transition_graph(const std::string& filename, Transition_graph& G){

  std::ofstream out(filename.c_str());
  if(!out.is_open())
    {
      std::cerr << "Error: cannot open output file." << std::endl;
      exit(EXIT_FAILURE);
    }
  boost::archive::xml_oarchive* archive = new boost::archive::xml_oarchive(out);
  *archive << boost::serialization::make_nvp("transition_graph", G);
  delete archive;
  out.close();

}

int main(int argv, char** argc){

  Options options;
  parse_command_line(argv, argc, options);

  if(options.graph_fn.compare("") == 0)
    {
      std::cerr << "Error: Graph txt file is mandatory" << std::endl;
      return EXIT_FAILURE;
    }

  std::cout << "Loading the graph: " << options.graph_fn << std::endl;
  std::vector<std::pair<unsigned, unsigned> > graph;
  load_graph(options.graph_fn, std::back_inserter(graph));
  std::cout << graph.size() << " edges loaded" << std::endl;

  std::vector<NT> energies_minima;
  if(options.energies_minima_fn.compare("") != 0)
    {
      std::cout << "Loading minima energies: " << options.energies_minima_fn << std::endl;
      load_energies(options.energies_minima_fn, std::back_inserter(energies_minima));
      std::cout << energies_minima.size() << " energies loaded" << std::endl;
    }

  std::vector<NT> energies_transitions;
  if(options.energies_transitions_fn.compare("") != 0)
    {
      std::cout << "Loading transition states energies: " << options.energies_transitions_fn << std::endl;
      load_energies(options.energies_transitions_fn, std::back_inserter(energies_transitions));
      std::cout << energies_transitions.size() << " energies loaded" << std::endl;
    }

  std::vector<EL_sample_rep> minima;
  if(options.minima_fn.compare("") != 0)
    {
      std::cout << "Loading minima ensemble:" << options.minima_fn << std::endl;
      load_conformations(options.minima_fn, std::back_inserter(minima));
      std::cout << minima.size() << " minima loaded" << std::endl;
    }

  std::vector<EL_sample_rep> transitions;
  if(options.transitions_fn.compare("") != 0)
    {
      std::cout << "Loading transition states ensemble:" << options.transitions_fn << std::endl;
      load_conformations(options.transitions_fn, std::back_inserter(transitions));
      std::cout << transitions.size() << " transitions loaded" << std::endl;
    }

  Transition_graph G;
  std::cout << "Building vertices of the transition graph..." << std::endl;
  build_minima(get_number_of_vertices(graph.begin(), graph.end()), energies_minima, minima, G);
  std::cout << Transition_graph_traits::num_minima(G) << " minima in graph." << std::endl;
  std::cout << "Building edges of the transition graph..." << std::endl;
  build_transitions(graph, energies_transitions, transitions, G, options.discard_loops);
  std::cout << Transition_graph_traits::num_transition_states(G) << " transition states in graph." << std::endl;
  std::cout <<  (graph.size() - Transition_graph_traits::num_transition_states(G)) << " loop(s) discarded." << std::endl;


  std::cout << "Saving the transition graph..." << std::endl;
  save_transition_graph(options.output_fn, G);

  return 0;
 
}
