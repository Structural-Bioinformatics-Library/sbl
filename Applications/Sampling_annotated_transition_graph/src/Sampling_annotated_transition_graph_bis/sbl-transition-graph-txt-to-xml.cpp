#include <boost/tuple/tuple.hpp>
#include <boost/program_options.hpp>
#include <SBL/Models/Sample_manipulators.hpp>
#include <SBL/Models/Elevated_sample.hpp>
#include <SBL/CSB/Transition_graph_traits_with_edge_transitions.hpp>
#include <SBL/IO/Transition_graph_serialize.hpp>
#include <SBL/IO/Hierarchical_serialization_xml_archive.hpp>
#include <boost/graph/adj_list_serialize.hpp>
#include <boost/serialization/list.hpp>

//Types
typedef double                                     NT;
typedef SBL::Models::T_Sample_as_point_d<NT>       Sample;
typedef SBL::Models::T_Elevated_sample<Sample>     EL_sample;
typedef Sample*                                    Sample_rep;
typedef EL_sample*                                 EL_sample_rep;

typedef SBL::CSB::T_Transition_graph_traits_with_edge_transitions<EL_sample_rep, int> Transition_graph_traits;
typedef Transition_graph_traits::Graph                                                Transition_graph;

struct Options
{
  bool help;

  std::string energies_minima_fn;
  std::string energies_transitions_fn;
  std::string minima_fn;
  std::string transitions_fn;
  std::string output_fn;
  
  inline Options(void)
    : help(false),
      energies_minima_fn(""),
      energies_transitions_fn(""),
      minima_fn(""),
      transitions_fn(""),
      output_fn("output_transition_graph.xml")
  {
  }
};

void parse_command_line(int argc, char *argv[], Options& options)
{
  boost::program_options::options_description description("Options");

  description.add_options()
    ("help,h", boost::program_options::value<bool>(&options.help)->implicit_value(true)->default_value(false), "Print this help message")
    ("energies-minima,e", boost::program_options::value<std::string>(&options.energies_minima_fn), "List of energies by minimum (Mandatory)")
    ("energies-transition-states,E", boost::program_options::value<std::string>(&options.energies_transitions_fn), "List of energies by transition state (Mandatory)")
    ("minima,m", boost::program_options::value<std::string>(&options.minima_fn), "Conformation ensemble of minima (Optional)")
    ("transition-states,t", boost::program_options::value<std::string>(&options.transitions_fn), "Conformation ensemble of transitions (Optional)")
    ("output-filename,o", boost::program_options::value<std::string>(&options.output_fn), "Name of the output XML file containing the transition graph.");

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
OutputIterator load_conformations(const std::string& file_name, OutputIterator out)
{
  std::ifstream in(file_name.c_str());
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
OutputIterator load_energies_of_minima(const std::string& file_name, OutputIterator out)
{
  std::ifstream in(file_name.c_str());
  assert(in.is_open());
  while(!in.eof())
    {
      NT energy;
      //skip the first line if it was not an energy
      try
	{
	  in >> energy;
	}
      catch(std::exception e)
	{
	  std::string line;
	  std::getline(in, line);
	}
      if(!in.eof())
	*out = energy;
    }
  in.close();
  
  return out;
}

template <class OutputIterator>
OutputIterator load_energies_of_transitions(const std::string& file_name, OutputIterator out)
{
  std::ifstream in(file_name.c_str());
  assert(in.is_open());
  while(!in.eof())
    {
      NT energy;
      unsigned i, j;
      //skip the first line if it was not an energy with its two minima
      try
	{
	  in >> i;
	  in >> j;
	  in >> energy;
	}
      catch(std::exception e)
	{
	  std::string line;
	  std::getline(in, line);
	}
      if(!in.eof())
	*out = boost::make_tuple(i, j, energy);
    }
  in.close();
  
  return out;
}

void build_minima(const std::vector<NT>& energies, std::vector<EL_sample_rep>& samples, Transition_graph& G){

  for(unsigned i = 0; i < energies.size(); i++)
    if(samples.empty())
      Transition_graph_traits::add_minimum(G);
    else
      {
	SBL::Models::get_sample(samples[i]).set_height(energies[i]);
	Transition_graph_traits::add_minimum(samples[i], G);
      }
}

void build_transitions(const std::vector<boost::tuple<unsigned, unsigned, NT> >& energies, std::vector<EL_sample_rep>& samples, Transition_graph& G){

  for(unsigned i = 0; i < energies.size(); i++)
    if(samples.empty())
      Transition_graph_traits::add_transition_state(energies[i].get<0>(), energies[i].get<1>(), G);
    else
      {
	SBL::Models::get_sample(samples[i]).set_height(energies[i].get<2>());
	Transition_graph_traits::add_transition_state(energies[i].get<0>(), energies[i].get<1>(), samples[i], G);
      }
}

void save_transition_graph(const std::string& filename, Transition_graph& G){

  std::ofstream out(filename.c_str());
  boost::archive::xml_oarchive* archive = new boost::archive::xml_oarchive(out);
  *archive << boost::serialization::make_nvp("transition_graph", G);
  delete archive;
  out.close();

}

int main(int argv, char** argc){

  Options options;
  parse_command_line(argv, argc, options);

  if(options.energies_minima_fn.compare("") == 0)
    {
      std::cerr << "Error: File listing the energies for the minima is mandatory" << std::endl;
      return EXIT_FAILURE;
    }

  if(options.energies_transitions_fn.compare("") == 0)
    {
      std::cerr << "Error: File listing the energies for the transition states is mandatory" << std::endl;
      return EXIT_FAILURE;
    }

  std::cout << "Loading minima energies..." << std::endl;
  std::vector<NT> energies_minima;
  load_energies_of_minima(options.energies_minima_fn, std::back_inserter(energies_minima));
  std::cout << energies_minima.size() << "energies loaded" << std::endl;

  std::cout << "Loading transition states energies..." << std::endl;
  std::vector<boost::tuple<unsigned, unsigned, NT> > energies_transitions;
  load_energies_of_transitions(options.energies_transitions_fn, std::back_inserter(energies_transitions));
  std::cout << energies_transitions.size() << "energies loaded" << std::endl;

  std::vector<EL_sample_rep> minima;
  if(options.minima_fn.compare("") != 0)
    {
      std::cout << "Loading minima ensemble..." << std::endl;
      load_conformations(options.minima_fn, std::back_inserter(minima));
      std::cout << minima.size() << "minima loaded" << std::endl;
    }

  std::vector<EL_sample_rep> transitions;
  if(options.transitions_fn.compare("") != 0)
    {
      std::cout << "Loading transition states ensemble..." << std::endl;
      load_conformations(options.transitions_fn, std::back_inserter(transitions));
      std::cout << minima.size() << "transitions loaded" << std::endl;
    }
    
  Transition_graph G;
  std::cout << "Building vertices of the transition graph..." << std::endl;
  build_minima(energies_minima, minima, G);
  std::cout << "Building edges of the transition graph..." << std::endl;
  build_transitions(energies_transitions, transitions, G);

  std::cout << "Saving the transition graph..." << std::endl;
  save_transition_graph(options.output_fn, G);

  return 0;
 
}
