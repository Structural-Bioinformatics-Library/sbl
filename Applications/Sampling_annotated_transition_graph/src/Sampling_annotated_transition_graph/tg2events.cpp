#include <SBL/Models/Elevated_sample.hpp>
#include <SBL/CSB/Transition_graph_traits_with_edge_transitions.hpp>
#include <SBL/IO/Transition_graph_serialize.hpp>
#include <boost/archive/xml_iarchive.hpp>

#include <boost/serialization/list.hpp>

  typedef double                                       NT;
  typedef SBL::Models::T_Sample_as_point_d<NT>         Sample;
  typedef SBL::Models::T_Elevated_sample<Sample>       EL_sample;
  typedef Sample*                                      Sample_rep;
  typedef EL_sample*                                   EL_sample_rep;
  typedef SBL::CSB::T_Transition_graph_traits_with_edge_transitions<EL_sample_rep, double> Transition_graph_traits;
typedef Transition_graph_traits::Graph                                                Transition_graph;


void load_transition_graph(const std::string& filename, Transition_graph& G){
  std::ifstream in(filename.c_str());
  boost::archive::xml_iarchive* archive = new boost::archive::xml_iarchive(in);
  SBL::IO::load<Transition_graph_traits::Sample_rep, 
		Transition_graph_traits::Sample_weight, 
		Transition_graph_traits::Vertex_container, 
		Transition_graph_traits::Edge_container>(*archive, G);
  delete archive;
  in.close();
}


void save_events(const std::string& filename, Transition_graph& G){
  std::ofstream out(filename.c_str());

  for(Transition_graph_traits::Minima_iterator it = Transition_graph_traits::minima(G).first; it != Transition_graph_traits::minima(G).second; it++)
    out << *it << " " << Transition_graph_traits::get_sample(G, *it)->get_height() << std::endl;
  for(Transition_graph_traits::Transition_states_iterator it = Transition_graph_traits::transition_states(G).first; it != Transition_graph_traits::transition_states(G).second; it++)
    {
      
      std::pair<Transition_graph_traits::Minimum, Transition_graph_traits::Minimum> minima = Transition_graph_traits::minima(*it, G);
      out << minima.first << " " << minima.second << " " << Transition_graph_traits::get_sample(G, *it)->get_height() << std::endl;
    }

  out.close();
}


// Main
//i===============================================================================
int main(int argc, char *argv[])
{

  if(argc < 2)
    return 0;
  std::string in_filename = argv[1];
  std::string out_filename = argv[2];
  Transition_graph G;
  std::cout << "loading transition graph..." << std::endl;
  load_transition_graph(in_filename, G);
  std::cout << "saving events..." << std::endl;
  save_events(out_filename, G);
  return 0;
}
