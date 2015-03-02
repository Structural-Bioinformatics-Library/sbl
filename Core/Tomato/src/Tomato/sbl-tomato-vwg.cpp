
#include <boost/program_options.hpp>
#include <boost/serialization/utility.hpp>
#include <boost/graph/adjacency_list.hpp>

#include "Graph_loader.hpp"

#include <CGAL/Cartesian_d.h>

#include <SBL/CADS/Tomato.hpp>
#include <SBL/CADS/Persistence_toolbox.hpp>
#include <boost/random.hpp>
#include <boost/date_time/posix_time/posix_time.hpp> //include all types plus i/o

class Traits
{
public:

  typedef CGAL::Cartesian_d<double>                                                     K;

  typedef boost::property<boost::edge_weight_t, K::FT>                                  Edge_property;

  typedef boost::adjacency_list<boost::vecS, boost::vecS, boost::undirectedS, 
				K::FT, Edge_property>                                   Graph;

  typedef boost::adjacency_list<boost::vecS, boost::vecS, boost::undirectedS, K::FT>    Weighted_graph;


  typedef boost::graph_traits<Weighted_graph>::vertex_descriptor                        Vertex;

  //for Tomato
  class Get_height
  {
  public:
    inline const K::FT& operator()(Vertex u, const Weighted_graph& G)const
    {
      return G[u];
    }   
  };

  class Get_approximated_gradient
  {
  public:
    inline Vertex operator()(Vertex u, const Weighted_graph& G)const
    {
      std::vector<Vertex> adjacent_vertices(boost::adjacent_vertices(u, G).first,
					    boost::adjacent_vertices(u, G).second);
      Vertex v = u;
      for(unsigned i = 0; i < adjacent_vertices.size(); i++)
	{
	  if(Get_height()(adjacent_vertices[i], G) < Get_height()(v, G))
	    v = adjacent_vertices[i];
	}
      return v;
    }  
  };


};

namespace boost
{
  namespace serialization
  {
    template <class Archive>
    void serialize(Archive& ar, typename Traits::K::Point_d& p, boost::serialization::version_type flags)
    {
      std::list<Traits::K::FT> coords(p.cartesian_begin(), p.cartesian_end());
      ar & boost::serialization::make_nvp("coordinates", coords);
      p = typename Traits::K::Point_d(coords.size(), coords.begin(), coords.end());
    }
  }
}

typedef SBL::Models::T_Graph_loader<Traits::Graph, Traits::K::FT>      Graph_loader;


typedef SBL::CADS::T_Tomato<Traits::Weighted_graph, 
			    Traits::Get_height,
			    Traits::Get_approximated_gradient>         Tomato;
typedef Tomato::Intervals                                              Intervals;

class Is_less_interval
{
public:
  bool operator()(const std::pair<Traits::K::FT, Traits::K::FT>& i1, const std::pair<Traits::K::FT, Traits::K::FT>& i2)const
  {
    return i1.second + i2.first < i2.second + i1.first;
  }
};

typedef boost::mt19937 RNGType;
void parse_command_line(int argc, char*argv[], Graph_loader& graph_loader, Traits::K::FT& persistence)
{
  try
    {
      boost::program_options::options_description desc("Options");
      desc.add_options()
	("help,h","Print this help message.")
	("persistence,p",boost::program_options::value<Traits::K::FT>(&persistence)->default_value(0), "Persistence threshold.");

      desc.add(graph_loader.add_options());
      boost::program_options::variables_map vm;        
      boost::program_options::command_line_parser parser(argc,argv);
      parser.allow_unregistered().options(desc);
      boost::program_options::parsed_options parsed=parser.run();
      boost::program_options::store(parsed, vm);
      boost::program_options::notify(vm); // recognized options
      
      if(vm.count("help"))
	{
	  std::cerr << "simple Tomato algorithm." << std::endl;
	  std::cerr << desc << std::endl;
	  exit(EXIT_SUCCESS);
	}  
      
    }
  catch(std::exception& e) 
    {
      std::cerr << "Program options error: " << e.what() << std::endl;
      std::exit(1);
    }

}

int main(int argc, char *argv[])
{
  Traits::K::FT EPSILON = 0.1;
  boost::posix_time::time_duration diff(boost::posix_time::microsec_clock::local_time().time_of_day());
  RNGType                          rng(diff.total_microseconds());
  boost::uniform_real<>            distribution(EPSILON/2, EPSILON);
  boost::variate_generator< RNGType, boost::uniform_real<> > dice(rng, distribution);

  Traits::K::FT persistence = 0;
  Graph_loader graph_loader;
  parse_command_line(argc, argv, graph_loader, persistence);
  graph_loader.load(true, std::cout);

  std::map<boost::graph_traits<Traits::Graph>::vertex_descriptor,
	   boost::graph_traits<Traits::Weighted_graph>::vertex_descriptor> vertices_map;
  Traits::Weighted_graph G;
  for(boost::graph_traits<Traits::Graph>::vertex_iterator it = boost::vertices(graph_loader.get_graph()).first;
      it != boost::vertices(graph_loader.get_graph()).second; it++)
    vertices_map.insert(std::make_pair(*it, boost::add_vertex(graph_loader.get_graph()[*it], G)));

  for(boost::graph_traits<Traits::Graph>::edge_iterator it = boost::edges(graph_loader.get_graph()).first;
      it != boost::edges(graph_loader.get_graph()).second; it++)
    {
      Traits::Vertex u = boost::add_vertex(std::max(graph_loader.get_graph()[boost::source(*it, graph_loader.get_graph())],
						    graph_loader.get_graph()[boost::target(*it, graph_loader.get_graph())])
					   + dice(),
					   G);
      boost::add_edge(u, vertices_map[boost::source(*it, graph_loader.get_graph())], G);
      boost::add_edge(u, vertices_map[boost::target(*it, graph_loader.get_graph())], G);
    }

  Intervals intervals;
  Tomato tomato(G, persistence, intervals);
  tomato.rerun(persistence);
  
  Persistence_diagram_DS persistence_diagram(intervals);
  persistence_diagram.compute_persistence_diagram("sbl-tomato_");

  std::vector<std::pair<Traits::K::FT, Traits::K::FT> > sorted_intervals(intervals.begin(), intervals.end());
  std::sort(sorted_intervals.begin(), sorted_intervals.end(), Is_less_interval());
  std::ofstream out("sbl-tomato__sorted_intervals.txt");
  for(unsigned i = 0; i < sorted_intervals.size(); i++)
    out << sorted_intervals[i].first << " " << sorted_intervals[i].second << std::endl;
  out.close();
}
