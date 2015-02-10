
#include <boost/program_options.hpp>
#include <boost/serialization/utility.hpp>

#include <SBL/Models/Points_d_file_loader.hpp>
#include "Weights_file_loader.hpp"

#include <CGAL/Cartesian_d.h>

#include <SBL/CADS/ANN_metric_space_proximity_tree.hpp>
#include <SBL/CADS/ANN_meta.hpp>

#include <SBL/Modules/Nearest_neighbors_graph_builder_module.hpp>

#include <SBL/CADS/Tomato.hpp>
#include <SBL/CADS/Persistence_toolbox.hpp>

class Traits
{
public:

  typedef CGAL::Cartesian_d<double>                                                     K;

  typedef std::pair<K::Point_d,  K::FT>                                                 Elevated_point;

  typedef boost::property<boost::edge_weight_t, K::FT>                                  Edge_property;

  typedef boost::adjacency_list<boost::vecS, boost::vecS, boost::undirectedS, 
				Elevated_point, Edge_property>                          Nearest_neighbors_graph;


  typedef boost::graph_traits<Nearest_neighbors_graph>::vertex_descriptor               Vertex;

  //For NNG
  class Nearest_neighbors_distance
  {
  public:
    typedef Elevated_point Point;
    typedef K::FT          FT;
    inline FT operator()(const Point& p, const Point& q)const{return K::Squared_distance_d()(p.first, q.first);}
  };//end class Distance
  
  template <class DistanceType>
  class Nearest_neighbors_query : public SBL::CADS::T_ANN_meta<SBL::CADS::T_ANN_metric_space_proximity_tree<DistanceType> >
  {
  public:
    inline Nearest_neighbors_query(DistanceType& dist) : SBL::CADS::T_ANN_meta<SBL::CADS::T_ANN_metric_space_proximity_tree<DistanceType> >(dist){}
  };//end class Nearest_neighbors_query 


  //for Tomato
  class Get_height
  {
  public:
    inline const K::FT& operator()(Vertex u, const Nearest_neighbors_graph& G)const
    {
      return G[u].second;
    }  
  };

  class Get_approximated_gradient
  {
  public:
    inline Vertex operator()(Vertex u, const Nearest_neighbors_graph& G)const
    {
      std::vector<Vertex> adjacent_vertices(boost::adjacent_vertices(u, G).first,
					    boost::adjacent_vertices(u, G).second);
      Vertex v = u;
      for(unsigned i = 0; i < adjacent_vertices.size(); i++)
	{
	  if(Get_height()(u, G) < Get_height()(adjacent_vertices[i], G))
	    continue;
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

typedef SBL::Models::T_Weights_file_loader<Traits::K::FT>              Weights_loader;
typedef SBL::Models::T_Points_d_file_loader<Traits::K::Point_d>        Points_loader;
typedef SBL::Modules::T_Nearest_neighbors_graph_builder_module<Traits> NNG_module;


typedef SBL::CADS::T_Tomato<Traits::Nearest_neighbors_graph, 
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

void parse_command_line(int argc, char*argv[], Points_loader& points_loader, Weights_loader& weights_loader, NNG_module& nng_module, Traits::K::FT& persistence)
{
  try
    {
      boost::program_options::options_description desc("Options");
      desc.add_options()
	("help,h","Print this help message.")
	("persistence,p",boost::program_options::value<Traits::K::FT>(&persistence)->default_value(0), "Persistence threshold.");

      desc.add(points_loader.add_options());
      desc.add(weights_loader.add_options());
      desc.add(nng_module.add_options());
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
  Traits::K::FT persistence = 0;
  Points_loader points_loader;
  Weights_loader weights_loader;
  NNG_module nng_module;
  parse_command_line(argc, argv, points_loader, weights_loader, nng_module, persistence);
  points_loader.load(true, std::cout);
  weights_loader.load(true, std::cout);

  nng_module.get_points() = new std::vector<Traits::Elevated_point>();
  for(unsigned i = 0; i < points_loader.get_data().size(); i++)
    nng_module.get_points()->push_back(Traits::Elevated_point(points_loader.get_data()[i], 
							      weights_loader.get_data()[i]));

  nng_module.run(true, std::cout);

  Intervals intervals;
    Tomato tomato(nng_module.get_nearest_neighbors_graph(), persistence, intervals);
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
