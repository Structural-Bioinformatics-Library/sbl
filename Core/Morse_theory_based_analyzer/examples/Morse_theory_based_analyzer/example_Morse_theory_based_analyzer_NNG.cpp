
#include <SBL/GT/ANN_metric_space_proximity_tree.hpp>
#include <SBL/GT/ANN_meta.hpp>
#include <SBL/Modules/Nearest_neighbors_graph_builder_module.hpp>
#include <SBL/Modules/Morse_theory_based_analyzer_module.hpp>
#include <SBL/IO/Numbers_file_loader.hpp>

class Traits
{
public:
  typedef double                                                     FT;
  struct Point : public std::pair<FT, FT>
  {
    friend std::istream& operator>>(std::istream& in, Point& p)
    {in >> p.first >> p.second; return in;}
    friend std::ostream& operator<<(std::ostream& out, const Point& p)
    {out << p.first << p.second; return out;}
    template <class Archive>
    void serialize(Archive& ar, unsigned version)
    {
      ar & boost::serialization::make_nvp("x", this->first);
      ar & boost::serialization::make_nvp("y", this->second);
    }
  };
  typedef std::pair<Point,  FT>                                      Elevated_point;
  typedef boost::property<boost::edge_weight_t, FT>                  Edge_property;
  typedef boost::adjacency_list<boost::vecS, boost::vecS,
				boost::undirectedS, 
				Elevated_point, Edge_property>       Nearest_neighbors_graph;

  class Nearest_neighbors_distance
  {
  public:
    typedef Elevated_point Point;
    inline FT operator()(const Point& p, const Point& q)const
    {
      FT x = (p.first.first - q.first.first);
      FT y = (p.first.second - q.first.second);
      return std::sqrt(x*x + y*y);}
  };//end class Distance

  template <class DistanceType>
  class Nearest_neighbors_query : public SBL::GT::T_ANN_meta<SBL::GT::T_ANN_metric_space_proximity_tree<DistanceType> >
  {
  public:
    inline Nearest_neighbors_query(DistanceType& dist) : SBL::GT::T_ANN_meta<SBL::GT::T_ANN_metric_space_proximity_tree<DistanceType> >(dist){}
  };//end class Nearest_neighbors_query 

  class Distance_graph_function
  {
  public:
    typedef double FT;
    typedef boost::graph_traits<Nearest_neighbors_graph>::vertex_descriptor Point;
  private:
    const Nearest_neighbors_graph* m_graph;
  public:
    inline Distance_graph_function(const Nearest_neighbors_graph* graph = NULL)
      : m_graph(graph)
    {
      assert(graph != NULL);
    }
    inline FT operator()(const Point& u, const Point& v)const
    {return Nearest_neighbors_distance()((*this->m_graph)[u], (*this->m_graph)[v]);} 
  };
  
  class Morse_function
  {
  public:
    typedef double                                                          FT;
    typedef boost::graph_traits<Nearest_neighbors_graph>::vertex_descriptor Point;
  
    const Nearest_neighbors_graph* graph;
    inline Morse_function(void) : graph(NULL){}
    inline FT operator()(const Point& u)const{return (*graph)[u].second;}
  };
};

namespace std {
  
  std::ostream& operator<<(std::ostream& out, const Traits::Elevated_point& p)
  {out << p.first << p.second; return out;}
  
  
}

namespace boost {
  namespace serialization
  {
    template <class Archive>
    void serialize(Archive& ar, Traits::Elevated_point& p, unsigned version)
    {
      ar & boost::serialization::make_nvp("height", p.first);
      ar & boost::serialization::make_nvp("point", p.second);
    }
    
  }
}
typedef SBL::IO::T_Numbers_file_loader<Traits::Point>                      Points_loader;
typedef SBL::IO::T_Numbers_file_loader<Traits::FT>                         Weights_loader;
typedef SBL::Modules::T_Nearest_neighbors_graph_builder_module<Traits>     NNG_module;
typedef SBL::Modules::T_Morse_theory_based_analyzer_for_NNG_module<Traits> MTB_analyzer_module;

int main(int argc, char *argv[]){

  if(argc < 3)
    return 0;

  Points_loader points_loader("points");
  points_loader.get_file_names().push_back(argv[1]);
  points_loader.load(true);

  Weights_loader weights_loader("weights");
  weights_loader.get_file_names().push_back(argv[2]);
  weights_loader.load(true);

  
  NNG_module nng_module;
  nng_module.get_points() = new NNG_module::Points_vector();
  for(unsigned i = 0; i != points_loader.get_data().size(); i++)
    nng_module.get_points()->push_back(std::make_pair(points_loader.get_data()[i],
						      weights_loader.get_data()[i]));
  nng_module.run(0, std::cout);
  
  MTB_analyzer_module mtb_module;
  mtb_module.get_nearest_neighbors_graph() = &nng_module.get_nearest_neighbors_graph();
  mtb_module.get_Morse_function() = new typename Traits::Morse_function();
  mtb_module.get_Morse_function()->graph = mtb_module.get_nearest_neighbors_graph();
  
  mtb_module.run(3, std::cout);
  mtb_module.statistics(std::cout);
  mtb_module.report("example_Morse_theory_based_analyzer_NNG_");

  return 0;
}
