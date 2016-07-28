#include <SBL/Modules/Module_based_workflow.hpp>
#include <SBL/Modules/Modules_collection.hpp>
#include <SBL/Modules/Spatial_search_module.hpp>

struct Traits
{
  typedef std::pair<double, double>  Point_2;
  
  typedef std::vector<Point_2>       Points_container;
  struct Distance
  {
    typedef double  FT;
    typedef Point_2 Point;
    FT operator()(const Point& p, const Point& q)const{return std::sqrt((p.first - q.first)*(p.first - q.first) + (p.second - q.second)*(p.second - q.second));}
  };
};

class Points_loader : public SBL::IO::Loader_base
{
public:
  std::vector<Traits::Point_2> points;
  static std::string filename;
  boost::program_options::options_description add_options(void)const 
  {
    boost::program_options::options_description options("Points Loader");
    options.add_options()("points", boost::program_options::value<std::string>(&filename), "Input 2D points filename");
    return options;
  }
  bool load(unsigned verbose, std::ostream& out)
  {
    std::ifstream in(filename.c_str());
    while(!in.eof())
      {
	double x, y;
	in >> x >> y;
	points.push_back(Traits::Point_2(x, y));
      }
    in.close();
    return true;
  }
};

std::string Points_loader::filename = "";

typedef SBL::Modules::T_Spatial_search_module<Traits> Spatial_search_module;

class Nearest_neighbor_distances_module : public SBL::Modules::Module_base
{
public:
  Traits::Points_container*                     points;
  Spatial_search_module::Spatial_search_engine* engine;
  double                                        distance;
  void run(unsigned verbose, std::ostream& out)
  {
    distance = 0;
    for(unsigned i = 0; i < points->size(); i++)
      {
	if(engine->get_exact() != NULL)
	  distance += engine->get_exact()->get_distance((*points)[i], (*engine->get_exact())((*points)[i], true));
	else
 	  distance += engine->get_approximated()->get_distance((*points)[i], (*engine->get_approximated())((*points)[i], true));
      }
  }
  void statistics(std::ostream& out) {out << "Sum of distances between points and their NN: " << distance << std::endl;}
};

class Is_invalid_engine
{
public:
  bool operator()(Nearest_neighbor_distances_module* check_module){return check_module->distance > 0.001;}
};

void set_engine(Spatial_search_module* ss_module, Nearest_neighbor_distances_module* check_module)
{check_module->points = ss_module->get_points(); check_module->engine = &ss_module->get_spatial_search_engine();}
void reset_engine(Nearest_neighbor_distances_module* check_module, Spatial_search_module* ss_module)
{ss_module->get_spatial_search_engine().clear();}

class Workflow : public SBL::Modules::Module_based_workflow
{
public:
  SBL::Modules::Module_based_workflow::Vertex u, v;
  Points_loader* loader;
  Workflow(): SBL::Modules::Module_based_workflow("example_conditional_spatial_search")
  {    
    loader = this->add_loader<Points_loader>("Points loader");
    
    u = this->register_module<Spatial_search_module>("Spatial search");
    this->set_start_module(u);
    v = this->register_module<Nearest_neighbor_distances_module>("NN distances");
    this->make_module_flow(u, v, &set_engine, "search engine");
    
    this->make_condition<Nearest_neighbor_distances_module,
			 Spatial_search_module>
      (v, Is_invalid_engine(), u, &reset_engine, "Invalid engine", "NN distances");   

  }
  void initialize()
  {
    ((Spatial_search_module&)this->get_module(u)).get_points() = &loader->points;
  }
};

int main(int argc, char *argv[])
{
  Workflow workflow;
  workflow.parse_command_line(argc, argv);
  workflow.load();
  workflow.initialize();  
  workflow.start();
  
  return 0;
}
