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
  std::vector<std::vector<Traits::Point_2> > points;
  static std::vector<std::string> filenames;
  boost::program_options::options_description add_options(void)const 
  {
    boost::program_options::options_description options("Points Loader");
    options.add_options()("points", boost::program_options::value<std::vector<std::string> >(&filenames), "Input 2D points filename");
    return options;
  }
  bool load(unsigned verbose, std::ostream& out)
  {
    for(unsigned i = 0; i != filenames.size(); i++)
      {
	std::string filename = filenames[i];
	std::ifstream in(filename.c_str());
	points.push_back(std::vector<Traits::Point_2>());
	while(!in.eof())
	  {
	    double x, y;
	    in >> x >> y;
	    points.back().push_back(Traits::Point_2(x, y));
	  }
	in.close();
      }

    return true;
  }
};

std::vector<std::string> Points_loader::filenames;

typedef SBL::Modules::T_Spatial_search_module<Traits> Spatial_search_module;

class Is_one_loaded_collection
{
public:
  std::vector<std::vector<Traits::Point_2> >* points;
  Is_one_loaded_collection(void):points(NULL){}
  bool operator()(void){return points != NULL && points->size() == 1;}
};

typedef SBL::Modules::T_Module_condition<SBL::Modules::Module_base, Is_one_loaded_collection> Conditional_module;

void update_predicate(SBL::Modules::Module_base* any_module, Conditional_module* is_module){}
void set_points(Conditional_module* is_module, Spatial_search_module* ss_module)
{ss_module->get_points() = &is_module->get_predicate()->points->front();}

class Workflow : public SBL::Modules::Module_based_workflow
{
public:
  SBL::Modules::Module_based_workflow::Vertex u;
  Points_loader* loader;
  Is_one_loaded_collection pred;
  Workflow(): SBL::Modules::Module_based_workflow("example_workflow_spatial_search")
  {
    u = this->make_condition<SBL::Modules::Module_base*>(this->get_start_vertex(), pred, &update_predicate, "Check Input");
    this->set_start_module(u);
    
    SBL::Modules::Module_based_workflow::Vertex v = this->register_module<Spatial_search_module>("Spatial search");
    this->make_module_flow(u, v, &set_points, "collection of points");
    
    loader = this->register_loader<Points_loader>("Points loader");

  }
  void initialize()
  {
    ((Conditional_module&)this->get_module(u)).get_predicate()->points = &loader->points;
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
