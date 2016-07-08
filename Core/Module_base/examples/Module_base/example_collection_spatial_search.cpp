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

class Set_points
{
public:
  void operator()(Spatial_search_module& module, std::vector<Traits::Point_2>& points)
  {module.get_points() = &points;}
};

typedef SBL::Modules::T_Modules_collection<Spatial_search_module, Set_points>  Spatial_search_modules_collection;

class Workflow : public SBL::Modules::Module_based_workflow
{
public:
  SBL::Modules::Module_based_workflow::Vertex v;
  Points_loader* loader;
  Workflow(): SBL::Modules::Module_based_workflow("example_workflow_spatial_search")
  {
    v = this->register_module<Spatial_search_modules_collection>("Spatial searches");
    this->set_start_module(v);
    loader = this->register_loader<Points_loader>("Points loader");
  }
  void initialize()
  {
    ((Spatial_search_modules_collection&)this->get_module(v)).set_individual_inputs
      (loader->points.begin(), loader->points.end());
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
