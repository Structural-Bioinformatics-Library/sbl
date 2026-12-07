#include <SBL/Modules/Module_based_workflow.hpp>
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

typedef SBL::Modules::T_Spatial_search_module<Traits> Spatial_search_module;

class Workflow : public SBL::Modules::Module_based_workflow
{
public:
  Traits::Points_container points;
  Workflow(): SBL::Modules::Module_based_workflow("example_workflow_spatial_search")
  {
    SBL::Modules::Module_based_workflow::Vertex v = this->register_module<Spatial_search_module>("Spatial search");
    this->set_start_module(v);

    for(unsigned i = 0; i < 100; i++)
      for(unsigned j = 0; j < 100; j++)
	points.push_back(Traits::Point_2(i, j));
    ((Spatial_search_module&)this->get_module(v)).get_points() = &points;
  }
};

int main(int argc, char *argv[])
{
  Workflow workflow;
  workflow.parse_command_line(argc, argv);
  workflow.start();
  
  return 0;
}
