#include <SBL/CADS/Earth_mover_distance_vertices_accessor_graph.hpp>
#include <SBL/Modules/Earth_mover_distance_module.hpp>
#include <SBL/Modules/Module_based_workflow.hpp>
#include <CGAL/Cartesian.h>

typedef CGAL::Cartesian<double>::Point_2                          Point_2;
class Traits
{
public:
  typedef SBL::CADS::T_Earth_mover_distance_vertices_accessor_graph
  <Point_2, double>                                                 EMD_vertices_accessor;
  
  class EMD_distance
  {
  public:
    typedef double FT;
    inline FT operator()(const Point_2& u, const Point_2& v)const
    {
      return CGAL::sqrt(CGAL::squared_distance(u, v));
    }
  };//end class EMD_distance
};//end class Traits

typedef Traits::EMD_vertices_accessor::Vertices_container Graph;

class Workflow
{

public:
  
  typedef SBL::Modules::T_Earth_mover_distance_module<Traits>      EMD_module;

private:

  typedef typename SBL::Modules::Module_based_workflow::Vertex     Workflow_vertex;

private:

  SBL::Modules::Module_based_workflow         m_workflow;
  Workflow_vertex                             m_EMD;
  EMD_module*                                 m_EMD_module;

public:

  inline Workflow() 
    : m_workflow("example_emd_module")
  {
    this->m_workflow.add_helper("Example of instantiation of the EMD module.");
    this->m_EMD = this->m_workflow.template register_module<EMD_module>("EMD");
    this->m_EMD_module = (EMD_module*)&this->m_workflow.get_module(this->m_EMD);
    this->m_workflow.set_start_module(this->m_EMD);
    this->m_workflow.set_end_module(this->m_EMD);
  }

  inline void start(int argc, char *argv[])
  {
    this->m_workflow.parse_command_line(argc, argv);
    
    this->m_EMD_module->get_source() = new Graph();
    boost::add_vertex(Traits::EMD_vertices_accessor::Weighted_vertex(Point_2(0, 0), .4),
		      *this->m_EMD_module->get_source());
    boost::add_vertex(Traits::EMD_vertices_accessor::Weighted_vertex(Point_2(1, 0), .2),
		      *this->m_EMD_module->get_source());
    boost::add_vertex(Traits::EMD_vertices_accessor::Weighted_vertex(Point_2(2, 0), .4),
		      *this->m_EMD_module->get_source());
    this->m_EMD_module->get_demand() = new Graph();
    boost::add_vertex(Traits::EMD_vertices_accessor::Weighted_vertex(Point_2(0, 0), .25),
		      *this->m_EMD_module->get_demand());
    boost::add_vertex(Traits::EMD_vertices_accessor::Weighted_vertex(Point_2(0, 1), .5),
		      *this->m_EMD_module->get_demand());
    boost::add_vertex(Traits::EMD_vertices_accessor::Weighted_vertex(Point_2(0, 2), .25),
		      *this->m_EMD_module->get_demand());
    
    this->m_workflow.start();  
    
  }
};//end class Workflow

int main(int argc, char *argv[])
{  

  Workflow workflow;
  workflow.start(argc, argv);

  return 0;
}
