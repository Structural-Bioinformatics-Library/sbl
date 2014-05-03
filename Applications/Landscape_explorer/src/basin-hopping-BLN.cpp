#include <SBL/Models/BLN_conformation.hpp>
#include "BLN_cfortran/BLN_toolbox.hpp"
#include "BLN_cfortran/MC_toolbox.hpp"
#include "Landscape_explorer_traits.hpp"
#include "Landscape_explorer_manager.hpp"

#include "Parameters_loaders_for_landscape_explorer.hpp"
#include "Sample_generators.hpp"
#include "Sample_selectors.hpp"
#include "Acceptance_tests.hpp"

#include "Basing_hopping_graph.hpp"

#include <CGAL/Cartesian_d.h>
#include <CGAL/Cartesian.h>
#include "optimization/Unconstrained_optimization_algo.hpp"
#include <SBL/CADS/ANN_metric_space_proximity_tree.hpp>
#include <SBL/CADS/ANN_meta.hpp>

using namespace SBL;
using namespace SBL::CADS;
using namespace ::CADS;


typedef CGAL::Cartesian_d<double>          Kernel_d; 

typedef T_BLN_conformation<Kernel_d>      Sample_rep; 
       

struct Euclidean_distance
{

  typedef Squared_distance::FT FT;
  typedef Sample_rep*          Point;
  typedef FT                   ElementType;
  typedef FT                   ResultType;
  typedef bool                 is_kdtree_distance;

private:
  Squared_distance m_squared_distance;

  
public:
  inline double operator()(Sample_rep& p, Sample_rep& q)const
  {
    return CGAL::sqrt(this->m_squared_distance(p.get_point(), q.get_point()));
  }
  inline double operator()(Sample_rep* p, Sample_rep* q)const
  {
    return (*this)(*p, *q);
  }
  
};                          


typedef SBL::CADS::T_ANN_metric_space_proximity_tree<Euclidean_distance>     ANN_proximity_tree;
typedef SBL::CADS::T_ANN_meta<ANN_proximity_tree>                            NNG_query;
typedef BLN_sample_generator_with_energy                                     Sample_with_energy_generator;
typedef Sample_selector_for_BH<Sample_rep>                                      Sample_selector;
typedef BLN_moveset_extender<>                                                 Sample_extender;
typedef Metropolis_test<Sample_rep>                                          Acceptance_test;   
typedef BH_graph                                                             Landscape_rep;                

typedef T_Landscape_explorer_traits<Parameters_loader_for_BH, Sample_with_energy_generator, Sample_selector, Sample_extender, Acceptance_test,Landscape_rep> 
Landscape_explorer_traits;

typedef T_Landscape_explorer_manager<Landscape_explorer_traits>                             Landscape_explorer_manager;



int main(int argc, char *argv[])
{
  Landscape_explorer_manager app;
  app.parse_command_line(argc, argv);
  app.run_application();
  app.dump_xml_summary();

  return 0;
}
