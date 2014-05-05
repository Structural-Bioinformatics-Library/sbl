#include <SBL/Models/BLN_conformation.hpp>
#include "BLN_cfortran/BLN_toolbox.hpp"
#include <SBL/CADS/ANN_metric_space_proximity_tree.hpp>
#include <SBL/CADS/ANN_meta.hpp>
#include <SBL/CSB/Least_RMSD_cartesian.hpp>
#include "BLN_cfortran/MC_toolbox.hpp"

#include "Landscape_explorer_traits.hpp"
#include "Landscape_explorer_manager.hpp"


#include "Parameters_loader_for_landscape_explorer.hpp"
#include "Sample_generators.hpp"
#include "Sample_selectors.hpp"
#include "Sample_extenders.hpp"
#include "Stratified_TRRT_tree.hpp"
#include "Acceptance_tests.hpp"

#include <CGAL/Cartesian_d.h>
#include <CGAL/Cartesian.h>

//#include "optimization/Spherical_optimization_algo.hpp"
//#include "optimization/Unconstrained_optimization_algo.hpp"


using namespace SBL;
using namespace SBL::CADS;
using namespace ::CADS;


typedef CGAL::Cartesian_d<double>          Kernel_d; 

typedef T_BLN_conformation<Kernel_d>      Sample_rep; 
typedef Kernel_d::Squared_distance_d      Squared_distance;
        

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

struct Lrmsd_distance{
public:

  typedef Kernel_d::FT                                             NT;
  typedef Kernel_d::FT                                             FT;
  typedef typename CGAL::Cartesian<NT>                             Kernel_3;
  typedef typename Kernel_3::Point_3                               Point_3;
  typedef std::list<Point_3>                                       Point_3_list;
  typedef Kernel_d::Point_d                                        Point_d;
  typedef SBL::CSB::T_Least_RMSD_cartesian<Point_d>            L_rmsd;
 

  
  L_rmsd lrmsd;
  //computes the lrmsd distance btw to samples
  NT operator()(Sample_rep& p1, Sample_rep& p2)const{

    return lrmsd(p1.get_point(),p2.get_point());
  }
  NT operator()(Sample_rep* p1, Sample_rep* p2)const{
    return (*this)(*p1, *p2);
  }
};



typedef SBL::CADS::T_ANN_metric_space_proximity_tree<Euclidean_distance>     ANN_proximity_tree;
typedef SBL::CADS::T_ANN_meta<ANN_proximity_tree>                            NNG_query;

typedef Parameters_loader_for_stratified_TRRT                                Parameters_loader;

typedef T_BLN_energy_evaluator<Sample_rep>                                   Height_evaluator;
typedef BLN_sample_with_energy_generator<Sample_rep,Height_evaluator>        Sample_generator;
typedef Sample_selector_for_stratified_TRRT<Sample_generator, NNG_query>     Sample_selector;
typedef BLN_moveset_extender<Sample_rep, Euclidean_distance>                 Sample_extender;
typedef Metropolis_test<Sample_rep>                                          Acceptance_test;   
typedef Stratified_TRRT_tree                                                 Landscape_rep;                

typedef T_Landscape_explorer_traits<Parameters_loader, Sample_generator, Sample_selector, Sample_extender, Acceptance_test, Landscape_rep> 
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
