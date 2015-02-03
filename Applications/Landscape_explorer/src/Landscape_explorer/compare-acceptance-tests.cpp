#include <SBL/Models/BLN_conformation.hpp>
#include <BLN/BLN_toolbox.hpp>
#include <SBL/CADS/NN_naive.hpp>
#include <SBL/CADS/ANN_metric_space_proximity_tree.hpp>
#include <SBL/CADS/ANN_meta.hpp>
#include <SBL/CSB/Least_RMSD_cartesian.hpp>
#include <BLN/MC_toolbox.hpp>
#include <SBL/Models/Sample_manipulators.hpp>

#include "Landscape_explorer_traits.hpp"
#include "Landscape_explorer_manager.hpp"


#include "Parameters_loader_for_landscape_explorer.hpp"
#include "Sample_generators.hpp"
#include "Sample_selectors.hpp"
#include "Sample_extenders.hpp"
#include "TRRT_tree.hpp"

#include "Acceptance_tests.hpp"
#include "Stop_criterions.hpp"

#include <CGAL/Cartesian_d.h>
#include <CGAL/Cartesian.h>



using namespace SBL;
using namespace SBL::CADS;
using namespace ::CADS;



typedef double NT;

namespace boost
{
  namespace serialization
  {
    template <class Archive, bool PROTECTED>
    void serialize(Archive& ar, CGAL::Interval_nt<PROTECTED>& x, const unsigned BOOST_PFTO int version)
    {
      double lx = x.inf();
      double ux = x.sup();
      ar & boost::serialization::make_nvp("lower", lx);
      ar & boost::serialization::make_nvp("upper", ux);
      x = CGAL::Interval_nt<PROTECTED>(lx, ux);
    }
  }
}

typedef CGAL::Cartesian_d<NT>             Kernel_d; 

typedef T_BLN_conformation<Kernel_d>      Sample_rep; 
typedef T_EL_sample<Sample_rep>*          EL_sample;


typedef SBL::IO::T_Hierarchical_serialization_xml_oarchive<T_EL_sample<Sample_rep>, boost::archive::binary_oarchive> Output_archive;

typedef Kernel_d::Squared_distance_d      Squared_distance;
        

// struct Euclidean_distance
// {

//   typedef Kernel_d             Kernel;
//   typedef Squared_distance::FT FT;
//   typedef EL_sample          Point;
//   typedef FT                   ElementType;
//   typedef FT                   ResultType;
//   typedef bool                 is_kdtree_distance;

// private:
//   Squared_distance m_squared_distance;

  
// public:
//   inline FT operator()(const EL_sample& p, const EL_sample& q)const
//   {
//      return CGAL::sqrt(this->m_squared_distance(SBL::Models::get_sample(p).get_point(), 
// 						SBL::Models::get_sample(q).get_point()));
//   }
// };

struct Euclidean_distance
{

  typedef Kernel_d             Kernel;
  typedef Squared_distance::FT FT;
  typedef EL_sample          Point;
  typedef FT                   ElementType;
  typedef FT                   ResultType;
  typedef bool                 is_kdtree_distance;

private:
  Squared_distance m_squared_distance;

  
public:
  inline FT operator()(const Point& p, const Point& q)const
  {
    return CGAL::sqrt(this->m_squared_distance(SBL::Models::get_sample(p).get_point(),
					       SBL::Models::get_sample(q).get_point()));
  }
};   



typedef SBL::CADS::T_ANN_metric_space_proximity_tree<Euclidean_distance>     ANN_proximity_tree;

typedef SBL::CADS::T_ANN_meta<ANN_proximity_tree>                            NNG_query;
//typedef SBL::CADS::T_NN_naive<Euclidean_distance>                            NNG_query;

typedef Parameters_loader_for_TRRT<NT>                                Parameters_loader;

typedef T_BLN_energy_evaluator<EL_sample, NT>                                   Height_evaluator;

typedef T_BLN_sample_with_energy_generator_from_file<Kernel_d::Point_d, EL_sample, double>                         Sample_generator;

typedef T_Sample_selector_for_RRT<Kernel_d::Point_d, Sample_generator, NNG_query>     Sample_selector;

typedef T_BLN_sample_extender<EL_sample, Euclidean_distance>                 Sample_extender;
//typedef T_Adaptative_stepsize_sample_extender<EL_sample, Euclidean_distance, Quencher, Height_evaluator> Sample_extender;


typedef Metropolis_test_with_temperature_tuning<NT>                                          Acceptance_test_1; 
typedef Metropolis_test_with_temperature_tuning_based_on_energy_range<NT>                    Acceptance_test_2; 
typedef BH_Metropolis_test_with_temperature_tuning<NT>                    Acceptance_test_3; 

//typedef T_Multitple_acceptance_tests<Acceptance_test_1, Acceptance_test_2, Acceptance_test_3>                   Acceptance_test;

typedef T_RRTGraphTraits<EL_sample, NT>                                         RRT_representation_graph_traits;

typedef T_TRRT_tree< RRT_representation_graph_traits,Height_evaluator>                                                Landscape_rep;   

typedef Stop_criterion_nb_samples         Stop_criterion_1;

//typedef T_Stop_criterion_with_check_points_with_quench<Kernel_d::Point_d, EL_sample, Quencher>  Stop_criterion_2;

typedef T_Multitple_stop_criteria<Stop_criterion_1, Stop_criterion_1> Stop_criterion;

typedef T_Landscape_explorer_traits<Parameters_loader, Sample_generator, Sample_selector, Sample_extender, Acceptance_test_1, Stop_criterion, Landscape_rep, Output_archive> 
Landscape_explorer_traits_1;

typedef T_Landscape_explorer_traits<Parameters_loader, Sample_generator, Sample_selector, Sample_extender, Acceptance_test_2, Stop_criterion, Landscape_rep, Output_archive> 
Landscape_explorer_traits_2;

typedef T_Landscape_explorer_traits<Parameters_loader, Sample_generator, Sample_selector, Sample_extender, Acceptance_test_3, Stop_criterion, Landscape_rep, Output_archive> 
Landscape_explorer_traits_3;

typedef T_Landscape_explorer_manager<Landscape_explorer_traits_1>                             Landscape_explorer_manager1;
typedef T_Landscape_explorer_manager<Landscape_explorer_traits_2>                             Landscape_explorer_manager2;
typedef T_Landscape_explorer_manager<Landscape_explorer_traits_3>                             Landscape_explorer_manager3;

int main(int argc, char *argv[])
{

  Landscape_explorer_manager1 app_a1;
  app_a1.parse_command_line(argc, argv);
  std::string s_a1("_a1");
  app_a1.run_application();
  app_a1.dump_xml_summary(s_a1);
  std::cout<<"End Acceptance 1"<<std::endl;
  Landscape_explorer_manager2 app_a2;
  app_a2.parse_command_line(argc, argv);
  app_a2.run_application();
  std::string s_a2("_a2");

  app_a2.dump_xml_summary(s_a2);
  std::cout<<"End Acceptance 2"<<std::endl;

  Landscape_explorer_manager3 app_a3;
  app_a3.parse_command_line(argc, argv);
  app_a3.run_application();
  std::string s_a3("_a3");

  app_a3.dump_xml_summary(s_a3);
  std::cout<<"End Acceptance 3"<<std::endl;

  return 0;
}
