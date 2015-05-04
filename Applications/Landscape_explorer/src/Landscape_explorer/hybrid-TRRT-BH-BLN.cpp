//Geometry
#include <CGAL/Cartesian_d.h>
#include <CGAL/Cartesian.h>
#include <SBL/CSB/Least_RMSD_cartesian.hpp>

//BLN Model
#include <SBL/Models/BLN_conformation.hpp>
#include <BLN/BLN_energy_evaluator.hpp>
#include <SBL/Models/BLN_quencher_with_unconstrained_optimization.hpp>
#include "BLN_sample_generators.hpp"
#include "BLN_sample_extenders.hpp"

//Sample representation
#include <SBL/Models/Elevated_sample.hpp>
#include <SBL/Models/Sample_manipulators.hpp>

//Spatial Search
#include <SBL/CADS/ANN_metric_space_proximity_tree.hpp>
#include <SBL/CADS/ANN_meta.hpp>

//Explorer
#include "Basins_hopping_pool.hpp"
#include "Parameters_loader_for_landscape_explorer.hpp"
#include "Acceptance_tests.hpp"
#include "Sample_selectors.hpp"
#include "Stop_criterions.hpp"

//Workflow
#include "Landscape_explorer_traits.hpp"
#include "Landscape_explorer_workflow.hpp"


using namespace SBL;
using namespace SBL::CADS;
using namespace ::CADS;


typedef double NT;
//typedef CGAL::Interval_nt<> NT;
// namespace boost
// {
//   namespace serialization
//   {
//     template <class Archive, bool PROTECTED>
//     void serialize(Archive& ar, CGAL::Interval_nt<PROTECTED>& x, const unsigned BOOST_PFTO int version)
//     {
//       double lx = x.inf();
//       double ux = x.sup();
//       ar & boost::serialization::make_nvp("lower", lx);
//       ar & boost::serialization::make_nvp("upper", ux);
//       x = CGAL::Interval_nt<PROTECTED>(lx, ux);
//     }
//   }
// }
typedef CGAL::Cartesian_d<NT>          Kernel_d; 

typedef T_BLN_conformation<Kernel_d>      Sample_rep; 
typedef SBL::Models::T_Elevated_sample<Sample_rep>*          EL_sample;


typedef SBL::IO::T_Hierarchical_serialization_xml_oarchive<SBL::Models::T_Elevated_sample<Sample_rep>, boost::archive::binary_oarchive> Output_archive;

typedef Kernel_d::Squared_distance_d      Squared_distance;
        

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
  inline FT operator()(const EL_sample& p, const EL_sample& q)const
  {
    return CGAL::sqrt(this->m_squared_distance(SBL::Models::get_sample(p).get_point(),
					       SBL::Models::get_sample(q).get_point()));
  }

};                          

struct Lrmsd_distance{
public:

  typedef Kernel_d             Kernel;
  typedef Kernel_d::FT                                             FT;
  typedef EL_sample                                                Point;
  typedef typename CGAL::Cartesian<NT>                             Kernel_3;
  typedef typename Kernel_3::Point_3                               Point_3;
  typedef std::list<Point_3>                                       Point_3_list;
  typedef Kernel_d::Point_d                                        Point_d;
  typedef SBL::CSB::T_Least_RMSD_cartesian<Point_d>            L_rmsd;
 

  
  L_rmsd lrmsd;
  //computes the lrmsd distance btw to samples
  FT operator()(const EL_sample& p1, const EL_sample& p2)const{
    return lrmsd(SBL::Models::get_sample(p1).get_point(),
		 SBL::Models::get_sample(p2).get_point());
  }
};



typedef Parameters_loader_for_BH<NT>                                Parameters_loader;

typedef SBL::CADS::T_ANN_metric_space_proximity_tree<Euclidean_distance>     ANN_proximity_tree;
typedef SBL::CADS::T_ANN_meta<ANN_proximity_tree>                            NN_query;

typedef T_BLN_energy_evaluator<NT>                                           Height_evaluator;
typedef SBL::Models::BLN_quencher_with_unconstrained_optimization               Quencher;

typedef T_BLN_sample_with_energy_generator_bbox<EL_sample, NT>                         Sample_generator;
typedef T_Sample_selector_for_RRT_BH<Kernel_d::Point_d,Sample_generator, NN_query>     Sample_selector;
//typedef T_BH_sample_extender<EL_sample, Lrmsd_distance,Quencher,Height_evaluator>      Sample_extender;
typedef  T_Adaptative_stepsize_sample_extender<EL_sample, Euclidean_distance,Quencher,Height_evaluator>      Sample_extender;

typedef Metropolis_test_with_temperature_tuning<NT>                                          Acceptance_test_1; 
typedef Metropolis_test_with_temperature_tuning_based_on_energy_range<NT>                    Acceptance_test_2; 
typedef BH_Metropolis_test_with_temperature_tuning<NT>                                       Acceptance_test_3; 

typedef T_Multitple_acceptance_tests<Acceptance_test_1, Acceptance_test_2, Acceptance_test_3>                   Acceptance_test;


typedef T_BHGraphTraits<EL_sample, NT>                                         BH_representation_graph_traits;
typedef T_Basin_hopping_pool< BH_representation_graph_traits,Height_evaluator, Quencher>                                                Landscape_rep;

                
typedef Stop_criterion_nb_samples         Stop_criterion_1;
typedef T_Stop_criterion_with_check_points_with_quench<Kernel_d::Point_d, EL_sample, Quencher>  Stop_criterion_2;
typedef T_Multitple_stop_criteria<Stop_criterion_1, Stop_criterion_2> Stop_criterion;

// class Stop_criterion{

// protected:
//   unsigned int m_nb_samples;
//   unsigned int m_current_nb_samples;
// public:

//   inline Stop_criterion(void): m_current_nb_samples(0){}
//   inline ~Stop_criterion(void){}

//   inline bool operator ()(){
//     return (m_current_nb_samples >= m_nb_samples);
    
//   }
//   inline void set_nb_samples(unsigned int nb_samples){
//     m_nb_samples = nb_samples;
//   }
//   inline void update(unsigned nb_samples){
//     m_current_nb_samples = nb_samples;
//   }
  

//     //Serialization
      
//   public:

//   friend class access;

//   template <class Archive>
//   inline void serialize(Archive& ar, const unsigned BOOST_PFTO int version)
//   {
//     ar & boost::serialization::make_nvp("nb_samples", m_nb_samples);

//   }

// };

typedef T_Landscape_explorer_traits<Parameters_loader, Sample_generator, Sample_selector, Sample_extender, Acceptance_test, Stop_criterion, Landscape_rep, Output_archive> 
Landscape_explorer_traits;

typedef T_Landscape_explorer_workflow<Landscape_explorer_traits>                             Workflow;

int main(int argc, char *argv[])
{

  Workflow workflow("hybrid-TRRT-BH-BLN", "");
  workflow.start(argc, argv);

  return 0;
}
