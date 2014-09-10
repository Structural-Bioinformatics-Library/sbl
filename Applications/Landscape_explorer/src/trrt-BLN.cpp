#include <SBL/Models/BLN_conformation.hpp>
#include "BLN_cfortran/BLN_toolbox.hpp"
#include <SBL/CADS/NN_naive.hpp>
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
//#include "TRRT_tree_with_quench.hpp"
#include "TRRT_tree.hpp"

#include "Acceptance_tests.hpp"

#include <CGAL/Cartesian_d.h>
#include <CGAL/Cartesian.h>

//#include "optimization/Spherical_optimization_algo.hpp"
//#include "optimization/Unconstrained_optimization_algo.hpp"


using namespace SBL;
using namespace SBL::CADS;
using namespace ::CADS;



typedef double NT;
//typedef CGAL::Interval_nt<> NT;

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
     return CGAL::sqrt(this->m_squared_distance(ELSampleConcept::get_sample(p).get_point(), 
						ELSampleConcept::get_sample(q).get_point()));
  }
};                          

// struct Lrmsd_distance{
// public:

//   typedef Kernel_d::FT                                             FT;
//   typedef EL_sample                                                Point;
//   typedef typename CGAL::Cartesian<FT>                             Kernel_3;
//   typedef typename Kernel_3::Point_3                               Point_3;
//   typedef std::list<Point_3>                                       Point_3_list;
//   typedef Kernel_d::Point_d                                        Point_d;
//   typedef SBL::CSB::T_Least_RMSD_cartesian<Point_d, FT>            L_rmsd;
 

  
//   L_rmsd lrmsd;
//   //computes the lrmsd distance btw to samples
//   FT operator()(const EL_sample& p1, const EL_sample& p2)const{
//     return lrmsd(ELSampleConcept::get_sample(p1).get_point(),
// 		 ELSampleConcept::get_sample(p2).get_point());
//   }
// };



typedef SBL::CADS::T_ANN_metric_space_proximity_tree<Euclidean_distance>     ANN_proximity_tree;

//typedef SBL::CADS::T_ANN_meta<ANN_proximity_tree>                            NNG_query;
typedef SBL::CADS::T_NN_naive<Euclidean_distance>                            NNG_query;

typedef Parameters_loader_for_TRRT<NT>                                Parameters_loader;

typedef T_BLN_energy_evaluator<EL_sample, NT>                                   Height_evaluator;
typedef T_BLN_quencher<EL_sample, NT>                                             Quencher;

typedef T_BLN_sample_with_energy_generator<EL_sample, NT>                         Sample_generator;
typedef T_Sample_selector_for_RRT<Sample_generator, NNG_query>     Sample_selector;
typedef T_BLN_sample_extender<EL_sample, Euclidean_distance>                 Sample_extender;
//typedef Metropolis_test_with_temperature_tuning<NT>                                          Acceptance_test;   
typedef Metropolis_test_with_temperature_tuning_based_on_energy_range<NT>                                          Acceptance_test;
typedef T_RRTGraphTraits<EL_sample, NT>                                         RRT_representation_graph_traits;
typedef T_TRRT_tree< RRT_representation_graph_traits,Height_evaluator, Quencher>                                                Landscape_rep;   

class Stop_criterion_with_check_points{

protected:
  unsigned int m_nb_samples;
  unsigned int m_nb_check_points;
  unsigned int m_current_nb_samples;
public:

  inline Stop_criterion_with_check_points(void): m_current_nb_samples(0){}
  inline ~Stop_criterion_with_check_points(void){}

  inline bool operator ()(){
    return m_nb_check_points == 0 || m_nb_samples == m_current_nb_samples;
  }
  inline void set_nb_check_points(unsigned nb_check_points){
    m_nb_check_points = nb_check_points;
  }
  inline void set_nb_samples(unsigned int nb_samples){
    m_nb_samples = nb_samples;
  }
  inline void update(bool found){
    if (found)
      {
	m_nb_check_points--;
	std::cerr << "UPDATE: removing one check point, " << m_nb_check_points << " remaining check point(s)." << std::endl;
      }
    m_current_nb_samples++;
  }
  inline void force_stop(){
    m_nb_samples = m_current_nb_samples;
  }


    //Serialization
      
  public:

  friend class access;

  template <class Archive>
  inline void serialize(Archive& ar, const unsigned BOOST_PFTO int version)
  {
    ar & boost::serialization::make_nvp("nb_samples", m_nb_samples);

  }

};         
class Stop_criterion{

protected:
  unsigned int m_nb_samples;
  unsigned int m_current_nb_samples;
public:

  inline Stop_criterion(void): m_current_nb_samples(0){}
  inline ~Stop_criterion(void){}

  inline bool operator ()(){
    return (m_current_nb_samples >= m_nb_samples);
    
  }
  inline void set_nb_check_points(unsigned int nb_check_points){
  }
  inline void set_nb_samples(unsigned int nb_samples){
    m_nb_samples = nb_samples;
  }
  inline void update(unsigned nb_samples){
    m_current_nb_samples = nb_samples;
  }
  inline void force_stop(){
    m_nb_samples = m_current_nb_samples;
  }


    //Serialization
      
  public:

  friend class access;

  template <class Archive>
  inline void serialize(Archive& ar, const unsigned BOOST_PFTO int version)
  {
    ar & boost::serialization::make_nvp("nb_samples", m_nb_samples);

  }

};

class Stop_connected_tree_criterion{
  
  protected:
  
  bool m_connected;
  unsigned int m_current_nb_samples;
public:
    
  inline Stop_connected_tree_criterion(void): m_current_nb_samples(0), m_connected(false){}
    inline ~Stop_connected_tree_criterion(void){}

    inline bool operator ()(){
      return m_connected;
    
    }
  inline void set_nb_check_points(unsigned int nb_check_points){
  }
  inline void set_nb_samples(unsigned int nb_samples){
    m_current_nb_samples = nb_samples;
  }
  inline void update(unsigned nb_samples){
    m_current_nb_samples = nb_samples;
  }
  inline void force_stop(){
    m_connected = true;
    std::cout<<"Number of samples for which the tree is connected:"<< m_current_nb_samples<< std::endl;
  }
    //Serialization
      
  public:

  friend class access;

  template <class Archive>
  inline void serialize(Archive& ar, const unsigned BOOST_PFTO int version)
  {
    ar & boost::serialization::make_nvp("nb_samples", m_current_nb_samples);

  }

};

typedef T_Landscape_explorer_traits<Parameters_loader, Sample_generator, Sample_selector, Sample_extender, Acceptance_test, Stop_criterion, Landscape_rep, Output_archive> 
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
