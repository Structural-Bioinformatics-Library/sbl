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

class EL_sample : public Sample_rep{


public:

  typedef Sample_rep                                    Base;
  typedef double                                        NT;

protected:

  //!Function value associated with the sample
  NT m_energy;
  bool m_has_energy;

public:
  EL_sample(): Base(), m_has_energy(false){}
public:
  // Construction
  EL_sample(const EL_sample& sample): Base(sample), m_energy(sample.m_energy),m_has_energy(sample.m_has_energy){}
  EL_sample(const Base& sample, double energy): Base(sample), m_energy(energy), m_has_energy(true){}
  EL_sample(const Base& sample): Base(sample), m_has_energy(false){}
  template<class InputIterator>
  EL_sample(unsigned dim, InputIterator begin, InputIterator end): Base(dim, begin, end), m_has_energy(false){}
  double& get_energy() {return m_energy;}
  double get_energy() const {return m_energy;}

  void set_energy(double energy){ 
    m_has_energy = true;
    m_energy = energy;
  }
  bool has_energy(){
    return m_has_energy;
  }

  friend inline std::ostream& operator <<(std::ostream& out, const EL_sample& s){
    out<<" "<< (Base)s<<" "<<s.get_energy();
    return out;
  }

    //Serialization
      
  public:

  friend class access;

  template <class Archive>
  inline void serialize(Archive& ar, const unsigned BOOST_PFTO int version)
  {
    if(!SBL::IO::is_hierarchical_archive(ar))
      {
	ar & boost::serialization::make_nvp("base", boost::serialization::base_object<Sample_rep>(*this));
	ar & boost::serialization::make_nvp("energy", get_energy());
      }
    else{
      ar & boost::serialization::make_nvp("sample_index", Base::get_index());
      ar & boost::serialization::make_nvp("energy", get_energy());
    }

  }

}; 


typedef Kernel_d::Squared_distance_d      Squared_distance;
        

struct Euclidean_distance
{

  typedef Squared_distance::FT FT;
  typedef EL_sample          Point;
  typedef FT                   ElementType;
  typedef FT                   ResultType;
  typedef bool                 is_kdtree_distance;

private:
  Squared_distance m_squared_distance;

  
public:
  inline double operator()(const EL_sample& p, const EL_sample& q)const
  {
     return CGAL::sqrt(this->m_squared_distance(p.get_point(), q.get_point()));
  }
  inline double operator()(const EL_sample* p, const EL_sample* q)const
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

typedef T_BLN_energy_evaluator<EL_sample>                                   Height_evaluator;
typedef T_BLN_quencher<EL_sample>                                             Quencher;

typedef T_BLN_sample_with_energy_generator<EL_sample>                         Sample_generator;
typedef T_Sample_selector_for_stratified_RRT<Sample_generator, NNG_query>     Sample_selector;
typedef T_BLN_sample_extender<EL_sample, Euclidean_distance>                 Sample_extender;
typedef Stratified_metropolis_test_with_temperature_tuning                                          Acceptance_test;   

typedef T_RRTGraphTraits<EL_sample>                                         RRT_representation_graph_traits;
typedef T_Stratified_TRRT_tree< RRT_representation_graph_traits, Height_evaluator, Quencher>                                                Landscape_rep;                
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
  inline void set_nb_samples(unsigned int nb_samples){
    m_nb_samples = nb_samples;
  }
  inline void update(unsigned nb_samples){
    m_current_nb_samples = nb_samples;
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

typedef T_Landscape_explorer_traits<Parameters_loader, Sample_generator, Sample_selector, Sample_extender, Acceptance_test, Stop_criterion, Landscape_rep> 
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
