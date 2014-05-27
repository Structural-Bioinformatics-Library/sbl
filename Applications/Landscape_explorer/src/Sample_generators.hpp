#ifndef _SAMPLE_GENERATORS_HPP_
#define _SAMPLE_GENERATORS_HPP_

#include "BLN_cfortran/MC_toolbox.hpp"
#include "BLN_cfortran/BLN_toolbox.hpp"
#include "optimization/Unconstrained_optimization_algo.hpp"
#include "Energy_landscape_sample.hpp"

template <class ELSample, class NumberType = double>

class T_BLN_sample_with_energy_generator{
public:
  typedef ELSample          EL_sample;  
  typedef NumberType        FT;
  bool m_initialize;
  const static int n = NATOMS;

protected: 
  //an instance of BLN toolbox, (BLN.cpp wrapped in a class)
  BLN_toolbox m_bln_toolbox;
  //an instance of MC toolbox, (MC.cpp wrapped in a class)
  MC_toolbox m_mc_toolbox;
  

public:

  T_BLN_sample_with_energy_generator(){
  }
  ~T_BLN_sample_with_energy_generator()
  {
  }
  

  //returns a new random sample and its energy
  EL_sample operator()(){


  // cartesian coords
  double q[3*n];

  // internal coords
  double myga_ic[3*n];
  
  m_bln_toolbox.get_randombln(myga_ic, q);

  std::vector<FT> coords;

  for(unsigned i = 0; i < 3*n; i++ ) { 
    coords.push_back(q[i]);
  }
  
  EL_sample p;
  ELSampleConcept::default_sample(p);
  ELSampleConcept::make_sample(3*n, coords.begin(), coords.end(), p);
  return p;
  }

};
  template <class EL_sample, class NumberType = double>

  class T_BLN_quencher{

    typedef NumberType FT;

  public:
   inline std::pair<bool, EL_sample> operator()(const EL_sample& p)
  {
    double p_arr[ELSampleConcept::get_sample(p).get_point().dimension()];

    std::vector<FT> coords;
    
    //transform coords in appropriate format in order to perform uniform displace
    for ( unsigned i = 0; i < ELSampleConcept::get_sample(p).get_point().dimension();i++ ) {
      p_arr[i] = CGAL::to_double(ELSampleConcept::get_sample(p).get_point().cartesian(i)); 
    }
        
    Unconstrained_optimization_algo quench;
    double* psol_arr = quench(p_arr);
    EL_sample p_quenched;
    if (psol_arr != NULL) {

      //reconvert to match constructor of point_d
      for ( unsigned i = 0; i < ELSampleConcept::get_sample(p).get_point().dimension();i++ ){ coords.push_back(psol_arr[i]); }
      ELSampleConcept::default_sample(p_quenched);
      ELSampleConcept::make_sample(ELSampleConcept::get_sample(p).get_point().dimension(), coords.begin(), coords.end(), p_quenched);
      return std::make_pair(true, p_quenched);
    }
    else 
      {
	return std::make_pair(false, p_quenched);
      }
  }

};

template <class ELSample, class NumberType = double>
class T_BLN_energy_evaluator{

public:
  typedef NumberType FT;
private:
  static BLN_toolbox bln_toolbox;
  
  // Chain conformation variables
  const static int n = NATOMS;
     
  double q[3*n]; 
  double radii[n][n];
  double dist_prev[n];
  double x_prod[n], bond_angle[n], tor_angle[n];
  double costor[n], sinbond[n];
  // Calculate energy
  static const double rk_r = 231.2;
  static const double rk_theta = 20.0;

public:
  FT operator()(const ELSample& p){


    //fill in the array of coordinates (internal)
    for(unsigned i = 0; i < 3*n; i++ ) q[i] = CGAL::to_double(ELSampleConcept::get_sample(p).cartesian(i));

    //get the internal coordinates
    bln_toolbox.get_int_coords(q, dist_prev, bond_angle, tor_angle, radii, costor);

    double energy;
    //retrieve the energy: internal coords needed
    bln_toolbox.get_energy(bond_angle, tor_angle, radii, costor, rk_r, rk_theta, energy);
    // std::cout << "Energy is " << energy << "\n";
    return FT(energy);
  }
};
template <class ELSample, class NumberType> 
BLN_toolbox T_BLN_energy_evaluator<ELSample, NumberType>::bln_toolbox;

#endif
