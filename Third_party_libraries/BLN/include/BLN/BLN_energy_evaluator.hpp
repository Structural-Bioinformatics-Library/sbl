#ifndef _BLN_ENERGY_EVALUATOR_HPP_
#define _BLN_ENERGY_EVALUATOR_HPP_

#ifndef _BLN_TOOLBOX_HPP_
#include <BLN/BLN_toolbox.hpp>
#endif

#ifndef _CGAL_UTILITY_H_
#define _CGAL_UTILITY_H_
#include <CGAL/utility.h>
#endif

#ifndef _CGAL_NUMBER_UTILS_H_
#define _CGAL_NUMBER_UTILS_H_
#include <CGAL/number_utils.h>
#endif

template <class NumberType = double>
class T_BLN_energy_evaluator
{

public:

  typedef T_BLN_energy_evaluator<NumberType> Self;

  typedef NumberType                         FT;

private:

  static BLN_toolbox  s_bln_toolbox;
  
  static const double s_rk_r;

  static const double s_rk_theta;

public:

  double operator()(double* q)
  {
    // Chain conformation variables
    double radii[NATOMS][NATOMS];
    double dist_prev[NATOMS];
    //double x_prod[NATOMS]; 
    double bond_angle[NATOMS], tor_angle[NATOMS];
    double costor[NATOMS];// double sinbond[NATOMS];
      
    // Calculate energy
    
    //get the internal coordinates
    Self::s_bln_toolbox.get_int_coords(q, dist_prev, bond_angle, tor_angle, radii, costor);

    //retrieve the energy: internal coords needed
    double energy;
    Self::s_bln_toolbox.get_energy(bond_angle, tor_angle, radii, costor, Self::s_rk_r, Self::s_rk_theta, energy);

    return FT(energy);
  }

  template <class BLNSample>
  FT operator()(const BLNSample& p)
  {
    assert(p.dimension() / 3 == NATOMS);
    double* q = new double[3*NATOMS]; 

    //fill in the array of coordinates (internal)
    for(unsigned i = 0; i < 3*NATOMS; i++ ) 
      q[i] = CGAL::to_double(p.cartesian(i));

    return FT(Self::operator()(q));
  }
};

template <class NumberType> 
BLN_toolbox T_BLN_energy_evaluator<NumberType>::s_bln_toolbox;

template <class NumberType> 
const double T_BLN_energy_evaluator<NumberType>::s_rk_r = 231.2;

template <class NumberType> 
const double T_BLN_energy_evaluator<NumberType>::s_rk_theta = 20.0;

#endif
