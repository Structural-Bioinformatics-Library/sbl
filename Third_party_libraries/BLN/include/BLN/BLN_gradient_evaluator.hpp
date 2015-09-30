#ifndef _BLN_GRADIENT_EVALUATOR_HPP_
#define _BLN_GRADIENT_EVALUATOR_HPP_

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

template <class NumberType>
class T_BLN_gradient_evaluator
{

public:

  typedef T_BLN_gradient_evaluator<NumberType> Self;

private:

  static BLN_toolbox  s_bln_toolbox;

public:

  double* operator()(double* q)const
  {
    double* fq = new double[3*NATOMS];
    Self::s_bln_toolbox.get_gradient_c(q, fq);
    return fq;
  }

  void operator()(double* q, double* grad)const
  {
    Self::s_bln_toolbox.get_gradient_c(q, grad);
  }
};

template <class NumberType> 
BLN_toolbox T_BLN_gradient_evaluator<NumberType>::s_bln_toolbox;

#endif
