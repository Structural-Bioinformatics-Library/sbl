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

  BLN_toolbox  m_bln_toolbox;

public:

  double* operator()(double* q)
  {
    double* fq = new double[3*NATOMS];
    this->m_bln_toolbox.get_gradient_c(q, fq);
    return fq;
  }

  void operator()(double* q, double* grad)
  {
    this->m_bln_toolbox.get_gradient_c(q, grad);
  }
};

#endif
