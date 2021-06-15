#ifndef HMC_INTERNAL_DP_HPP
#define HMC_INTERNAL_DP_HPP

#include <cmath>
#include <algorithm>
#include <vector>
#include <iostream> 

#include "HMC_internal.hpp"
#include "DP_Kernel.hpp"

/** \file HMC_internal_DP.hpp
    \brief instanciation of the templated function for HMC for double precision
    \author A.Chevallier S.Pion F.Cazals
    \details
        <b>Namespace</b>: GT

        <b>Dependency level</b>: 3

        <b>Dependency list</b> :
        \li None
        <b>External Dependency list</b> :
        \li None
*/

namespace SBL{
namespace GT{

/*! \fn int HMC_internal_DP(double *x,double *u,double* A,double* b, int dim, int nhp,double a,double dist,int max_reflections){
\brief Take a step for HMC in double precision in a convex for a gaussian of variance sigma = 1/sqrt(2a). Returns the internal number of steps (aka the number of reflections).

\param x initial position
\param u initial velocity
\param A matrix defining Hyperplane normals
\param b vector defining Hyperplanes
\param dim dimension of the convex
\param nhp number of hyperplanes
\param a equivalent to the std sigma with a = 1/(2*sigma^2)
\param dist travel time
\param max_reflections maximum numbe of reflections allowed
*/
int HMC_internal_DP(double *x,double *u,double* A,double* b, int dim, int nhp,double a,double dist,int max_reflections){
    return T_HMC_internal<Kernel_DP>(x,u, A,b,dim,nhp,a,dist,max_reflections);
}

}//namespace SBL
}//namespace GT

#endif
