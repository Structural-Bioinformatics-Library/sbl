#ifndef HMC_INTERNAL_DP_HPP
#define HMC_INTERNAL_DP_HPP

#include <cmath>
#include <algorithm>
#include <vector>
#include <iostream> 

#include "HMC_internal.hpp"
#include "DP_Kernel.hpp"

namespace SBL{
namespace GT{

/**
\sbl_add_package_main_class{Hamiltonian_Monte_Carlo, HMC_internal_DP,HMC using double precision.,
    \details paragraph
    \tparam param-one
    \tparam param-two
}
*/
int HMC_internal_DP(double *x,double *u,double* A,double* b, int dim, int nhp,double a,double dist,int max_reflections){
    return T_HMC_internal<Kernel_DP>(x,u, A,b,dim,nhp,a,dist,max_reflections);
}

}//namespace SBL
}//namespace GT

#endif
