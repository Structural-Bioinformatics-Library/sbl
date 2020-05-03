#ifndef HMC_INTERNAL_MP_HPP
#define HMC_INTERNAL_MP_HPP

#include <cmath>
#include <algorithm>
#include <vector>
#include <iostream> 


#include "iRRAM_Kernel.hpp"

namespace SBL{
namespace GT{


struct Data_MP{
    double* x;
    double* u;
    int dim;
    int nbr_hyperplanes;
    int max_reflections;
    double* A;
    double* b;
    double a;
    double travel_time;
};

/*! \fn int HMC_internal_MP(const Data_MP& data)
\brief HMC internal using multiprecision.

\param Data_MP bla bla
*/

//iRRAM is rather specific on the call convention and all arguments must be const. We therefore make a nicer function to call
int HMC_internal_MP(const Data_MP& data){

    std::vector<iRRAM::REAL> x(data.dim);
    std::vector<iRRAM::REAL> u(data.dim);
    for(int i = 0; i < data.dim; i++){
        x[i] = data.x[i];
        u[i] = data.u[i];
    }

    double* A = data.A;
    double* b = data.b;
    int dim = data.dim;
    int nhp = data.nbr_hyperplanes;
    iRRAM::REAL a = data.a;
    iRRAM::REAL dist = data.travel_time;
    int max_reflections = data.max_reflections;

    int nsteps = T_HMC_internal<Kernel_iRRAM>(x.data(),u.data(),A,b,dim,nhp,a,dist,max_reflections);
    //int nsteps = HMC_internal(x.data(),u.data(),A,b,dim,nhp,a,dist,max_reflections);

    for(int i = 0; i < dim; i++){
        data.x[i] = x[i].as_double();
        data.u[i] = u[i].as_double();
    }

    return nsteps;
}

}//namespace GT
}//namespace SBL


#endif
