#ifndef HMC_INTERNAL_MP_HPP
#define HMC_INTERNAL_MP_HPP

#include <cmath>
#include <algorithm>
#include <vector>
#include <iostream> 


#include "iRRAM_Kernel.hpp"


/** \file HMC_internal_MP.hpp
    \brief instanciation of the templated function for HMC for multi precision
    \author A.Chevallier S.Pion F.Cazals
    \details
        <b>Namespace</b>: GT

        <b>Dependency level</b>: 3

        <b>Dependency list</b> :
        \li None
        <b>External Dependency list</b> :
        \li iRRAM. See user manual of the package
*/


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

    double* x_out;
    double* u_out;
};

/*! \fn int HMC_internal_MP(const Data_MP& data)
\brief Take a step for HMC in multi-precision in a convex for a gaussian of variance sigma = 1/sqrt(2a). Returns the internal number of steps (aka the number of reflections).

\param data encapsulate all required parameters (for iRRAM). For details about these params, see T_HMC_internal ot HMC_internal_DP documentation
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
        data.x_out[i] = x[i].as_double();
        data.u_out[i] = u[i].as_double();
    }

    return nsteps;
}

}//namespace GT
}//namespace SBL


#endif
