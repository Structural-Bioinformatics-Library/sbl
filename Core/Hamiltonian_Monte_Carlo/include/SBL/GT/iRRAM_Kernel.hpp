#ifndef IRRAM_KERNEL_H
#define IRRAM_KERNEL_H

#include <cmath>
#include "iRRAM/lib.h"

/** \file  iRRAM_Kernel.hpp
    \brief  Definition of the kernel based on the iRRAM::REAL number type
    \author A.Chevallier S.Pion F.Cazals
    \details
	<b>Namespace</b>: GT

	<b>Dependency level</b>: 3

	<b>Dependency list</b> :
	\li None
	<b>External Dependency list</b> :
	\li iRRAM library. See user manual of the package.
*/



namespace SBL{
namespace GT{

class Kernel_iRRAM{
public:
    using FT = iRRAM::REAL;

    static FT sqrt(const FT& x){
        return iRRAM::sqrt(x);
    }

    static FT pi(){
        return iRRAM::pi();
    }

    // norm of vector
    static FT norm(FT *x, int dim){
        FT n = 0;
        for(int i = 0; i < dim; i++){
            n += x[i]*x[i];
        }
        return iRRAM::sqrt(n);
    }

    // dot product
    static FT dot(FT* a,FT* b, int dim){
        FT d = 0;
        for(int i = 0; i < dim; i++){
            d += a[i]*b[i];
        }
        return d;
    }

    static FT sin(const FT& x){return iRRAM::sin(x);}
    static FT cos(const FT& x){return iRRAM::cos(x);}
    static FT atan(const FT& x){return iRRAM::atan(x);}
    static FT acos(const FT& x){return iRRAM::acos(x);}

    static double eps_zero(){return 0;}

    static double get_closest_inferior_double(FT& t){
        double t_ = t.as_double();
        while(t_ > t){
            t_ = std::nextafter(t_,0);
        }
        return t_;
    }

    static constexpr bool force_convexe_predicate = true;
};

}
}
#endif
