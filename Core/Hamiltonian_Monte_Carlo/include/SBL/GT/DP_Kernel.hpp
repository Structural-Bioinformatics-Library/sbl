#ifndef DP_KERNEL_HPP
#define DP_KERNEL_HPP

#include <cmath>

/** \file DP_Kernel.hpp
    \brief Definition of the kernel based on a double number type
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

class Kernel_DP{
public:
    using FT = double;

    static FT sqrt(const FT& x){
        return std::sqrt(x);
    }

    static FT pi(){
        return M_PI;
    }

    // norm of vector
    static FT norm(FT *x, int dim){
        FT n = 0;
        for(int i = 0; i < dim; i++){
            n += x[i]*x[i];
        }
        return std::sqrt(n);
    }

    // dot product
    static FT dot(FT* a,FT* b, int dim){
        FT d = 0;
        for(int i = 0; i < dim; i++){
            d += a[i]*b[i];
        }
        return d;
    }

    static FT sin(const FT& x){return std::sin(x);}
    static FT cos(const FT& x){return std::cos(x);}
    static FT atan(const FT& x){return std::atan(x);}
    static FT acos(const FT& x){return std::acos(x);}

    static FT eps_zero(){return 0.0000001;}

    static double get_closest_inferior_double(FT& x){return x;}

    static constexpr bool force_convexe_predicate = false;
};

}
}
#endif
