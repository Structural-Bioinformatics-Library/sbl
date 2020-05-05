#ifndef HMC_INTERNAL_HPP
#define HMC_INTERNAL_HPP

#include <cmath>
#include <algorithm>
#include <vector>
#include <iostream>
#include <cassert>

/** \file HMC_internal.hpp
    \brief templated function for HMC on a convex far Normal distributions to work with both double and multi precision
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

// params for 1D harmonic oscillator
template<class K>
struct Params{
    typename K::FT C; // amplitude of 1D oscillation
    typename K::FT w; // inverser of frequence
    typename K::FT phi; // phase
};


// matrix[][]
double& get(double* A,int i, int j, int n, int m){
    return A[i+j*n];
}

template<class K>
bool is_in_convexe(typename K::FT* pt,double* A,double* b,int dim,int nhp){
    typename K::FT tot = 0;
    for(int i = 0; i < nhp;i++){
        //check we are on the correct side of hyperplane i
        tot = 0;
        for(int j = 0; j < dim; j++){
            tot = tot + A[i + nhp*j] * pt[j];
        }
        if (tot > b[i]) return false;
    }
    return true;
}


// Out: Return a Params struct
template<class K>
Params<K> getHMCTrajParams(typename K::FT xi,typename K::FT ui,typename K::FT a){
    Params<K> p;
    p.w = K::sqrt(2*a);
    p.C = K::sqrt(xi*xi + ui*ui/p.w/p.w);
    p.phi = K::atan(-ui/xi/p.w);
    if(ui < 0 && p.phi < 0){
        p.phi = p.phi + K::pi();
    }
    if(ui > 0 && p.phi > 0){
        p.phi = p.phi - K::pi();
    }

    return p;
}

// update the trajectory without taking into account boundary (ie hyperplane) constraints
// x: position, u: velocity, a: spring constant, t: delta t in fact
// Out:
template<class K>
void updateTrajNoReflection(typename K::FT* x,typename K::FT* u,typename K::FT a,typename K::FT t, int dim){
    for(int i = 0; i < dim; i++){
        if( a == 0){
            x[i] = x[i] + t * u[i];
        }
        else{
            Params<K> p = getHMCTrajParams<K>(x[i],u[i],a);
            x[i] = p.C * K::cos(p.w*t + p.phi);
            u[i] = -p.w*p.C * K::sin(p.w*t + p.phi);
        }
    }
}

// compute the reflection wrt the normal n to the hyperplane
template<class K>
void reflect(typename K::FT* u,typename K::FT* n,int dim){
    typename K::FT normu = K::norm(u,dim);
    for(int i = 0; i < dim; i++){
        u[i] = u[i] / normu;
    }

    typename K::FT dotun = K::dot(u,n,dim);
    for(int i = 0; i < dim; i++){
        u[i] = -2*dotun*n[i] + u[i];
        u[i] = u[i] * normu;
    }
}

// compute the intersection time t between the trajectory and the  hplane identified by index
// NB: time t is in the coord system defined by the normal to the hplane
template<class K>
typename K::FT intersectionHMCPlane(typename K::FT *x,typename K::FT* u,double* A,double* b,typename K::FT a,int dim, int nhp, int index){
    std::vector<typename K::FT> n(dim);
    for(int i = 0; i < dim; i++){
        n[i] = A[index + nhp*i];
    }
    typename K::FT n_ = K::norm(&n[0],dim);
    for(int i = 0; i < dim; i++){
        n[i] = n[i]/n_;
    }
    typename K::FT xi = K::dot(x,&n[0],dim);
    typename K::FT ui = K::dot(u,&n[0],dim);
    Params<K> p = getHMCTrajParams<K>(xi,ui,a);
    
    // Note that a double is used here, since even for the iRRAM kernel
    // the funcion eps_zero() returns a double
    //double epsilon = 0.0000001;// formerly
    double epsilon = K::eps_zero();
    
    typename K::FT current_b= b[index] / n_;
    typename K::FT t = -1;
    if (p.C < current_b){
        t = -1;
    }
    else{
        typename K::FT t1 = (K::acos(current_b/p.C) - p.phi)/p.w;
        if(t1 < epsilon){
            t1 = t1 + 2*K::pi()/p.w;
        }
        //velocity along normal at collision time
        typename K::FT u_n = -p.w*p.C * K::sin(p.w*t1 + p.phi);
        if(u_n > 0) t = t1;

        typename K::FT t2 = (-K::acos(current_b/p.C) - p.phi)/p.w;
        if(t2 < epsilon){
            t2 = t2 + 2*K::pi()/p.w;
        }
        u_n = -p.w*p.C * K::sin(p.w*t2 + p.phi);
        if(u_n > 0) t = t2;
    }
    return t;
}

// calls the previous function on each hp, and takes the min t;
// if an intersectin is found:  returns (time,  normal to the nearest hplane)
template<class K>
std::pair<typename K::FT,std::vector<typename K::FT>> intersectionHMCPlanes(typename K::FT *x,typename K::FT *u,typename K::FT a,int dim,double* A, double* b, int nhp){

    typename K::FT t = intersectionHMCPlane<K>(x,u,A,b,a,dim,nhp,0);
    int index = 0;
    for (int i = 1; i < nhp; i++){
        typename K::FT ti = intersectionHMCPlane<K>(x,u,A,b,a,dim,nhp,i);
        if (ti > 0){
            if (ti < t || t < 0){
                index = i;
                t = ti;
            }
        }
    }

    std::vector<typename K::FT> n(dim);
    for(int i = 0; i < dim; i++){
        n[i] = A[index + nhp*i];
    }
    typename K::FT n_ = K::norm(n.data(),dim);
    for(int i = 0; i < dim; i++){
        n[i] = n[i]/n_;
    }

    return {t,n};

}

// main function -- written in a recursive fashion
// See algorithm 3 in draft
// todo rename HMC_real_RAM
// todo introduce dist_to_K_threshold 0.0000001

/*! \fn int T_HMC_internal(typename K::FT *x,typename K::FT *u,double* A,double* b, int dim, int nhp,typename K::FT a,typename K::FT dist,int max_reflections){
\brief Take a step for HMC in a convex for a gaussian of variance sigma = 1/sqrt(2a). Returns the internal number of steps (aka the number of reflections).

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


template<class K>
int T_HMC_internal(typename K::FT *x,typename K::FT *u,double* A,double* b, int dim, int nhp,typename K::FT a,typename K::FT dist,int max_reflections){

    if constexpr(K::force_convexe_predicate){
        if(!is_in_convexe<K>(x,A,b,dim,nhp)){
            std::cout << "DTART Error: point not in convex!" << std::endl;
        }
    }

    assert(a>0);
    int nsteps = 0;
    while(dist > 0){
        if(nsteps >= max_reflections) break;
        nsteps = nsteps + 1;
        std::pair<typename K::FT,std::vector<typename K::FT>> res = intersectionHMCPlanes<K>(x,u,a,dim,A,b,nhp);
        typename K::FT t = res.first;
        std::vector<typename K::FT> n = res.second;
        //no intersection: final move
        if(t < 0 || dist < t){
            updateTrajNoReflection<K>(x,u,a,dist,dim);
            // nb: constexpr() predicate evaluated at compile time
            // when using iRRAM: it forces to increase the precision of the computation to be sure that the point is in the convex
            if constexpr(K::force_convexe_predicate){
                if(!is_in_convexe<K>(x,A,b,dim,nhp)){
                    std::cout << "Error: point not in convex!" << std::endl;
                }
            }
            dist = 0;
            break; //we break here to avoid  numerical problems when using iRRAM with the condition of the while look dist > 0.
        }
        //intersection with an hyperplane: go there + reflection
        else{
            dist = dist - t;
            double eps = K::eps_zero();//0.000001;
            double t_ = K::get_closest_inferior_double(t);
            if(t_ > eps){
                t = t - eps;
                updateTrajNoReflection<K>(x,u,a,t_,dim);
                // nb: constexpr() predicate evaluated at compile time
                // when using iRRAM: it forces to increase the precision of the computation to be sure that the point is in the convex
                if constexpr(K::force_convexe_predicate){
                    if(!is_in_convexe<K>(x,A,b,dim,nhp)){
                        std::cout << "Error: point not in convex!" << std::endl;
                    }
                }
                reflect<K>(u,n.data(),dim);
            }
            else{
                reflect<K>(u,n.data(),dim);
            }
        }
    }

    return nsteps;
}


}//namespace GT
}//namespace SBL

#endif

