#include <cmath>
#include <algorithm>
#include <vector>
#include <iostream> 

#include "iRRAM/lib.h"
#define double iRRAM::REAL
//#define std::sqrt iRRAM::sqrt

// params for 1D harmonic oscillator
struct Params{
    double C; // amplitude of 1D oscillation
    double w; // inverser of frequence
    double phi; // phase
};

// norm of vector
double norm(double *x, int dim){
    double n = 0;
    for(int i = 0; i < dim; i++){
        n += x[i]*x[i];
    }
    return iRRAM::sqrt(n);
}

// dot product
double dot(double* a,double* b, int dim){
    double d = 0;
    for(int i = 0; i < dim; i++){
        d += a[i]*b[i];
    }
    return d;
}

// matrix[][]
double& get(double* A,int i, int j, int n, int m){
    return A[i+j*n];
}

// input: xi: i-th coordinate of position; ui: velocity; a: spring constant
// Out: Return a Params struct
Params getHMCTrajParams(double xi,double ui,double a){
    Params p;
    p.w = iRRAM::sqrt(2*a);
    p.C = iRRAM::sqrt(xi*xi + ui*ui/p.w/p.w);
    p.phi = iRRAM::atan(-ui/xi/p.w);
    iRRAM::cout << "ui phi" << ui << " " << p.phi << std::endl;
    if(ui < 0 && p.phi < 0){
        p.phi = p.phi + iRRAM::pi();
    }
    if(ui > 0 && p.phi > 0){
        p.phi = p.phi - iRRAM::pi();
    }
    
    return p;
}

// update the trajectory without taking into account boundary (ie hyperplane) constraints
// x: position, u: velocity, a: spring constant, t: delta t in fact
// Out: 
void updateTrajNoReflection(double* x,double* u, double a, double t, int dim){
    for(int i = 0; i < dim; i++){
        /*if( a == 0){
            x[i] = x[i] + t * u[i];
        }*/
        //else{
        Params p = getHMCTrajParams(x[i],u[i],a);
        x[i] = p.C * iRRAM::cos(p.w*t + p.phi);
        u[i] = -p.w*p.C * iRRAM::sin(p.w*t + p.phi);
        //}
    }
}

// compute the reflection wrt the normal n to the hyperplane
void reflect(double* u,double* n,int dim){
    double normu = norm(u,dim);
    //std::cout << "n " ;
    for(int i = 0; i < dim; i++){
        u[i] = u[i] / normu;
        //std::cout << n[i] << " ";
    }
    /*std::cout << std::endl << "u ";
    for(int i = 0; i < dim; i++){
        std::cout << u[i] << " ";
    }
    std::cout << std::endl << std::endl;*/
    double dotun = dot(u,n,dim);
    for(int i = 0; i < dim; i++){
        u[i] = -2*dotun*n[i] + u[i];
        u[i] = u[i] * normu;
    }
}

// compute the intersection time t between the trajectory and the  hplane identified by index
// NB: time t is in the coord system defined by the normal to the hplane
double intersectionHMCPlane(double *x,double* u,double* A,double* b,double a,int dim, int nhp, int index){
    std::vector<double> n(dim);
    for(int i = 0; i < dim; i++){
        n[i] = A[index + nhp*i];
    }
    double n_ = norm(&n[0],dim);
    for(int i = 0; i < dim; i++){
        n[i] = n[i]/n_;
    }
    double xi = dot(x,&n[0],dim);
    double ui = dot(u,&n[0],dim);
    Params p = getHMCTrajParams(xi,ui,a);
    //double epsilon = 0.0000001;
    double current_b= b[index] / n_;
    double t = -1;
    if (p.C < current_b){
        t = -1;
        iRRAM::cout << "no intersection" << std::endl;
    }
    else{
        iRRAM::cout << "t1...";
        double t1 = (iRRAM::acos(current_b/p.C) - p.phi)/p.w;
        if(t1 < 0){
            t1 = t1 + 2*iRRAM::pi()/p.w;
        }
        //velocity along normal at collision time
        double u_n = -p.w*p.C * iRRAM::sin(p.w*t1 + p.phi);
        if(u_n > 0) t = t1;

        iRRAM::cout << "t2...";
        double t2 = (-iRRAM::acos(current_b/p.C) - p.phi)/p.w;
        if(t2 < 0){
            t2 = t2 + 2*iRRAM::pi()/p.w;
        }
        u_n = -p.w*p.C * iRRAM::sin(p.w*t2 + p.phi);
        if(u_n > 0) t = t2;
        iRRAM::cout << "t1 " << t1 << " t2 " << t2 << std::endl;
        iRRAM::cout << "t " << t << std::endl;
    }
    
    //return 1;
    return t;
}

// calls the previous function on each hp, and takes the min t; 
// if an intersectin is found:  returns (time,  normal to the nearest hplane)
std::pair<double,std::vector<double>> intersectionHMCPlanes(double *x,double *u,double a,int dim,double* A, double* b, int nhp){

    /*std::vector<double> n(dim);
    for(int i = 0; i < dim; i++){
        n[i] = A[0+ nhp*i];
    }
    return {1000,n};*/

    std::cout << "starting intersections" << std::endl;
    //K.num_steps_hmc = K.num_steps_hmc + 1;
    if (a == 0){
        //[t,n] = get_boundary_dist_and_normal(K,x,u);
    }
    else{
        double t = intersectionHMCPlane(x,u,A,b,a,dim,nhp,0);
        iRRAM::cout << "tt_ " << t <<std::endl;
        int index = 0;
        for (int i = 1; i < nhp; i++){
            std::cout << "a" << nhp << " " << i << std::endl;
            double ti = intersectionHMCPlane(x,u,A,b,a,dim,nhp,i);
            std::cout << "b"<<std::endl;
            //float fti = ti;
            //std::cout << "ti " << iRRAM::MP_mp_to_double(ti) <<std::endl;
            if (ti > 0){
                if (ti < t || t < 0){
                    index = i;
                    t = ti;
                }
            }
            iRRAM::cout << "tt_ " << t <<std::endl;
        }
        //std::cout << "index" << index << std::endl;
        std::vector<double> n(dim);
        for(int i = 0; i < dim; i++){
            n[i] = A[index + nhp*i];
        }
        double n_ = norm(&n[0],dim);
        for(int i = 0; i < dim; i++){
            n[i] = n[i]/n_;
        }
        std::cout << "returning" << std::endl;
        return {t,n};
    }
}

// main function
// See algorithm 3 in draft
int HMC_internal(double *x,double *u,double* A,double* b, int dim, int nhp,double a,double dist){
    int nsteps = 0;
    //updateTrajNoReflection(x,u,a,dist,dim);
    //int numReflection = 0;
    while(dist > 0.0000001){
        //not in while loop because of iRRAM
        if(nsteps >= 10) break;
        nsteps = nsteps + 1;
        std::cout << "A" << std::endl;
        std::pair<double,std::vector<double>> res = intersectionHMCPlanes(x,u,a,dim,A,b,nhp);
        iRRAM::cout << res.first << " " << dist;
        std::cout << "B" << std::endl;
        double t = res.first;
        std::cout << nsteps << std::endl;
        std::vector<double> n = res.second;
        if(t < 0 || dist < t){
            std::cout << "C" << std::endl;
            updateTrajNoReflection(x,u,a,dist,dim);
            dist = 0;
        }
        else{
            dist = dist - t;
            double eps = 0.000001;
            if(t > eps){
                t = t - eps;//10^-6;//%avoid numerical errors
                updateTrajNoReflection(x,u,a,t,dim);
                reflect(u,&n[0],dim);
            }
            else{
                reflect(u,&n[0],dim);
            }
            //HMC_internal(x,u,A,b,dim,nhp,a,dist - t);
        }
    }
    return nsteps;
}

