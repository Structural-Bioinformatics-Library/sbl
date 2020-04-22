#include <cmath>
#include <algorithm>
#include <vector>
#include <iostream> 

#include "HMC_internal.hpp"
#include "DP_Kernel.hpp"

// params for 1D harmonic oscillator
/*struct Params{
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
    return std::sqrt(n);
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

bool is_in_convexe(double* pt,double* A,double* b,int dim,int nhp){
	double tot = 0;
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

// input: xi: i-th coordinate of position; ui: velocity; a: spring constant


// Out: Return a Params struct
Params getHMCTrajParams(double xi,double ui,double a){
    Params p;
    p.w = std::sqrt(2*a);
    p.C = std::sqrt(xi*xi + ui*ui/p.w/p.w);
    p.phi = std::atan(-ui/xi/p.w);
    if(ui < 0 && p.phi < 0){
        p.phi = p.phi + M_PI;
    }
    if(ui > 0 && p.phi > 0){
        p.phi = p.phi - M_PI;
    }
    
    return p;
}

// update the trajectory without taking into account boundary (ie hyperplane) constraints
// x: position, u: velocity, a: spring constant, t: delta t in fact
// Out: 
void updateTrajNoReflection(double* x,double* u, double a, double t, double dim){
    for(int i = 0; i < dim; i++){
        if( a == 0){
            x[i] = x[i] + t * u[i];
        }
        else{
            Params p = getHMCTrajParams(x[i],u[i],a);
            x[i] = p.C * std::cos(p.w*t + p.phi);
            u[i] = -p.w*p.C * std::sin(p.w*t + p.phi);
        }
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
    double epsilon = 0.0000001;
    double current_b= b[index] / n_;
    double t = -1;
    if (p.C < current_b){
        t = -1;
    }
    else{
        double t1 = (std::acos(current_b/p.C) - p.phi)/p.w;
        if(t1 < epsilon){
            t1 = t1 + 2*M_PI/p.w;
        }
        double t2 = (-std::acos(current_b/p.C) - p.phi)/p.w;
        if(t2 < epsilon){
            t2 = t2 + 2*M_PI/p.w;
        }
        t = std::min(t1,t2);
    }
    
    return t;
}

// calls the previous function on each hp, and takes the min t; 
// if an intersectin is found:  returns (time,  normal to the nearest hplane)
std::pair<double,std::vector<double>> intersectionHMCPlanes(double *x,double *u,double a,int dim,double* A, double* b, int nhp){
    //K.num_steps_hmc = K.num_steps_hmc + 1;
    if (a == 0){
        //[t,n] = get_boundary_dist_and_normal(K,x,u);
    }
    else{
        double t = intersectionHMCPlane(x,u,A,b,a,dim,nhp,0);
        int index = 0;
        for (int i = 1; i < nhp; i++){
            double ti = intersectionHMCPlane(x,u,A,b,a,dim,nhp,i);
            if (ti > 0){
                if (ti < t || t < 0){
                    index = i;
                    t = ti;
                }

                ADD_EXECUTABLE( anyExecutable myMain.cpp )

                TARGET_LINK_LIBRARIES( anyExecutable LINK_PUBLIC ${Boost_LIBRARIES}
            }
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
        
        return {t,n};
    }
}*/

int HMC_internal_DP(double *x,double *u,double* A,double* b, int dim, int nhp,double a,double dist,int max_reflections){
    return T_HMC_internal<Kernel_DP>(x,u, A,b,dim,nhp,a,dist,max_reflections);
}

// main function -- written in a recursive fashion
// See algorithm 3 in draft
// todo rename HMC_real_RAM
// todo introduce dist_to_K_threshold 0.0000001
/*int HMC_internal(double *x,double *u,double* A,double* b, int dim, int nhp,double a,double dist,int max_reflections){

    int nsteps = 0;
    //updateTrajNoReflection(x,u,a,dist,dim);
    int numReflection = 0;
    while(dist > 0.0000001){
	    if(nsteps >= max_reflections) break;
        nsteps = nsteps + 1;
	  if(nsteps >= max_reflections) break;
        std::pair<double,std::vector<double>> res = intersectionHMCPlanes(x,u,a,dim,A,b,nhp);
        double t = res.first;
        std::vector<double> n = res.second;
        if(t < 0 || dist < t){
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

int HMC_DP(std::vector<double>& x,std::vector<double>& u,double* A,double* b, int dim, int nhp,double a,double dist,int max_reflections){

    std::vector<double> x_ = x;//first copy data so that we can move back if needed;
    std::vector<double> u_ = u;

    int nsteps = HMC_internal(x.data(),u.data(),A,b,dim,nhp,a,dist,max_reflections);

    if(nsteps >= max_reflections){
        std::cout << "too many refelctions";
        for(int i = 0 ; i < dim; i++){
                x[i] = x_[i];
                u[i] = u_[i];
        }
    }

    return nsteps;
}
*/
