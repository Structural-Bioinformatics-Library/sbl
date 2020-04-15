#include <cmath>
#include <algorithm>
#include <vector>
#include <iostream> 

#include "iRRAM/lib.h"
//#define double iRRAM::REAL
//#define std::sqrt iRRAM::sqrt


namespace HMC_MP{

// params for 1D harmonic oscillator
struct Params{
    iRRAM::REAL C; // amplitude of 1D oscillation
    iRRAM::REAL w; // inverser of frequence
    iRRAM::REAL phi; // phase
};

// norm of vector
iRRAM::REAL norm(std::vector<iRRAM::REAL>& x, int dim){
    iRRAM::REAL n = 0;
    for(int i = 0; i < dim; i++){
        n += x[i]*x[i];
    }
    return iRRAM::sqrt(n);
}

// dot product
iRRAM::REAL dot(std::vector<iRRAM::REAL>& a,std::vector<iRRAM::REAL>& b, int dim){
    iRRAM::REAL d = 0;
    for(int i = 0; i < dim; i++){
        d += a[i]*b[i];
    }
    return d;
}

// matrix[][]
double& get(double* A,int i, int j, int n, int m){
    return A[i+j*n];
}


bool is_in_convexe(std::vector<iRRAM::REAL>& pt,double* A,double* b,int dim,int nhp){
    iRRAM::REAL tot = 0;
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
Params getHMCTrajParams(iRRAM::REAL xi,iRRAM::REAL ui,iRRAM::REAL a){
    Params p;
    //iRRAM::cout << xi << " " << ui << " " << a<< std::endl;
    //std::cout << "D" << std::endl;
    //iRRAM::cout << 2*a << " " << xi*xi + ui*ui/p.w/p.w << " " << ui << " " << xi << std::endl;
    p.w = iRRAM::sqrt(2*a);
    p.C = iRRAM::sqrt(xi*xi + ui*ui/p.w/p.w);
    p.phi = iRRAM::atan(-ui/xi/p.w);
    //iRRAM::cout << ui <<" " << p.phi << std::endl;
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
void updateTrajNoReflection(std::vector<iRRAM::REAL>& x,std::vector<iRRAM::REAL>& u, iRRAM::REAL a, iRRAM::REAL t, int dim){
    for(int i = 0; i < dim; i++){
        /*if( a == 0){
            x[i] = x[i] + t * u[i];
        }*/
        //else{
        Params p = getHMCTrajParams(x[i],u[i],a);
        x[i] = p.C * iRRAM::cos(p.w*t + p.phi);
        u[i] = -p.w*p.C * iRRAM::sin(p.w*t + p.phi);
	  //iRRAM::cout << x[i] << " ";
        //}
    }
    //std::cout << std::endl;
    //TODO: assert(is_in_convexe)
    //TODO: round to double if possible
}

// compute the reflection wrt the normal n to the hyperplane
void reflect(std::vector<iRRAM::REAL>& u,std::vector<iRRAM::REAL>& n,int dim){
    iRRAM::REAL normu = norm(u,dim);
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
    iRRAM::REAL dotun = dot(u,n,dim);
    for(int i = 0; i < dim; i++){
        u[i] = -2*dotun*n[i] + u[i];
        u[i] = u[i] * normu;
    }
}

// compute the intersection time t between the trajectory and the  hplane identified by index
// NB: time t is in the coord system defined by the normal to the hplane
iRRAM::REAL intersectionHMCPlane(std::vector<iRRAM::REAL>& x,std::vector<iRRAM::REAL> u,double* A,double* b,iRRAM::REAL a,int dim, int nhp, int index){
    std::vector<iRRAM::REAL> n(dim);
    for(int i = 0; i < dim; i++){
        n[i] = A[index + nhp*i];
    }
    iRRAM::REAL n_ = norm(n,dim);
    for(int i = 0; i < dim; i++){
        n[i] = n[i]/n_;
    }
    iRRAM::REAL xi = dot(x,n,dim);
    iRRAM::REAL ui = dot(u,n,dim);
    //std::cout << "B"<<std::endl;
    Params p = getHMCTrajParams(xi,ui,a);
    //std::cout << "C" << std::endl;
    //double epsilon = 0.0000001;
    iRRAM::REAL current_b= b[index] / n_;
    iRRAM::REAL t = -1;
    //iRRAM::cout << p.C << " " << current_b << std::endl;
    if (p.C < current_b){
        t = -1;
    }
    else{
        iRRAM::REAL t1 = (iRRAM::acos(current_b/p.C) - p.phi)/p.w;
	  //iRRAM::cout << "t1 " << t1 <<std::endl;
        if(t1 < 0){
            t1 = t1 + 2*iRRAM::pi()/p.w;
        }
        //velocity along normal at collision time
        iRRAM::REAL u_n = -p.w*p.C * iRRAM::sin(p.w*t1 + p.phi);
        if(u_n > 0) t = t1;

        iRRAM::REAL t2 = (-iRRAM::acos(current_b/p.C) - p.phi)/p.w;
        if(t2 < 0){
            t2 = t2 + 2*iRRAM::pi()/p.w;
        }
        u_n = -p.w*p.C * iRRAM::sin(p.w*t2 + p.phi);
        if(u_n > 0) t = t2;
    }
    
    return t;
}

// calls the previous function on each hp, and takes the min t; 
// if an intersectin is found:  returns (time,  normal to the nearest hplane)
std::pair<iRRAM::REAL,std::vector<iRRAM::REAL>> intersectionHMCPlanes(std::vector<iRRAM::REAL>& x,std::vector<iRRAM::REAL> u,iRRAM::REAL a,int dim,double* A, double* b, int nhp){

    //std::cout << "starting intersections" << std::endl;
    //K.num_steps_hmc = K.num_steps_hmc + 1;
    if (a == 0){
        //[t,n] = get_boundary_dist_and_normal(K,x,u);
    }
    else{
        iRRAM::REAL t = intersectionHMCPlane(x,u,A,b,a,dim,nhp,0);
	  //iRRAM::cout << "t " << t << std::endl;
        int index = 0;
        for (int i = 1; i < nhp; i++){
            iRRAM::REAL ti = intersectionHMCPlane(x,u,A,b,a,dim,nhp,i);
            if (ti > 0){
                if (ti < t || t < 0){
                    index = i;
                    t = ti;
                }
            }
        }
        //std::cout << "index" << index << std::endl;
        std::vector<iRRAM::REAL> n(dim);
        for(int i = 0; i < dim; i++){
            n[i] = A[index + nhp*i];
        }
        iRRAM::REAL n_ = norm(n,dim);
        for(int i = 0; i < dim; i++){
            n[i] = n[i]/n_;
        }
        return {t,n};
    }
}

double get_closest_inferior_double(iRRAM::REAL& t){

	double t_ = t.as_double();
	while(t_ > t){
		t_ = std::nextafter(t_,0);
	}
	return t_;
}

// main function
// See algorithm 3 in draft
int HMC_internal(std::vector<iRRAM::REAL>& x,std::vector<iRRAM::REAL>& u,double* A,double* b, int dim, int nhp,iRRAM::REAL a,iRRAM::REAL dist,int max_reflections){
    int nsteps = 0;
    //updateTrajNoReflection(x,u,a,dist,dim);
    //int numReflection = 0;
    while(dist > 0.0000001){
		//iRRAM::cout << "dist" << dist << std::endl;
        //not in while loop because of iRRAM
        if(nsteps >= max_reflections) break;
        nsteps = nsteps + 1;
        std::pair<iRRAM::REAL,std::vector<iRRAM::REAL>> res = intersectionHMCPlanes(x,u,a,dim,A,b,nhp);
        iRRAM::REAL t = res.first;
	  //iRRAM::cout << "inters time " << t << std::endl;
        std::vector<iRRAM::REAL> n = res.second;
        if(t < 0 || dist < t){
            updateTrajNoReflection(x,u,a,dist,dim);
		if(!is_in_convexe(x,A,b,dim,nhp)){
			std::cout << "Error: point not in convex!" << std::endl;
		}
            dist = 0;
        }
        else{
            dist = dist - t;
		
		//TODO: remove epsilon, by taking t_inf = borne inf as double de t
		//use as_double puis check < puis std::nextafter
            //iRRAM::REAL eps = 0.000001;
		
		double t_ = get_closest_inferior_double(t);
		//if(t > eps){
            if(t_ > 0){
                //t = t - eps;//10^-6;//%avoid numerical errors
                updateTrajNoReflection(x,u,a,t_,dim);
                //updateTrajNoReflection(x,u,a,t,dim);
		    if(!is_in_convexe(x,A,b,dim,nhp)){
			    std::cout << "Error: point not in convex!" << std::endl;
		    }
                reflect(u,n,dim);
            }
            else{
                reflect(u,n,dim);
            }
            //HMC_internal(x,u,A,b,dim,nhp,a,dist - t);
        }
    }
    return nsteps;
}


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

//iRRAM is rather specific on the call convention and all arguments must be const. We therefore make a nicer function to call
int HMC_internal(const Data_MP& data){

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

    return HMC_internal(x,u,A,b,dim,nhp,a,dist,max_reflections);
}

int HMC_MP(std::vector<iRRAM::REAL>& x,std::vector<iRRAM::REAL>& u,double* A,double* b, int dim, int nhp,iRRAM::REAL a,iRRAM::REAL dist,int max_reflections){

    std::vector<iRRAM::REAL> x_ = x;//first copy data so that we can move back if needed;
    std::vector<iRRAM::REAL> u_ = u;

    int nsteps = HMC_internal(x,u,A,b,dim,nhp,a,dist,max_reflections);

    if(nsteps >= max_reflections){
        for(int i = 0 ; i < dim; i++){
                x[i] = x_[i];
                u[i] = u_[i];
        }
    }

    return nsteps;
}

}
