#include "mex.h"
#include "../../include/SBL/GT/HMC_internal_DP.hpp"
#include "../../include/SBL/GT/HMC_internal_MP.hpp"


/*int main_internal(const Data_MP& init_val){
    int dim = init_val.dim;
    int nbr_hyperplanes = init_val.nbr_hyperplanes;

    std::vector<iRRAM::REAL> x(dim);
    std::vector<iRRAM::REAL> u(dim);

    for(int i = 0; i < dim; i++){
        x[i] = init_val.x[i];
        u[i] = init_val.u[i];
    }

    double* A = init_val.A;
    double* b = init_val.b;


    iRRAM::REAL a = init_val.a;

    int nsteps;

    iRRAM::REAL dist = init_val.travel_time;

    nsteps = HMC_MP::HMC_internal(x,u,A,b, dim, nbr_hyperplanes,a,dist,init_val.max_reflections);

    //std::cout << std::endl << "final pos" << std::endl;
    for(int i = 0 ; i < dim; i++){
        init_val.x_[i] = x[i].as_double();
        init_val.u_[i] = u[i].as_double();
        //iRRAM::cout << x[i] << " ";
    }
    std::cout << std::endl;

    return nsteps;
}*/


using namespace SBL::GT;

void mexFunction(int nlhs, mxArray *plhs[],int nrhs, const mxArray* prhs[]){

    double* x = mxGetPr(prhs[0]);
    double* u = mxGetPr(prhs[1]);

    double* A = mxGetPr(prhs[2]);
    double* b = mxGetPr(prhs[3]);

    double a = mxGetScalar(prhs[4]);
    double dist = mxGetScalar(prhs[5]);

    int max_reflections = mxGetScalar(prhs[6]);

    int dim = mxGetM(prhs[0]);
    int nbr_hyperplanes = mxGetM(prhs[2]);

    plhs[0] = mxCreateDoubleMatrix( dim, 1, mxREAL );
    double* x_ = mxGetPr(plhs[0]);
    plhs[1] = mxCreateDoubleMatrix( dim, 1, mxREAL );
    double* u_ = mxGetPr(plhs[1]);
    for(int i = 0; i < dim; i++){
        x_[i] = x[i];
        u_[i] = u[i];
    }

    plhs[2] = mxCreateNumericMatrix(1, 1, mxINT16_CLASS, mxREAL);
    int* nsteps = (int*) mxGetData(plhs[2]);

    //double dist = 0.5;

    std::cout << dim << " " << nbr_hyperplanes << " " << a << " " << dist << " " << max_reflections << std::endl;
    
    if(!is_in_convex_interior<Kernel_DP>(x_,A,b,dim,nbr_hyperplanes)){
        std::cout << "START: not in convex!";
    }

    //first try double precision
    nsteps[0] = HMC_internal_DP(x_,&u_[0],A,b, dim, nbr_hyperplanes,a,dist,max_reflections);

    //check if we are in convex, and if not start again with multiprecision calculation
    if(!is_in_convex_interior<Kernel_DP>(x_,A,b,dim,nbr_hyperplanes)){

        for(int i = 0; i < dim; i++){
            x_[i] = x[i];
            u_[i] = u[i];
        }

        SBL::GT::Data_MP data;
        data.A = A;
        data.b = b;
        data.a = a;
        data.dim = dim;
        data.nbr_hyperplanes = nbr_hyperplanes;
        data.max_reflections = max_reflections;
        data.u = u_;
        data.x = x_;
        data.travel_time = dist;
        //data.x_ = x_;
        //data.u_ = u_;

        char *argv[] = {"", NULL};
        int argc = sizeof(argv) / sizeof(char*) - 1;
        iRRAM_initialize(argc,argv);
        //std::cout << "A"  << std::endl;
        nsteps[0] = iRRAM::iRRAM_exec(HMC_internal_MP,data);
    }
    
    //if more than the max number f reflections, don't move
    if(nsteps[0] >= max_reflections){
        for(int i = 0 ; i < dim; i++){
            x_[i] = x[i];
            u_[i] = u[i];
            //iRRAM::cout << x[i] << " ";
        }
    }

    return;
}
