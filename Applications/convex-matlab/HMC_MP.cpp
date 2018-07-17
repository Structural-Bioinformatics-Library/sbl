#include "mex.h"
#include "HMC_internal_MP.hpp"

void mexFunction(int nlhs, mxArray *plhs[],int nrhs, const mxArray* prhs[]){
    
    double* x = mxGetPr(prhs[0]);
    double* u = mxGetPr(prhs[1]);
    
    double* A = mxGetPr(prhs[2]);
    double* b = mxGetPr(prhs[3]);
    
    double a = mxGetScalar(prhs[4]);
    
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
    

    //multiprecision things
    int argc = 0;
    char* argv[0];
    iRRAM_initialize(argc,argv);

    iRRAM::REAL dist_MP = 0.5;
    iRRAM::REAL a_MP = a;
    std::vector<iRRAM::REAL> x_MP(dim);
    std::vector<iRRAM::REAL> u_MP(dim);

    nsteps[0] = iRRAM_exec(HMC_internal,x_MP,u_MP,A,b, dim, nbr_hyperplanes,a_MP,dist_MP);

    //convert back to double precision. It's not ideal but that's how MATLAB works...
    for(int i = 0; i < dim; i++){
        x_[i] = x_MP[i].as_double();
        u_[i] = u_MP[i].as_double();
    }

    
    return;
}
