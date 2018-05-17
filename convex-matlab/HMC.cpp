#include "mex.h"
#include "HMC_internal.hpp"

void mexFunction(int nlhs, mxArray *plhs[],int nrhs, const mxArray* prhs[]){
    
    double* x = mxGetPr(prhs[0]);
    double* u = mxGetPr(prhs[1]);
    
    double* A = mxGetPr(prhs[2]);
    double* b = mxGetPr(prhs[3]);
    
    double a = mxGetScalar(prhs[4]);;
    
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
    
    //x[0] = 1;
    //updateTrajNoReflection(x,u,a,1,dim);
    double dist = 0.5;
    nsteps[0] = HMC_internal(x_,&u_[0],A,b, dim, nbr_hyperplanes,a,dist);
    //x[0] = mxGetN(prhs[0]);
    //x[1] = mxGetM(prhs[0]);
    
    return;
}