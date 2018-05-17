#include <iostream>

#include "HMC_internal.hpp"

int main_internal(){
	//CUBE
	int dim = 2;
	int nbr_hyperplanes = 2*dim;
	
	double* x = new double[dim];
	double* u = new double[dim];
	
	for(int i = 0; i < dim; i++){
		x[i] = 0.1;
		u[i] = 0;
	}
	
	x[0] = 0.99999999;
	u[0] = 1;
	
	double* A = new double[dim*nbr_hyperplanes];
	double* b = new double[nbr_hyperplanes];
	
	for(int i = 0; i < dim; i++){
		
		for(int j = 0; j < dim; j++){
			if(i == j){
				A[2*i + nbr_hyperplanes*j] = 1;
				A[2*i + 1 + nbr_hyperplanes*j] = -1;
			}
			else{
				A[2*i + nbr_hyperplanes*j] = 0;
				A[2*i + 1 + nbr_hyperplanes*j] = 0;
			}
		}
		b[2*i] = 1;
		b[2*i + 1] = 1;
	}
	
	/*std::cout << "A : " << std::endl;
	 * for(int i = 0; i < dim*nbr_hyperplanes; i++){
	 *	std::cout << A[i] << " ";
}
std::cout << std::endl << " B " << std::endl;
for(int i = 0; i < nbr_hyperplanes; i++){
	std::cout << b[i] << " " ;
}
std::cout << std::endl;*/
	
	double a = 1;
	
	//int dim = mxGetM(prhs[0]);
	//int nbr_hyperplanes = mxGetM(prhs[2]);
	
	/*plhs[0] = mxCreateDoubleMatrix( dim, 1, mxREAL );
	 * double* x_ = mxGetPr(plhs[0]);
	 * plhs[1] = mxCreateDoubleMatrix( dim, 1, mxREAL );
	 * double* u_ = mxGetPr(plhs[1]);
	 * for(int i = 0; i < dim; i++){
	 *	x_[i] = x[i];
	 *	u_[i] = u[i];
}

plhs[2] = mxCreateNumericMatrix(1, 1, mxINT16_CLASS, mxREAL);*/
	int nsteps;
	
	//x[0] = 1;
	//updateTrajNoReflection(x,u,a,1,dim);
	double dist = 0.5;
	nsteps = HMC_internal(x,&u[0],A,b, dim, nbr_hyperplanes,a,dist);
	//nsteps = iRRAM_exec(HMC_internal,x,&u[0],A,b, dim, nbr_hyperplanes,a,dist);
	//x[0] = mxGetN(prhs[0]);
	//x[1] = mxGetM(prhs[0]);
	
	std::cout << std::endl << "final pos" << std::endl;
	for(int i = 0 ; i < dim; i++){
		iRRAM::cout << x[i] << std::endl;
	}
	return 1;
}

int main(int argc,char **argv){
	
	iRRAM_initialize(argc,argv);
	iRRAM::iRRAM_exec(main_internal);

	return 1;
}
