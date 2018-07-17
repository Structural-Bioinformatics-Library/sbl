#include <iostream>

#include "HMC_internal_MP.hpp"

int main_internal(){
	//CUBE
	int dim = 2;
	int nbr_hyperplanes = 2*dim;
	
    std::vector<iRRAM::REAL> x(dim);// = new iRRAM::REAL[dim];
    std::vector<iRRAM::REAL> u(dim);// = new iRRAM::REAL[dim];
	
	for(int i = 0; i < dim; i++){
		x[i] = 0.1;
		u[i] = 0.1;
	}
	
    x[0] = 0.9;//0.99999999999999;
    x[1] = 0.99999999999999;
    u[1] = 0.999;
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
	
	
    iRRAM::REAL a = 1;
	
	int nsteps;
	
	//x[0] = 1;
	//updateTrajNoReflection(x,u,a,1,dim);
    iRRAM::REAL dist = 0.5;
    try{
        bool isinK = is_in_convexe(x,A,b,dim,nbr_hyperplanes);
        std::cout << "is in convex " << isinK << std::endl;
        //nsteps = HMC_internal(x,u,A,b, dim, nbr_hyperplanes,a,dist);
    }
    catch ( iRRAM::Iteration it)  {
        std::cout << "===========================================\n";
        std::cout << "IRRAM Exception IT" << std::endl;
        throw;// it;
    }
    /*catch ( const iRRAM::iRRAM_Numerical_Exception exc)
	{
		std::cout << "numerical" << std::endl;
		
	}*/
	
	std::cout << std::endl << "final pos" << std::endl;
	for(int i = 0 ; i < dim; i++){
		iRRAM::cout << x[i] << std::endl;
	}
	return 1;
}

int main(int argc,char **argv){
	
	iRRAM_initialize(argc,argv);
	iRRAM::iRRAM_exec(main_internal);
	//main_internal();

	return 1;
}
