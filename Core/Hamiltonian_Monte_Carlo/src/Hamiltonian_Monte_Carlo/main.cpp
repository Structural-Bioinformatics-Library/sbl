#include <iostream>

#include "HMC_internal_MP.hpp"

struct Data{
	double* x;
	double* u;
	int dim;
	int nbr_hyperplanes;
	double* A;
	double* b;
	double a;
	double travel_time;
        double* final_x;
        int max_reflections;
};

int main_internal(const Data& init_val){
	//CUBE
	//int dim = 2;
	int dim = init_val.dim;
        int nbr_hyperplanes = init_val.nbr_hyperplanes;
        int M = init_val.max_reflections;
	
    std::vector<iRRAM::REAL> x(dim);// = new iRRAM::REAL[dim];
    std::vector<iRRAM::REAL> u(dim);// = new iRRAM::REAL[dim];
	
	for(int i = 0; i < dim; i++){
		x[i] = init_val.x[i];
		u[i] = init_val.u[i];
		//x[i] = 0.1;
		//u[i] = 0.1;
	}
	
    /*x[0] = 0.9;//0.99999999999999;
    x[1] = 0.99999999999999;
    u[1] = 0.999;
        u[0] = 1;*/
	
	double* A = init_val.A;//new double[dim*nbr_hyperplanes];
	double* b = init_val.b;//new double[nbr_hyperplanes];
	
	/*for(int i = 0; i < dim; i++){
		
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
	}*/
	
	
    iRRAM::REAL a = init_val.a;// 0.0001;
	
	int nsteps;
	
	//x[0] = 1;
    iRRAM::REAL dist = init_val.travel_time;
    try{
	    //updateTrajNoReflection(x,u,a,1,dim);
	    
        bool isinK = HMC_MP::is_in_convexe(x,A,b,dim,nbr_hyperplanes);
        std::cout << "is in convex " << isinK << std::endl;
          nsteps = HMC_MP::HMC_internal(x,u,A,b, dim, nbr_hyperplanes,a,dist,M);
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
		init_val.final_x[i] = x[i].as_double();
		std::cout << init_val.final_x[i] << std::endl;
	}
	
	return 1;
}



int main(int argc,char **argv){
	
	Data d;
	d.dim = 2;
	d.x = new double[d.dim];
	d.u = new double[d.dim];
	d.final_x = new double[d.dim];
        d.a = 0.0001;
        d.max_reflections = 100;
	
	for(int i = 0; i < d.dim; i++){
		d.x[i] = 0.1;
		d.u[i] = 0.1;
	}
	
	d.x[0] = 0.9;//0.99999999999999;
	d.x[1] = 0.99999999999999;
	d.u[0] = 0.00001;
	d.u[1] = 1;
	
	d.nbr_hyperplanes = 2*d.dim;
	
	double* A = new double[d.dim*d.nbr_hyperplanes];
	double* b = new double[d.nbr_hyperplanes];
	
	for(int i = 0; i < d.dim; i++){
		
		for(int j = 0; j < d.dim; j++){
			if(i == j){
				A[2*i + d.nbr_hyperplanes*j] = 1;
				A[2*i + 1 + d.nbr_hyperplanes*j] = -1;
			}
			else{
				A[2*i + d.nbr_hyperplanes*j] = 0;
				A[2*i + 1 + d.nbr_hyperplanes*j] = 0;
			}
		}
		b[2*i] = 1;
		b[2*i + 1] = 1;
	}
	
	d.A = A;
	d.b = b;
	
	d.travel_time = 4;
	
	iRRAM_initialize(argc,argv);
	//test(test2,p);
	iRRAM::iRRAM_exec(main_internal,d);
	//main_internal();

	for(int i = 0 ; i < d.dim; i++){
		std::cout << d.final_x[i] << " " ;
	}
	
	return 1;
}
