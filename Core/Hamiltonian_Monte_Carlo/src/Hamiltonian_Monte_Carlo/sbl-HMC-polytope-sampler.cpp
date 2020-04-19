// ./HMC_point_generator.exe -A ../../../demos/data/10cube_A.csv -b ../../../demos/data/10cube_b.csv -n 10

#include "HMC_internal_DP.hpp"
#include "HMC_internal_MP.hpp"
#include <string>
#include <fstream>
#include <random>
#include <boost/program_options.hpp>


#include "HMC_polytope_sampler.hpp"

    /*int irram_step(int fake_data){
        int dim = init_val.dim;
        int nbr_hyperplanes = init_val.nbr_hyperplanes;

        std::vector<iRRAM::REAL> x(dim);
        std::vector<iRRAM::REAL> u(dim);

        for(int i = 0; i < dim; i++){
            x[i] = x_current[i];
            u[i] = u_current[i];
        }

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

typedef T_HMC_polytope_sampler<void> Sampler;

int main(int argc, char *argv[]){

    boost::program_options::options_description description("Options");
    std::string A;
    std::string b;
    uint64_t num_steps;
    double travel_time;
    int max_reflections;
    std::string output_file;
    double sigma;


    description.add_options()
      ("help,h", "produce help message")
      ("A,A", boost::program_options::value<std::string>(&A), "File containnig the A part of the hyperplane equation Ax = b")
      ("b,b", boost::program_options::value<std::string>(&b), "File containnig theb part of the hyperplane equation Ax = b")
      ("travel_time,t", boost::program_options::value<double>(&travel_time)->default_value(1.), "travel time per step")
      ("max_reflections,M", boost::program_options::value<int>(&max_reflections)->default_value(100), "Maximum number of reflections per step")
      ("sigma", boost::program_options::value<double>(&sigma)->default_value(1), "Variance of the Gaussian (centered in 0)")
      ("num_steps,n", boost::program_options::value<uint64_t>(&num_steps), "Number of steps")
      // xfc at aug.: -o does not work here
      ("output,o", boost::program_options::value<std::string>(&output_file), "Output file")
    ;

    boost::program_options::variables_map vm;
    boost::program_options::store(boost::program_options::parse_command_line(argc, argv, description), vm);
    boost::program_options::notify(vm);

    // print help
    if (vm.count("help")) {
      std::cout << description << "\n";
      return 1;
    }
    // 
    if (!vm.count("A")){
      std::cout << "Matrix A for Ax=b must be passed. Exiting.\n";
      return 1;
    }
    if (!vm.count("b")){
      std::cout << "Vector b for Ax=b must be passed. Exiting.\n";
      return 1;
    }
    
    Sampler s(A,b,sigma,max_reflections,travel_time);
    for(int i = 0; i < num_steps; i++){
      s.step();
      // xfc at aug.: < 1  replated by get_dimension()
      for(int i = 0; i < s.get_dimension(); i++){
	std::cout << s.get_current_ith_coord(i) << " " ;
      }
      std::cout << "\n";
    }
    return 1;
}


