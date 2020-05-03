// ./sbl-HMC-polytope-sampler.exe -A ../../../demos/data/cube_dim10_A.csv -b ../../../demos/data/cube_dim10_b.csv -n 10 -o cube-dim10-10samples.txt



//#include "HMC_internal_DP.hpp"
//#include "HMC_internal_MP.hpp"
#include <string>
#include <fstream>
#include <random>
#include <boost/program_options.hpp>


#include "../../include/SBL/GT/HMC_polytope_sampler.hpp"


typedef SBL::GT::T_HMC_polytope_sampler<void> Sampler;

int main(int argc, char *argv[]){

    boost::program_options::options_description description("Options");
    std::string A;
    std::string b;
    uint64_t num_steps;
    double travel_time;
    int max_reflections;
    std::string output_file;
    double sigma;
    std::string starting_pt_file = "";


    description.add_options()
      ("help,h", "produce help message")
      ("A,A", boost::program_options::value<std::string>(&A), "File containnig the A part of the hyperplane equation Ax = b")
      ("b,b", boost::program_options::value<std::string>(&b), "File containnig theb part of the hyperplane equation Ax = b")
      ("travel_time,t", boost::program_options::value<double>(&travel_time)->default_value(1.), "travel time per step")
      ("max_reflections,M", boost::program_options::value<int>(&max_reflections)->default_value(100), "Maximum number of reflections per step")
      ("sigma", boost::program_options::value<double>(&sigma)->default_value(1), "Variance of the Gaussian (centered in 0)")
      ("num_steps,n", boost::program_options::value<uint64_t>(&num_steps), "Number of steps")
      ("starting_pt_file,q", boost::program_options::value<std::string>(&starting_pt_file)->default_value(""), "file describing starting point (CSV)")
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
    
    Sampler s(A,b,sigma,max_reflections,travel_time,starting_pt_file);
    for(int i = 0; i < num_steps; i++){
      s.step();
      s.record_current();
    }

    if (vm.count("output"))
      s.save_samples(output_file);
    return 1;
}


