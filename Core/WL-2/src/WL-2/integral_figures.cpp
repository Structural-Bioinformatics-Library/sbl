#include <iostream>
#include <random>
#include <vector>
#include <list>
#include <chrono>
#include <fstream>
#include <string>
#include <sstream>

//#include "WL.hpp"
//#include "Spin_systems.hpp"

//#include "NDexample.hpp"
//#include "Darting_example.hpp"
//#include "WL_ref.h"


#include <SBL/CSB/Adaptative_Move_Set.hpp>
//#include <SBL/CSB/surface_move_set.hpp>
//#include <SBL/CSB/curvature_move_set.h>

#include "2Dexample.h"

//#include "WL_density_of_states_updater.hpp"

#include <SBL/CSB/WL_v2.hpp>
#include <SBL/CSB/WL_XML_Serializer.hpp>

//#include "BLN69_example.hpp"

#include "boost/program_options.hpp"
#include <boost/format.hpp>
#include <boost/archive/xml_iarchive.hpp>
#include <boost/archive/xml_oarchive.hpp>
#include <boost/serialization/vector.hpp>
#include <boost/numeric/interval.hpp>

#include <omp.h>

//DEBUG
//#include "SFML/Graphics.hpp"
//#include <SFML/Window.hpp>

#include <iostream>
#include <fstream>

#include "integral_tests.h"


template<class System>
void create_figure(uint64_t num_steps,int num_trials,std::string name,RW_Type type){

    System sys;

    std::vector<std::vector<std::pair<uint64_t,double>>> error_vectors(num_trials);

    #pragma omp parallel for
    for(int i = 0; i < num_trials; i++){
        error_vectors[i] = sys.run(num_steps,type);
    }

    std::vector<std::pair<uint64_t,double>> error = error_vectors[0]; // we run it once to get the correct size for the vector


    for(int i = 1; i < num_trials; i++){
        for(int j = 0; j < error.size(); j++)
            error[j].second += error_vectors[i][j].second;
    }
    for(int j = 0; j < error.size(); j++)
        error[j].second = error[j].second/num_trials;

    std::string filename = name + ".txt";
    std::ofstream myfile;
    myfile.open (filename);

    for(int i = 0; i < error.size(); i++){
        myfile << error[i].first << " " << error[i].second << std::endl;
        std::cout << error[i].first << " " << error[i].second << std::endl;
    }

    myfile.close();

}


int main(int argc, char* argv[]){


    namespace po = boost::program_options;

    uint64_t num_steps;
    int num_repeats;
    int dim;


    po::options_description desc("Allowed options");
    desc.add_options()
            ("help,h", "produce help message")
            ("num_steps,n", po::value<uint64_t>(&num_steps)->default_value(10000000),  "number of steps")
            ("num_repeats,r", po::value<int>(&num_repeats)->default_value(4), "number of repeats for the computation of the average error")
            ("dim,d", po::value<int>(&dim)->default_value(2), "dimension of the system")
            ;

    po::variables_map vm;
    po::store(po::parse_command_line(argc, argv, desc), vm);
    po::notify(vm);

    if (vm.count("help")) {
        std::cout << desc << "\n";
        return 1;
    }

    if(dim == 1){
        //create_figure<I1D>(num_steps,num_repeats,"I1D");
    }
    if(dim == 2){
        create_figure<I2D>(num_steps,num_repeats,"I2D_Adaptive",RW_Type::Improved);
        create_figure<I2D>(num_steps,num_repeats,"I2D_Adaptive_Cone",RW_Type::Improved_Cone);
        create_figure<I2D>(num_steps,num_repeats,"I2D_Normal_Law",RW_Type::Normal_Law);
    }

    //I2D test_I2D;
    //test_I2D.create_figure(num_steps,num_repeats,"I2D");

}
