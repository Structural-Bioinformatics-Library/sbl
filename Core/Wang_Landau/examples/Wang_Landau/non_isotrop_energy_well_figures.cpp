#include <iostream>
#include <random>
#include <vector>
#include <list>
#include <chrono>
#include <fstream>
#include <string>
#include <sstream>


#include <SBL/CSB/WL_simulation.hpp>


#include "non_isotrop_energy_well_physical_system.hpp"

#include "boost/program_options.hpp"
#include <boost/numeric/interval.hpp>
#include <boost/circular_buffer.hpp>

#include <iostream>
#include <fstream>


using namespace SBL::GT;

template <class Move_Set_Traits>
class Non_Isotrop_Energy_Well_Simulation: public virtual T_WL_Simulation<Non_Isotrop_Energy_Well_Physical_System, Move_Set_Traits>{
public:

    using Base = T_WL_Simulation<Non_Isotrop_Energy_Well_Physical_System, Move_Set_Traits>;
    using WL = typename Base::WL;


    Non_Isotrop_Energy_Well_Simulation(int dim,WL_Simulation_Parameters params):Base(params),dimension(dim){}

    virtual typename WL::WL_DS_Parameters set_WL_DS_parameters(){

        typename WL::WL_DS_Parameters params_ds = Base::set_WL_DS_parameters();

        //finally, set up bins
        double a = 0;
        double step = 0.1;
        double b = a + step;

        double epsilon = 0.00001;
        while(a<1 - epsilon){
            params_ds.base_ds_params.initial_bins.push_back({a,b});
            a = b;
            b = a +step;
        }

        return params_ds;
    }

    virtual typename WL::Physical_systems_parameters set_physical_system_parameters(){

        typename WL::Physical_systems_parameters params_phy;
        params_phy[0].dimension = dimension;

        return params_phy;
    }

    virtual void save_results(WL& WL_instance){
        Base::save_results(WL_instance);

        //Finaly, in this example, we know the exact result and we can compute the exact relative error for each step of the algo
        //Here, we compute the error for each snapshot saved and save it in a file
        std::string err_filename = Base::params.output_prefix+ "error_" + Base::params.get_filename();
        std::ofstream err_file;
        err_file.open (err_filename);

        WL_stats_serializer serializer;

        boost::multiprecision::mpfr_float error = 0;
        for (auto &snap : WL_instance.get_snapshots()){

            //the histogram is a vector of pair of Bin_ranges and densities
            auto histogram = serializer.get_histogram(snap);

            for(int i = 0; i < histogram.size(); i++){

                //first, get the bin ranges.
                std::pair<double,double> bin_range = histogram[i].first;
                double bin_down = bin_range.first;
                double bin_up = bin_range.second;

                //alternative version without using the serializer helper function:
                //double bin_up = snap.ds_snapshot.bin_ranges[i].second;
                //double bin_down = snap.ds_snapshot.bin_ranges[i].first;

                //get the probability of bin i:
                boost::multiprecision::mpfr_float estimated_probability = histogram[i].second;

                //compute the exact probability of bin i
                boost::multiprecision::mpfr_float exact_probability = std::pow(bin_up,dimension/2.) - std::pow(bin_down,dimension/2.);

                //add the relative error for bin i to the total relative error:
                error += boost::multiprecision::abs(estimated_probability - exact_probability)/exact_probability;
            }

            //finally, we don't want the error to depend on the number of bins (this is up to the user...)
            error = error / histogram.size();

            //save the error in a file
            err_file << snap.ds_snapshot.num_steps << " " << error.convert_to<double>() << std::endl;
        }

        err_file.close();
    }

    int dimension;

};

class Isotrop_Energy_Well_Simulation_Combined: public Non_Isotrop_Energy_Well_Simulation<Combined_MS_Traits>, T_WL_Simulation_Combined<Non_Isotrop_Energy_Well_Physical_System>{
public:

    using Base = T_WL_Simulation<Non_Isotrop_Energy_Well_Physical_System,Combined_MS_Traits>;
    using Base1 = Non_Isotrop_Energy_Well_Simulation<Combined_MS_Traits>;
    using Base2 = T_WL_Simulation_Combined<Non_Isotrop_Energy_Well_Physical_System>;

    Isotrop_Energy_Well_Simulation_Combined(int dim,WL_Simulation_Parameters params):
        Base1(dim,params),Base2(params),Base(params){

    }

};

int main(int argc, char* argv[]){

    namespace po = boost::program_options;

    WL_Simulation_Parameters params;


    po::options_description desc("Allowed options");
    desc.add_options()
            ("help,h", "produce help message")
            ("dim,d", po::value<int>(&params.reduced_dimension)->default_value(20), "dimension of the system")
            ;

    params.add_program_options(desc);

    po::variables_map vm;
    po::store(po::parse_command_line(argc, argv, desc), vm);
    po::notify(vm);

    if (vm.count("help")) {
        std::cout << desc << "\n";
        return 1;
    }

    params.simulation_name = "non_isotrop_single_well_potential";
    Isotrop_Energy_Well_Simulation_Combined sim(params.reduced_dimension,params);
    sim.run(params.num_steps);
    return 1;

}



