#include <iostream>
#include <random>
#include <vector>
#include <list>
#include <chrono>
#include <fstream>
#include <string>
#include <sstream>


#include "WL_simulation.hpp"


#include "isotrop_energy_well_physical_system.hpp"

#include "boost/program_options.hpp"
#include <boost/numeric/interval.hpp>
#include <boost/circular_buffer.hpp>

#include <omp.h>

#include <iostream>
#include <fstream>



/*struct Parameters{

    uint64_t num_steps;

    int dim;

    int allow_split;

    int use_cone;
    double proba_cone;
    double proba_gaussian;


    double flat_hist;
    double gaussian_sigma;
    std::string output;

    std::string get_filename(){
        return "isotrop_single_well_potential_dim_" + std::to_string(dim) + "_use_cone_" + std::to_string(use_cone)
                + "_allow_split_" + std::to_string(allow_split) + "_proba_cone_" + std::to_string(proba_cone)
                + "_proba_gaussian_" + std::to_string(proba_gaussian) + "_sigma_" + std::to_string(gaussian_sigma)
                + "_flat_hist_" + std::to_string(flat_hist) + ".txt";
    }
};


//This class set most of the Wang Landau simulation for the isotrop energy well physical system
//However the move set is a template parameter and the functions that set the parameters for the move set are left virtual
//Therefore this class must be specialized for each move set (see below)
template<class Move_Set_Traits>
class Isotrop_Energy_Well_Simulation{
public:
    using Physical_System = Isotrop_Energy_Well_Physical_System;
    using WL = T_Wang_Landau<Physical_System,Move_Set_Traits>;

    Isotrop_Energy_Well_Simulation(Parameters params):
        dimension(params.dim),
        use_cone(params.use_cone),
        allow_splitting(params.allow_split),
        proba_cone(params.proba_cone),
        proba_gaussian(params.proba_gaussian),
        gaussian_sigma(params.gaussian_sigma),
        flat_hist(params.flat_hist),
        filename(params.get_filename()),
        output_prefix(params.output)
    {}

    typename WL::Parameters set_WL_general_parameters(){

        typename WL::Parameters params_WL;
        params_WL.save_rate = 1.005;
        params_WL.save_type = DoS_save_frequency_type::Log_scale;
        params_WL.debug_display_rate = 100000;
        params_WL.roll_back_check_frequency = 2000;

        return params_WL;
    }

    typename WL::WL_DS_Parameters set_WL_DS_parameters(){

        typename WL::WL_DS_Parameters params_ds;

        //first set up bins
        double a = 0;
        double step = 0.1;
        double b = a + step;

        double epsilon = 0.00001;
        while(a<1 - epsilon){
            params_ds.base_ds_params.initial_bins.push_back({a,b});
            a = b;
            b = a +step;
        }

        //set other misc parameters.
        //Should these parameters not be set, sensible default values will be used
        //Therefore, these are set here for educational value mostly
        params_ds.base_ds_params.gamma_0 = 1;
        params_ds.base_ds_params.learning_rate = -1;
        params_ds.base_ds_params.histo_check_frequency = 100;
        params_ds.base_ds_params.flat_histogram_threshold = flat_hist;
        params_ds.base_ds_params.density_updater_type = 2;
        params_ds.base_ds_params.accept_new_bins = true;
        params_ds.base_ds_params.energy_levels_continuous = true;
        params_ds.base_ds_params.new_bins_size = 0.1;
        params_ds.base_ds_params.save_events = false;

        return params_ds;
    }

    typename WL::Physical_systems_parameters set_physical_system_parameters(){

        typename WL::Physical_systems_parameters params_phy;
        params_phy[0].dimension = dimension;

        return params_phy;
    }

    void save_results(WL& WL_instance){


        //last snapshot for climbs and stuff:
        auto last_snap = WL_instance.get_snapshots()[WL_instance.get_snapshots().size()-1];

        //utility class to serialze results
        WL_stats_serializer serializer;

        //save the final histogram
        std::string histogram_filename = output_prefix+"histogram_" + filename;
        serializer.save_histogram(histogram_filename,last_snap);

        //save the connetivity graph
        std::string connectivity_filename = output_prefix+"connectivity_" + filename;
        serializer.save_connectivity(connectivity_filename,last_snap);

        //save climbs and descents
        std::string climbs_filename = output_prefix+"climbs_" + filename;
        std::string descents_filename = output_prefix+"descents_" + filename;
        serializer.save_climbs(climbs_filename,last_snap);
        serializer.save_climbs(descents_filename,last_snap);


        //Finaly, in this example, we know the exact result and we can compute the exact relative error for each step of the algo
        //Here, we compute the error for each snapshot saved and save it in a file
        std::string err_filename = output_prefix+ "error_" + filename;
        std::ofstream err_file;
        err_file.open (err_filename);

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

    virtual typename WL::MS_controllers_parameters set_ms_controller_params() = 0;

    virtual typename WL::Move_Set_Parameters set_move_set_params() = 0;

    void run(uint64_t num_steps){

        typename WL::Parameters params_WL = set_WL_general_parameters();
        typename WL::WL_DS_Parameters params_ds = set_WL_DS_parameters();
        typename WL::Physical_systems_parameters params_phy = set_physical_system_parameters();
        typename WL::MS_controllers_parameters ms_controller_params = set_ms_controller_params();
        typename WL::Move_Set_Parameters ms_params = set_move_set_params();

        WL WL_instance(params_WL,params_ds,params_phy,ms_controller_params,ms_params);
        WL_instance.run_WL(num_steps);

        save_results(WL_instance);

    }


    int dimension;
    bool use_cone;
    bool allow_splitting;

    double proba_cone;
    double proba_gaussian;
    double gaussian_sigma;

    double flat_hist;

    std::string output_prefix;
    std::string filename;

};


//=============================================================================================================================================================================
//=============================================================================================================================================================================
//=============================================================================================================================================================================
//=============================================================================================================================================================================


class Isotrop_Energy_Well_Simulation_Gaussian: public Isotrop_Energy_Well_Simulation<Gaussian_Move_Set_Traits>{
public:

    //first, we don't want to redeclare the constructor, so we let C++ do it for us
    using Isotrop_Energy_Well_Simulation<Gaussian_Move_Set_Traits>::Isotrop_Energy_Well_Simulation;

    virtual typename WL::MS_controllers_parameters set_ms_controller_params(){

        //for the Gaussian Move Set, the only parameter is the variance
        typename WL::MS_controllers_parameters ms_controller_params;
        ms_controller_params[0].sigma = gaussian_sigma;

        return ms_controller_params;
    }

    virtual typename WL::Move_Set_Parameters set_move_set_params(){

        //For the Gaussian Move set, the only parameter is whether we wish to remove some coordinates from the move set
        typename WL::Move_Set_Parameters ms_params;
        ms_params[0].coords_to_remove = {};

        return ms_params;
    }

};


class Isotrop_Energy_Well_Simulation_No_Overstep: public Isotrop_Energy_Well_Simulation<No_Overstep_Move_Set_Traits>{
public:

    //first, we don't want to redeclare the constructor, so we let C++ do it for us
    using Isotrop_Energy_Well_Simulation<No_Overstep_Move_Set_Traits>::Isotrop_Energy_Well_Simulation;

    virtual typename WL::MS_controllers_parameters set_ms_controller_params(){

        //for the No Overstep Move Set, there is no parameter for the controller
        typename WL::MS_controllers_parameters ms_controller_params;

        return ms_controller_params;
    }

    virtual typename WL::Move_Set_Parameters set_move_set_params(){

        //For the No Overstep Move set, the only parameter is whether we wish to remove some coordinates from the move set
        typename WL::Move_Set_Parameters ms_params;
        ms_params[0].coords_to_remove = {};

        return ms_params;
    }

};


class Isotrop_Energy_Well_Simulation_No_Overstep_Cone: public Isotrop_Energy_Well_Simulation<No_Overstep_Cone_Move_Set_Traits>{
public:

    //first, we don't want to redeclare the constructor, so we let C++ do it for us
    using Isotrop_Energy_Well_Simulation<No_Overstep_Cone_Move_Set_Traits>::Isotrop_Energy_Well_Simulation;

    virtual typename WL::MS_controllers_parameters set_ms_controller_params(){

        //for the No Overstep Cone Move Set, more parameters are needed
        typename WL::MS_controllers_parameters ms_controller_params;
        ms_controller_params[0].proba_cone = 0.1;
        ms_controller_params[0].use_cone = true;
        ms_controller_params[0].reduced_dimension = dimension; //reduced dimension = dimension - removed coordinates (here, none)

        return ms_controller_params;
    }

    virtual typename WL::Move_Set_Parameters set_move_set_params(){

        //For the No Overstep Move Cone set, the only parameter is whether we wish to remove some coordinates from the move set
        typename WL::Move_Set_Parameters ms_params;
        ms_params[0].coords_to_remove = {};

        return ms_params;
    }

};


//here, we choose to use the Gaussian move set with probability proba_gaussian, which is 0.5 by default
class Move_Set_Selector{
public:
    std::array<double,2> operator()(auto* const startingConf, auto* const newConformation,
                    auto& move_params, auto* physical_system,auto move_sets) const{
        std::array<double,2> selector;
        selector[0] = 1 -  proba_gaussian;
        selector[1] = proba_gaussian;
        return selector;
    }

    static double proba_gaussian;
};

double Move_Set_Selector::proba_gaussian = 0.5;

//in the composition data structures, indice 0 zill be no_overstep, indice 1 for Gaussian
using Combined_MS_Traits = Combined_Move_Set_Traits_WL<Move_Set_Selector,No_Overstep_Cone_Move_Set_Traits,Gaussian_Move_Set_Traits>;

class Isotrop_Energy_Well_Simulation_Combined: public Isotrop_Energy_Well_Simulation<Combined_MS_Traits>{
public:

    //first, we don't want to redeclare the constructor, so we let C++ do it for us
    using Isotrop_Energy_Well_Simulation<Combined_MS_Traits>::Isotrop_Energy_Well_Simulation;

    virtual typename WL::MS_controllers_parameters set_ms_controller_params(){

        //Things are a bit more complicated for combined move sets
        //Parameters for a combined move set are defined by a tuple
        //Each element of the tuple contains the parameter for a single move set
        //The index of each move set is the order in which it was defined in the move set traits
        //here, 0 : No_Overstep_Cone, 1 : Gaussian_Move_Set
        typename WL::MS_controllers_parameters ms_controller_params;

        //first, define parameters for the cone move set
        No_Overstep_Cone_Move_Set_Controller<Physical_System::Conformation>::Parameters ms_controller_params_no_overstep;
        ms_controller_params_no_overstep.proba_cone = 0.1;
        ms_controller_params_no_overstep.use_cone = true;
        ms_controller_params_no_overstep.reduced_dimension = dimension;

        //second, for the gaussian move set
        Gaussian_Move_Set_Controller<Physical_System::Conformation>::Parameters ms_controller_params_gaussian;
        ms_controller_params_gaussian.sigma = gaussian_sigma;

        //then put them in the tuple
        std::get<0>(ms_controller_params[0].params) = ms_controller_params_no_overstep;
        std::get<1>(ms_controller_params[0].params) = ms_controller_params_gaussian;


        //finally, we set the probability of using the Gaussian move set.
        //Here, for simplicity this is just controlled by the static variable proba_gaussian in the move_set_selector class
        Move_Set_Selector::proba_gaussian = proba_gaussian;

        return ms_controller_params;
    }

    virtual typename WL::Move_Set_Parameters set_move_set_params(){

        //For this combined Move set, the only parameter is whether we wish to remove some coordinates from the move set
        typename WL::Move_Set_Parameters ms_params;
        std::get<0>(ms_params[0].params).coords_to_remove = {};
        std::get<1>(ms_params[0].params).coords_to_remove = {};

        return ms_params;
    }

};*/


template <class Move_Set_Traits>
class Isotrop_Energy_Well_Simulation: public virtual WL_Simulation<Isotrop_Energy_Well_Physical_System, Move_Set_Traits>{
public:

    using Base = WL_Simulation<Isotrop_Energy_Well_Physical_System, Move_Set_Traits>;
    using WL = typename Base::WL;


    Isotrop_Energy_Well_Simulation(int dim,WL_Simulation_Parameters params):Base(params),dimension(dim){}

    virtual typename WL::Physical_systems_parameters set_physical_system_parameters(){

        typename WL::Physical_systems_parameters params_phy;
        params_phy[0].dimension = dimension;

        return params_phy;
    }

    virtual void save_results(WL& WL_instance){
        Base::save_results(WL_instance);

        //Finaly, in this example, we know the exact result and we can compute the exact relative error for each step of the algo
        //Here, we compute the error for each snapshot saved and save it in a file
        std::string err_filename = Base::output_prefix+ "error_" + Base::filename;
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



class Isotrop_Energy_Well_Simulation_Gaussian: public Isotrop_Energy_Well_Simulation<Gaussian_Move_Set_Traits>, WL_Simulation_Gaussian<Isotrop_Energy_Well_Physical_System>{
public:

    using Base = WL_Simulation<Isotrop_Energy_Well_Physical_System,Gaussian_Move_Set_Traits>;
    using Base1 = Isotrop_Energy_Well_Simulation<Gaussian_Move_Set_Traits>;
    using Base2 = WL_Simulation_Gaussian<Isotrop_Energy_Well_Physical_System>;

    //we don't want to redeclare the constructor, so we let C++ do it for us
    //using Isotrop_Energy_Well_Simulation<Gaussian_Move_Set_Traits>::Isotrop_Energy_Well_Simulation;
    Isotrop_Energy_Well_Simulation_Gaussian(int dim,WL_Simulation_Parameters params):
        Base1(dim,params),Base2(params),Base(params){

    }

};


class A{
public:
    virtual void f() = 0;
    virtual void g() = 0;
};

class B:public virtual A{
public:
    virtual void f() {
        std::cout << "yu";
    }
};

class C:public virtual A{
public:
    virtual void g(){std::cout << "dfg";}
};

class D: public B, public C{
public:

};

int main(int argc, char* argv[]){

    namespace po = boost::program_options;

    D test;
    test.f();
    test.g();

    /*uint64_t num_steps;
    int num_repeats;
    int dim;
    int use_cone;
    int allow_split;
    double proba_cone = 0.5;
    double proba_gaussian = 0.1;
    double flat_hist = 0.1;
    double gaussian_sigma;*/
    WL_Simulation_Parameters params;

    std::string rw_type;

    po::options_description desc("Allowed options");
    desc.add_options()
            ("help,h", "produce help message")
            ("num_steps,n", po::value<uint64_t>(&params.num_steps)->default_value(1000000),  "number of steps")
            ("dim,d", po::value<int>(&params.reduced_dimension)->default_value(20), "dimension of the system")
            ("random_walk,rw", po::value<std::string>(&rw_type)->default_value("gaussian"), "random walk used from the following: gaussian, no_overstep, no_overstep_cone, combined")
            ("cone", po::value<int>(&params.use_cone)->default_value(1), "use cone")
            ("splitting", po::value<int>(&params.allow_split)->default_value(0), "allow splitting bins")
            ("proba_cone", po::value<double>(&params.proba_cone)->default_value(0.5), "probability of using a cone when not using guassian move")
            ("proba_gaussian", po::value<double>(&params.proba_gaussian)->default_value(0), "probability to use a gaussian move when using combined move set")
            ("gaussian_sigma", po::value<double>(&params.gaussian_sigma)->default_value(0.1), "variance for gaussian move")
            ("flat_hist", po::value<double>(&params.flat_hist)->default_value(0.1), "flat histogram threshold")
            ("output_prefix",po::value<std::string>(&params.output)->default_value(""),"output prefix")
            ;

    po::variables_map vm;
    po::store(po::parse_command_line(argc, argv, desc), vm);
    po::notify(vm);

    if (vm.count("help")) {
        std::cout << desc << "\n";
        return 1;
    }

    if(rw_type == "gaussian"){
        Isotrop_Energy_Well_Simulation_Gaussian sim(params.reduced_dimension,params);
        sim.run(params.num_steps);
        return 1;
    }

    /*if(rw_type == "no_overstep"){
        Isotrop_Energy_Well_Simulation_No_Overstep sim(params);
        sim.run(params.num_steps);
        return 1;
    }

    if(rw_type == "no_overstep_cone"){
        Isotrop_Energy_Well_Simulation_No_Overstep_Cone sim(params);
        sim.run(params.num_steps);
        return 1;
    }

    if(rw_type == "combined"){
        Isotrop_Energy_Well_Simulation_Combined sim(params);
        sim.run(params.num_steps);
        return 1;
    }*/

    //no proper random walk type was selected...
    std::cout << "random walk " << rw_type << " does not exist." << std::endl;
    return -1;
}
