#ifndef WL_SIMULATION_HPP
#define WL_SIMULATION_HPP


#include <SBL/CSB/Wang_Landau.hpp>
#include <SBL/CSB/No_overstep_move_set.hpp>
#include <SBL/CSB/Gaussian_move_set.hpp>
#include <SBL/CSB/No_overstep_cone_move_set.hpp>
#include <SBL/CSB/Combined_move_set.hpp>

#include "boost/program_options.hpp"
//#include <filesystem>
#include <boost/filesystem.hpp>

/** \file WL_simulation.hpp
    \brief Helper class to declare the main attributes equired to launch a WL simulation
    \author A. Chevallier and F. Cazals
    \details
	<b>Namespace</b>: GT
	<b>Dependency level</b>: 0
	<b>Dependency list</b> :
	\li None
	<b>External Dependency list</b> :
	\li None
*/


namespace SBL
{

namespace GT
{

struct WL_Simulation_Parameters{

    uint64_t num_steps;

    int reduced_dimension;
    std::vector<int> coords_to_remove = {};

    int use_cone = false;
    double proba_cone = 0.5;
    double proba_gaussian = 0.5;
    double gaussian_sigma = 1;

    int continuous_energy_levels = true;
    double new_bin_size = 0.1;
    int allow_bin_splitting = false;


    //double flat_hist;

    double gamma_0 = 1;
    int histo_check_frequency = 100;
    double flat_histogram_threshold = 0.2;


    //usefull if you want to add run numbers for concurent runs
    std::string output_prefix = "";
    std::string simulation_name = "WL_simulation";

    std::string output_directory;

    //add program options for boot program options
    //Note: the dimension is model dependant, and is therefore not set in the program options
    virtual void add_program_options(boost::program_options::options_description& desc){

        namespace po = boost::program_options;

        desc.add_options()
                ("help,h", "produce help message")
                ("num_steps,n", po::value<uint64_t>(&num_steps)->default_value(1000000),  "number of steps")
                ("use_cone", po::value<int>(&use_cone)->default_value(1), "use cone")
                ("allow_splitting", po::value<int>(&allow_bin_splitting)->default_value(0), "allow splitting bins")
                ("proba_cone", po::value<double>(&proba_cone)->default_value(0.5), "probability of using a cone when not using guassian move")
                ("proba_gaussian", po::value<double>(&proba_gaussian)->default_value(0), "probability to use a gaussian move when using combined move set")
                ("gaussian_sigma", po::value<double>(&gaussian_sigma)->default_value(0.1), "variance for gaussian move")
                ("bin_size",po::value<double>(&new_bin_size)->default_value(0.1),"size of new bins")
                ("gamma_0",po::value<double>(&gamma_0)->default_value(1),"value for gamma0")
                ("flat_hist", po::value<double>(&flat_histogram_threshold)->default_value(0.1), "flat histogram threshold")
                ("flat_hist_freq", po::value<int>(&histo_check_frequency)->default_value(100), "flat histogram threshold check frequency")
                ("output_prefix",po::value<std::string>(&output_prefix)->default_value(""),"output prefix")
                ("output_directory",po::value<std::string>(&output_directory)->default_value(""),"output directory")
                ;
    }

    std::string get_filename(){
        return simulation_name + "_dim_" + std::to_string(reduced_dimension) + "_use_cone_" + std::to_string(use_cone)
                + "_allow_split_" + std::to_string(allow_bin_splitting) + "_proba_cone_" + std::to_string(proba_cone)
                + "_proba_gaussian_" + std::to_string(proba_gaussian) + "_sigma_" + std::to_string(gaussian_sigma)
                + "_flat_hist_" + std::to_string(flat_histogram_threshold) + ".txt";
    }

    auto get_folder(){
        if(output_directory == "") return output_directory;

        namespace fs = boost::filesystem;


        if (!fs::is_directory(output_directory) || !fs::exists(output_directory)) { // Check if src folder exists
            fs::create_directory(output_directory); // create src folder
        }
        return output_directory + "/";
    }
};


/**
\sbl_add_package_main_class{Wang_Landau, T_WL_Simulation, Helper class to set the main attributes required to run a WL simulation,
    \details This class set most of the Wang Landau simulation for the
    isotrop energy well physical system However the move set is a
    template parameter and the functions that set the parameters for
    the move set are left virtual Therefore this class must be
    specialized for each move set (see below)
    \tparam Physical_System
    \tparam Move_set_Traits
}
*/


template<class Physical_System, class Move_Set_Traits>
class T_WL_Simulation{
public:
    using WL = T_Wang_Landau<Physical_System,Move_Set_Traits>;

    T_WL_Simulation(WL_Simulation_Parameters params_):
        params(params_)
    {}

    virtual typename WL::Parameters set_WL_general_parameters(){

        typename WL::Parameters params_WL;
        params_WL.save_rate = 1.005;
        params_WL.save_type = DoS_save_frequency_type::Log_scale;
        params_WL.debug_display_rate = 100000;
        params_WL.roll_back_check_frequency = 2000;

        return params_WL;
    }


    //this should be inherited from if the bins are set up at the begining
    //this also makes an assumption that energy levels are continuous. If you don't wont that, override this function.
    virtual typename WL::WL_DS_Parameters set_WL_DS_parameters(){

        typename WL::WL_DS_Parameters params_ds;

        //set other misc parameters.
        //Should these parameters not be set, sensible default values will be used
        //Therefore, these are set here for educational value mostly
        params_ds.base_ds_params.gamma_0 = params.gamma_0;
        params_ds.base_ds_params.learning_rate = -1;
        params_ds.base_ds_params.histo_check_frequency = params.histo_check_frequency;
        params_ds.base_ds_params.flat_histogram_threshold = params.flat_histogram_threshold;
        params_ds.base_ds_params.density_updater_type = 2;
        params_ds.base_ds_params.accept_new_bins = true;
        params_ds.base_ds_params.energy_levels_continuous = params.continuous_energy_levels;
        params_ds.base_ds_params.new_bins_size = params.new_bin_size;
        params_ds.base_ds_params.save_events = false;

        return params_ds;
    }

    virtual typename WL::Physical_systems_parameters set_physical_system_parameters() = 0;

    virtual void save_results(WL& WL_instance){

        std::string filename = params.get_filename();
        std::string folder = params.get_folder();

        //last snapshot for climbs and stuff:
        auto last_snap = WL_instance.get_snapshots()[WL_instance.get_snapshots().size()-1];

        //utility class to serialze results
        WL_stats_serializer serializer;

        //save the final histogram
        std::string histogram_filename = folder+params.output_prefix+"histogram_" + filename;
        serializer.save_histogram(histogram_filename,last_snap);

        //save the connetivity graph
        std::string connectivity_filename = folder+params.output_prefix+"connectivity_" + filename;
        serializer.save_connectivity(connectivity_filename,last_snap);

        //save climbs and descents
        std::string climbs_filename = folder+params.output_prefix+"climbs_" + filename;
        std::string descents_filename = folder+params.output_prefix+"descents_" + filename;
        serializer.save_climbs(climbs_filename,last_snap);
        serializer.save_descents(descents_filename,last_snap);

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

    WL_Simulation_Parameters params;
};


//=============================================================================================================================================================================
//=============================================================================================================================================================================
//=============================================================================================================================================================================
//=============================================================================================================================================================================

/**
 * @brief specialisation of T_WL_Simulation for Gaussian move set
 * 
 * @tparam Physical_System 
 */
template <class Physical_System>
class T_WL_Simulation_Gaussian: public virtual T_WL_Simulation<Physical_System,Gaussian_Move_Set_Traits>{
public:

    using Base = T_WL_Simulation<Physical_System,Gaussian_Move_Set_Traits>;
    using WL = typename Base::WL;

    //first, we don't want to redeclare the constructor, so we let C++ do it for us
    using T_WL_Simulation<Physical_System,Gaussian_Move_Set_Traits>::T_WL_Simulation;

    virtual typename WL::MS_controllers_parameters set_ms_controller_params(){

        //for the Gaussian Move Set, the only parameter is the variance
        typename WL::MS_controllers_parameters ms_controller_params;
        ms_controller_params[0].sigma = Base::params.gaussian_sigma;

        return ms_controller_params;
    }

    virtual typename WL::Move_Set_Parameters set_move_set_params(){

        //For the Gaussian Move set, the only parameter is whether we wish to remove some coordinates from the move set
        typename WL::Move_Set_Parameters ms_params;
        ms_params[0].coords_to_remove = Base::params.coords_to_remove;

        return ms_params;
    }

};

/**
 * @brief specialisation of T_WL_Simulation for No overstep move set
 * 
 * @tparam Physical_System 
 */
template <class Physical_System>
class T_WL_Simulation_No_Overstep: public virtual T_WL_Simulation<Physical_System,No_Overstep_Move_Set_Traits>{
public:

    using Base = T_WL_Simulation<Physical_System,No_Overstep_Move_Set_Traits>;
    using WL = typename Base::WL;

    //first, we don't want to redeclare the constructor, so we let C++ do it for us
    using T_WL_Simulation<Physical_System,No_Overstep_Move_Set_Traits>::T_WL_Simulation;

    virtual typename WL::MS_controllers_parameters set_ms_controller_params(){

        //for the No Overstep Move Set, there is no parameter for the controller
        typename WL::MS_controllers_parameters ms_controller_params;

        return ms_controller_params;
    }

    virtual typename WL::Move_Set_Parameters set_move_set_params(){

        //For the No Overstep Move set, the only parameter is whether we wish to remove some coordinates from the move set
        typename WL::Move_Set_Parameters ms_params;
        ms_params[0].coords_to_remove = Base::params.coords_to_remove;

        return ms_params;
    }

};


template <class Physical_System>
class T_WL_Simulation_No_Overstep_Cone: public virtual T_WL_Simulation<Physical_System,No_Overstep_Cone_Move_Set_Traits>{
public:

    using Base = T_WL_Simulation<Physical_System,No_Overstep_Cone_Move_Set_Traits>;
    using WL = typename Base::WL;

    //first, we don't want to redeclare the constructor, so we let C++ do it for us
    using T_WL_Simulation<Physical_System,No_Overstep_Cone_Move_Set_Traits>::T_WL_Simulation;

    virtual typename WL::MS_controllers_parameters set_ms_controller_params(){

        //for the No Overstep Cone Move Set, more parameters are needed
        typename WL::MS_controllers_parameters ms_controller_params;
        ms_controller_params[0].proba_cone = Base::params.proba_cone;
        ms_controller_params[0].use_cone = Base::params.use_cone;
        ms_controller_params[0].reduced_dimension = Base::params.reduced_dimension; //reduced dimension = dimension - removed coordinates

        return ms_controller_params;
    }

    virtual typename WL::Move_Set_Parameters set_move_set_params(){

        //For the No Overstep Move Cone set, the only parameter is whether we wish to remove some coordinates from the move set
        typename WL::Move_Set_Parameters ms_params;
        ms_params[0].coords_to_remove = Base::params.coords_to_remove;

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

template <class Physical_System>
class T_WL_Simulation_Combined: public virtual T_WL_Simulation<Physical_System,Combined_MS_Traits>{
public:

    using Base = T_WL_Simulation<Physical_System,Combined_MS_Traits>;
    using WL = typename Base::WL;

    //first, we don't want to redeclare the constructor, so we let C++ do it for us
    using T_WL_Simulation<Physical_System,Combined_MS_Traits>::T_WL_Simulation;

    virtual typename WL::MS_controllers_parameters set_ms_controller_params(){

        //Things are a bit more complicated for combined move sets
        //Parameters for a combined move set are defined by a tuple
        //Each element of the tuple contains the parameter for a single move set
        //The index of each move set is the order in which it was defined in the move set traits
        //here, 0 : No_Overstep_Cone, 1 : Gaussian_Move_Set
        typename WL::MS_controllers_parameters ms_controller_params;

        //first, define parameters for the cone move set
        typename No_Overstep_Cone_Move_Set_Controller<typename Physical_System::Conformation>::Parameters ms_controller_params_no_overstep;
        ms_controller_params_no_overstep.proba_cone = Base::params.proba_cone;
        ms_controller_params_no_overstep.use_cone = Base::params.use_cone;
        ms_controller_params_no_overstep.reduced_dimension = Base::params.reduced_dimension;

        //second, for the gaussian move set
        typename Gaussian_Move_Set_Controller<typename Physical_System::Conformation>::Parameters ms_controller_params_gaussian;
        ms_controller_params_gaussian.sigma = Base::params.gaussian_sigma;

        //then put them in the tuple
        std::get<0>(ms_controller_params[0].params) = ms_controller_params_no_overstep;
        std::get<1>(ms_controller_params[0].params) = ms_controller_params_gaussian;


        //finally, we set the probability of using the Gaussian move set.
        //Here, for simplicity this is just controlled by the static variable proba_gaussian in the move_set_selector class
        Move_Set_Selector::proba_gaussian = Base::params.proba_gaussian;

        return ms_controller_params;
    }

    virtual typename WL::Move_Set_Parameters set_move_set_params(){

        //For this combined Move set, the only parameter is whether we wish to remove some coordinates from the move set
        typename WL::Move_Set_Parameters ms_params;
        std::get<0>(ms_params[0].params).coords_to_remove = Base::params.coords_to_remove;
        std::get<1>(ms_params[0].params).coords_to_remove = Base::params.coords_to_remove;

        return ms_params;
    }

};

}//end namespace GT

}//end namespace SBL


#endif
