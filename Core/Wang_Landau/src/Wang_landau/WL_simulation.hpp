#ifndef WL_SIMULATION_HPP
#define WL_SIMULATION_HPP


#include <SBL/CSB/Wang_Landau.hpp>
#include <SBL/CSB/No_overstep_move_set.hpp>
#include <SBL/CSB/Gaussian_move_set.hpp>
#include <SBL/CSB/No_overstep_cone_move_set.hpp>
#include <SBL/CSB/Combined_move_set.hpp>


struct WL_Simulation_Parameters{

    uint64_t num_steps;

    int reduced_dimension;
    std::vector<int> coords_to_remove;

    int allow_split;

    int use_cone;
    double proba_cone;
    double proba_gaussian;


    double flat_hist;
    double gaussian_sigma;
    std::string output;

    std::string get_filename(){
        return "isotrop_single_well_potential_dim_" + std::to_string(reduced_dimension) + "_use_cone_" + std::to_string(use_cone)
                + "_allow_split_" + std::to_string(allow_split) + "_proba_cone_" + std::to_string(proba_cone)
                + "_proba_gaussian_" + std::to_string(proba_gaussian) + "_sigma_" + std::to_string(gaussian_sigma)
                + "_flat_hist_" + std::to_string(flat_hist) + ".txt";
    }
};


//This class set most of the Wang Landau simulation for the isotrop energy well physical system
//However the move set is a template parameter and the functions that set the parameters for the move set are left virtual
//Therefore this class must be specialized for each move set (see below)
template<class Physical_System, class Move_Set_Traits>
class WL_Simulation{
public:
    using WL = T_Wang_Landau<Physical_System,Move_Set_Traits>;

    WL_Simulation(WL_Simulation_Parameters params):
        reduced_dimension(params.reduced_dimension),
        coords_to_remove(params.coords_to_remove),
        use_cone(params.use_cone),
        allow_splitting(params.allow_split),
        proba_cone(params.proba_cone),
        proba_gaussian(params.proba_gaussian),
        gaussian_sigma(params.gaussian_sigma),
        flat_hist(params.flat_hist),
        filename(params.get_filename()),
        output_prefix(params.output)
    {}

    virtual typename WL::Parameters set_WL_general_parameters(){

        typename WL::Parameters params_WL;
        params_WL.save_rate = 1.005;
        params_WL.save_type = DoS_save_frequency_type::Log_scale;
        params_WL.debug_display_rate = 100000;
        params_WL.roll_back_check_frequency = 2000;

        return params_WL;
    }

    virtual typename WL::WL_DS_Parameters set_WL_DS_parameters(){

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

    virtual typename WL::Physical_systems_parameters set_physical_system_parameters() = 0;

    virtual void save_results(WL& WL_instance){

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


    int reduced_dimension;
    std::vector<int> coords_to_remove;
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


template <class Physical_System>
class WL_Simulation_Gaussian: public virtual WL_Simulation<Physical_System,Gaussian_Move_Set_Traits>{
public:

    using Base = WL_Simulation<Physical_System,Gaussian_Move_Set_Traits>;
    using WL = typename Base::WL;

    //first, we don't want to redeclare the constructor, so we let C++ do it for us
    using WL_Simulation<Physical_System,Gaussian_Move_Set_Traits>::WL_Simulation;

    virtual typename WL::MS_controllers_parameters set_ms_controller_params(){

        //for the Gaussian Move Set, the only parameter is the variance
        typename WL::MS_controllers_parameters ms_controller_params;
        ms_controller_params[0].sigma = Base::gaussian_sigma;

        return ms_controller_params;
    }

    virtual typename WL::Move_Set_Parameters set_move_set_params(){

        //For the Gaussian Move set, the only parameter is whether we wish to remove some coordinates from the move set
        typename WL::Move_Set_Parameters ms_params;
        ms_params[0].coords_to_remove = Base::coords_to_remove;

        return ms_params;
    }

};

template <class Physical_System>
class WL_Simulation_No_Overstep: public virtual WL_Simulation<Physical_System,No_Overstep_Move_Set_Traits>{
public:

    using Base = WL_Simulation<Physical_System,No_Overstep_Move_Set_Traits>;
    using WL = typename Base::WL;

    //first, we don't want to redeclare the constructor, so we let C++ do it for us
    using WL_Simulation<Physical_System,No_Overstep_Move_Set_Traits>::WL_Simulation;

    virtual typename WL::MS_controllers_parameters set_ms_controller_params(){

        //for the No Overstep Move Set, there is no parameter for the controller
        typename WL::MS_controllers_parameters ms_controller_params;

        return ms_controller_params;
    }

    virtual typename WL::Move_Set_Parameters set_move_set_params(){

        //For the No Overstep Move set, the only parameter is whether we wish to remove some coordinates from the move set
        typename WL::Move_Set_Parameters ms_params;
        ms_params[0].coords_to_remove = Base::coords_to_remove;

        return ms_params;
    }

};


template <class Physical_System>
class WL_Simulation_No_Overstep_Cone: public virtual WL_Simulation<Physical_System,No_Overstep_Cone_Move_Set_Traits>{
public:

    using Base = WL_Simulation<Physical_System,No_Overstep_Cone_Move_Set_Traits>;
    using WL = typename Base::WL;

    //first, we don't want to redeclare the constructor, so we let C++ do it for us
    using WL_Simulation<Physical_System,No_Overstep_Cone_Move_Set_Traits>::WL_Simulation;

    virtual typename WL::MS_controllers_parameters set_ms_controller_params(){

        //for the No Overstep Cone Move Set, more parameters are needed
        typename WL::MS_controllers_parameters ms_controller_params;
        ms_controller_params[0].proba_cone = Base::proba_cone;
        ms_controller_params[0].use_cone = Base::use_cone;
        ms_controller_params[0].reduced_dimension = Base::reduced_dimension; //reduced dimension = dimension - removed coordinates

        return ms_controller_params;
    }

    virtual typename WL::Move_Set_Parameters set_move_set_params(){

        //For the No Overstep Move Cone set, the only parameter is whether we wish to remove some coordinates from the move set
        typename WL::Move_Set_Parameters ms_params;
        ms_params[0].coords_to_remove = Base::coords_to_remove;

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
class WL_Simulation_Combined: public virtual WL_Simulation<Physical_System,Combined_MS_Traits>{
public:

    using Base = WL_Simulation<Physical_System,Combined_MS_Traits>;
    using WL = typename Base::WL;

    //first, we don't want to redeclare the constructor, so we let C++ do it for us
    using WL_Simulation<Physical_System,Combined_MS_Traits>::WL_Simulation;

    virtual typename WL::MS_controllers_parameters set_ms_controller_params(){

        //Things are a bit more complicated for combined move sets
        //Parameters for a combined move set are defined by a tuple
        //Each element of the tuple contains the parameter for a single move set
        //The index of each move set is the order in which it was defined in the move set traits
        //here, 0 : No_Overstep_Cone, 1 : Gaussian_Move_Set
        typename WL::MS_controllers_parameters ms_controller_params;

        //first, define parameters for the cone move set
        typename No_Overstep_Cone_Move_Set_Controller<typename Physical_System::Conformation>::Parameters ms_controller_params_no_overstep;
        ms_controller_params_no_overstep.proba_cone = Base::proba_cone;
        ms_controller_params_no_overstep.use_cone = Base::use_cone;
        ms_controller_params_no_overstep.reduced_dimension = Base::dimension;

        //second, for the gaussian move set
        typename Gaussian_Move_Set_Controller<typename Physical_System::Conformation>::Parameters ms_controller_params_gaussian;
        ms_controller_params_gaussian.sigma = Base::gaussian_sigma;

        //then put them in the tuple
        std::get<0>(ms_controller_params[0].params) = ms_controller_params_no_overstep;
        std::get<1>(ms_controller_params[0].params) = ms_controller_params_gaussian;


        //finally, we set the probability of using the Gaussian move set.
        //Here, for simplicity this is just controlled by the static variable proba_gaussian in the move_set_selector class
        Move_Set_Selector::proba_gaussian = Base::proba_gaussian;

        return ms_controller_params;
    }

    virtual typename WL::Move_Set_Parameters set_move_set_params(){

        //For this combined Move set, the only parameter is whether we wish to remove some coordinates from the move set
        typename WL::Move_Set_Parameters ms_params;
        std::get<0>(ms_params[0].params).coords_to_remove = Base::coords_to_remove;
        std::get<1>(ms_params[0].params).coords_to_remove = Base::coords_to_remove;

        return ms_params;
    }

};



#endif
