#ifndef ADAPTATIVE_MOVE_SET_HPP
#define ADAPTATIVE_MOVE_SET_HPP

#include <algorithm>

//#include <SBL/CSB/WL_MS.hpp>
#include <SBL/CSB/Cone_distribution.hpp>
#include <SBL/CSB/No_Overstep.hpp>

struct Gradient_Move_Params{

    double radius;
    double proba_exploration;
    double proba_cone;
    bool adaptative;

    bool use_cone;
    Cone_Distribution<double*> cone_distribution;

    std::pair<double,double> current_bin;
    double current_bin_density;

    bool up;
    std::pair<double,double> bin_up;
    double up_bin_density;
    Cone_Distribution<double*> cone_distribution_up;

    bool down;
    std::pair<double,double> bin_down;
    double down_bin_density;
    Cone_Distribution<double*> cone_distribution_down;
};


struct Gradient_Move_Stats{

    bool move_set_used = false;
    //double move_probability;

    bool sucess;

    bool interval_up;
    bool interval_down;

    bool try_up;
    bool sucess_up;
    bool try_same;
    bool sucess_same;
    bool try_down;
    bool sucess_down;

    int num_interval;

    double cone_down_metropolis = 0;
    bool cone_down = false;
};

//template<class Conformation>


//========================================================================================================================================================
//========================================================================================================================================================
//========================================================================================================================================================
//========================================================================================================================================================

template <class Conformation>
class Gradient_Move_Set_Controller{
public:

    struct Parameters{
        double radius = 1;
        int update_parameters_frequency = 1;
        int update_stopping_time = 1;
        bool use_cone = false;
        bool allow_splitting = false;
        int reduced_dimension = 0;
        double proba_exploration = 0.1;
        double proba_cone = 0.1;
        bool adaptative = false;
    };

    class Move_Set_Controller_Data{
    public:

        uint64_t rw_up = 0;
        uint64_t rw_same = 0;
        uint64_t rw_down = 0;
        uint64_t rw_out_of_domain = 0;

        uint64_t rw_one_down = 0;

        uint64_t half_hist_down = 0;
        uint64_t half_hist_up = 0;

        double rw_radius;
        static double rw_default_radius;

        double radius_modification_up = 2;
        double radius_modification_down = 2;

        bool radius_reduced = false;
        bool radius_increased = false;

        uint64_t sucess = 0;
        uint64_t failure = 0;


        uint64_t sucess_same = 0;
        uint64_t failure_same = 0;

        uint64_t sucess_up = 0;
        uint64_t failure_up = 0;

        uint64_t sucess_down = 0;
        uint64_t failure_down = 0;

        uint64_t num_intervals = 0;
        uint64_t tot_stats = 0;

        uint64_t accepted_same = 0;
        uint64_t rejected_same = 0;

        uint64_t accepted_up = 0;
        uint64_t rejected_up = 0;

        uint64_t accepted_down = 0;
        uint64_t rejected_down = 0;


        uint64_t num_interval_down = 0;
        uint64_t num_interval_up = 0;

        //cone stuff
        bool use_cone = false;
        Cone_Distribution<double*> cone_distribution;

        double metropolis_correction = 0;

        uint64_t num_accepted = 0;

        double cone_down_metropolis = 0;
        uint64_t num_cone_down = 0;


        //energy average inside the bin, used for improving accuracy of integral computation,
        //see Obviating the bin width effect of the 1/talgorithm formultidimensional numerical integration
        double energy_average = 0;
        double energy_average_num_pts = 0;

        //when determining which cone to use
        bool search_best_cone = false;
        std::array<uint64_t,10> cones_trials_sucess_up = {0,0,0,0,0,0,0,0,0,0};
        std::array<uint64_t,10> cones_trials_sucess_down = {0,0,0,0,0,0,0,0,0,0};
        std::array<uint64_t,10> cones_trials_number = {0,0,0,0,0,0,0,0,0,0};
        std::array<Cone_Distribution<double*>,10> cone_distribution_search;
    };

    Gradient_Move_Set_Controller() = default;

    Gradient_Move_Set_Controller(Parameters params):controller_params(params){}

    void update_info(const auto& newpt,const auto& oldpt,
                     const bool& accepted,const bool& boundary_check, Gradient_Move_Stats& move_stats,
                     auto& data_interface){
                     //std::vector<Bin_properties_MS<Bin_Info>>& Bin_properties, const std::vector<Bin_energy_range>& bin_ranges){

        /*if((!accepted)||(!boundary_check)){
            DS_Interface.get_ms_bin_info(oldpt.bin_index).energy_average = DS_Interface.get_ms_bin_info(oldpt.bin_index).energy_average * DS_Interface.get_ms_bin_info(oldpt.bin_index).energy_average_num_pts
                                                                    / (DS_Interface.get_ms_bin_info(oldpt.bin_index).energy_average_num_pts +1)
                                                                    + mParams_adaptive.integration_function(oldpt.energy / (DS_Interface.get_ms_bin_info(oldpt.bin_index).energy_average_num_pts + 1));
            DS_Interface.get_ms_bin_info(oldpt.bin_index).energy_average_num_pts++;
        }
        else{
            DS_Interface.get_ms_bin_info(newpt.bin_index).energy_average = DS_Interface.get_ms_bin_info(newpt.bin_index).energy_average * DS_Interface.get_ms_bin_info(newpt.bin_index).energy_average_num_pts
                                                                    / (DS_Interface.get_ms_bin_info(newpt.bin_index).energy_average_num_pts +1)
                                                                    + mParams_adaptive.integration_function(newpt.energy / (DS_Interface.get_ms_bin_info(newpt.bin_index).energy_average_num_pts + 1));
            DS_Interface.get_ms_bin_info(newpt.bin_index).energy_average_num_pts++;
        }*/

        if(move_stats.move_set_used){
            if(boundary_check){


                if(move_stats.interval_down){
                    data_interface.get_ms_bin_info(oldpt.bin_index).num_interval_down++;
                }
                if(move_stats.interval_up){
                    data_interface.get_ms_bin_info(oldpt.bin_index).num_interval_up++;
                }

                if(!accepted){
                    double a = 0;
                    //std::cout << "bug";
                }
                if(move_stats.cone_down){
                    data_interface.get_ms_bin_info(oldpt.bin_index).num_cone_down++;
                    data_interface.get_ms_bin_info(oldpt.bin_index).cone_down_metropolis += move_stats.cone_down_metropolis;
                }

                if(accepted) data_interface.get_ms_bin_info(oldpt.bin_index).num_accepted++;
                if(accepted) data_interface.get_ms_bin_info(newpt.bin_index).tot_stats++;
                else data_interface.get_ms_bin_info(oldpt.bin_index).tot_stats++;

                if(newpt.bin_index > oldpt.bin_index) data_interface.get_ms_bin_info(oldpt.bin_index).rw_up++;
                if(newpt.bin_index == oldpt.bin_index) data_interface.get_ms_bin_info(oldpt.bin_index).rw_same++;
                if(newpt.bin_index < oldpt.bin_index){
                    //DS_Interface.get_ms_bin_info(oldpt.bin_index).metropolis_correction += newpt.pt->metropolis_correction;
                    data_interface.get_ms_bin_info(oldpt.bin_index).rw_down++;
                }
                if(newpt.bin_index == oldpt.bin_index -1) data_interface.get_ms_bin_info(oldpt.bin_index).rw_one_down++;

                if(move_stats.sucess) data_interface.get_ms_bin_info(oldpt.bin_index).sucess++;
                else data_interface.get_ms_bin_info(oldpt.bin_index).failure++;

                if(newpt.bin_index == oldpt.bin_index){
                    if(accepted) data_interface.get_ms_bin_info(oldpt.bin_index).accepted_same++;
                    else data_interface.get_ms_bin_info(oldpt.bin_index).rejected_same++;
                }

                if(newpt.bin_index == oldpt.bin_index - 1){
                    if(accepted) data_interface.get_ms_bin_info(oldpt.bin_index).accepted_down++;
                    else data_interface.get_ms_bin_info(oldpt.bin_index).rejected_down++;
                }

                if(newpt.bin_index == oldpt.bin_index + 1){
                    if(accepted) data_interface.get_ms_bin_info(oldpt.bin_index).accepted_up++;
                    else data_interface.get_ms_bin_info(oldpt.bin_index).rejected_up++;
                }


                if(move_stats.try_up){
                    if(move_stats.sucess_up) data_interface.get_ms_bin_info(oldpt.bin_index).sucess_up++;
                    else data_interface.get_ms_bin_info(oldpt.bin_index).failure_up++;
                }
                if(move_stats.try_same){
                    if(move_stats.sucess_same) data_interface.get_ms_bin_info(oldpt.bin_index).sucess_same++;
                    else data_interface.get_ms_bin_info(oldpt.bin_index).failure_same++;
                }
                if(move_stats.try_down){
                    if(move_stats.sucess_down) data_interface.get_ms_bin_info(oldpt.bin_index).sucess_down++;
                    else data_interface.get_ms_bin_info(oldpt.bin_index).failure_down++;
                }

                /*if(move_stats.try_same){
                //std::cout << "same";
                if(move_stats.sucess_same) DS_Interface.get_ms_bin_info(oldpt.bin_index).sucess_same++;
                else DS_Interface.get_ms_bin_info(oldpt.bin_index).failure_same++;
            }
            if(move_stats.try_up){
                if(move_stats.sucess_up) DS_Interface.get_ms_bin_info(oldpt.bin_index).sucess_up++;
                else DS_Interface.get_ms_bin_info(oldpt.bin_index).failure_up++;
            }
            if(move_stats.try_down){
                if(move_stats.sucess_down) DS_Interface.get_ms_bin_info(oldpt.bin_index).sucess_down++;
                else DS_Interface.get_ms_bin_info(oldpt.bin_index).failure_down++;
            }*/

                data_interface.get_ms_bin_info(oldpt.bin_index).num_intervals += move_stats.num_interval;




                /*if(DS_Interface.get_ms_bin_info(oldpt.bin_index).accepted_down + DS_Interface.get_ms_bin_info(oldpt.bin_index).rejected_down > 10000){
                DS_Interface.get_ms_bin_info(oldpt.bin_index).accepted_down = 0;
                DS_Interface.get_ms_bin_info(oldpt.bin_index).rejected_down = 0;
            }

            if(DS_Interface.get_ms_bin_info(oldpt.bin_index).accepted_up + DS_Interface.get_ms_bin_info(oldpt.bin_index).rejected_up > 10000){
                DS_Interface.get_ms_bin_info(oldpt.bin_index).accepted_up = 0;
                DS_Interface.get_ms_bin_info(oldpt.bin_index).rejected_up = 0;
            }

            if(DS_Interface.get_ms_bin_info(oldpt.bin_index).accepted_same + DS_Interface.get_ms_bin_info(oldpt.bin_index).rejected_same > 10000){
                DS_Interface.get_ms_bin_info(oldpt.bin_index).accepted_same = 0;
                DS_Interface.get_ms_bin_info(oldpt.bin_index).rejected_same = 0;
            }

            if(DS_Interface.get_ms_bin_info(oldpt.bin_index).tot_stats > 10000){
                DS_Interface.get_ms_bin_info(oldpt.bin_index).tot_stats = 0;
            }*/

            }
            else{
                data_interface.get_ms_bin_info(oldpt.bin_index).rw_out_of_domain = 0;
                data_interface.get_ms_bin_info(oldpt.bin_index).num_interval_down = 0;
                data_interface.get_ms_bin_info(oldpt.bin_index).num_interval_up = 0;
            }
        }
    }

    void reset_bin_info(Move_Set_Controller_Data& move_set_data){
        move_set_data.half_hist_up = 0;
        move_set_data.half_hist_down = 0;
        move_set_data.rw_up = 0;
        move_set_data.rw_same = 0;
        move_set_data.rw_down = 0;
        move_set_data.rw_one_down = 0;
        move_set_data.rw_out_of_domain = 0;

        /*bin_info.sucess = 0;
        bin_info.failure = 0;

        bin_info.sucess_up = 0;
        bin_info.failure_up = 0;

        bin_info.sucess_same = 0;
        bin_info.failure_same = 0;

        bin_info.sucess_down = 0;
        bin_info.failure_down = 0;

        bin_info.num_intervals = 0;
        bin_info.tot_stats = 0;*/

        move_set_data.metropolis_correction = 0;
        move_set_data.num_accepted = 0;

        move_set_data.cone_down_metropolis = 0;
        move_set_data.num_cone_down = 0;

        //bin_info.num_interval_down = 0;
        //bin_info.num_interval_up = 0;

        for(int i = 0; i <move_set_data.cones_trials_number.size(); i++){
            move_set_data.cones_trials_number[i] = 0;
            move_set_data.cones_trials_sucess_up[i] = 0;
            move_set_data.cones_trials_sucess_down[i] = 0;
        }
    }

    /*std::pair<double,Gradient_Move_Stats> generate_conformation(auto& startpt,auto& newpt,auto* physical_system,auto& move_set,auto& WL_DS_Interface){
        update_parameters(WL_DS_Interface);
        update_parameters_before_move(startpt,newpt,WL_DS_Interface,move_set,physical_system);
        std::pair<double,Gradient_Move_Stats> res = move_set.generate_conformation(startpt.pt,newpt.pt,get_move_params(startpt,WL_DS_Interface),physical_system);
        return res;
    }*/

    //helper functions
public:

    Gradient_Move_Params get_move_params(auto& x,auto& data_interface){

        Gradient_Move_Params params;

        params.radius = controller_params.radius;
        params.proba_cone = controller_params.proba_cone;
        params.proba_exploration = controller_params.proba_exploration;
        params.adaptative = controller_params.adaptative;

        int index = x.bin_index;
        params.current_bin = data_interface.get_bin_range(index);
        //std::cout << "index " << index << " bin ["  << WL_DS_Interface.get_bin_range(index).first << "," <<WL_DS_Interface.get_bin_range(index).second << "]" <<std::endl;
        //std::cout << "energy" << conf.energy << std::endl;

        double min_density = data_interface.get_general_bin_info(0).density;
        for(int i = 0 ; i < data_interface.get_number_of_bins();i++){
            if(min_density > data_interface.get_general_bin_info(i).density)
                min_density = data_interface.get_general_bin_info(i).density;
        }

        params.current_bin_density = exp(data_interface.get_general_bin_info(index).density - min_density);
        double maxDensity = 1000000000000000000000000000.;//workaround....
        if(std::isinf(params.current_bin_density) || params.current_bin_density > maxDensity)
            params.current_bin_density = maxDensity;//workaround

        params.use_cone = data_interface.get_ms_bin_info(index).use_cone;
        if(params.use_cone){
            //std::cout << "using cone"<<std::endl;
            params.cone_distribution = data_interface.get_ms_bin_info(index).cone_distribution;
        }

        //TODO check index size
        if(index < data_interface.get_number_of_bins() - 1){
            params.bin_up = data_interface.get_bin_range(index+1);
            params.up = true;
            params.up_bin_density = exp(data_interface.get_general_bin_info(index+1).density - min_density);
            if(std::isinf(params.up_bin_density) || params.up_bin_density > maxDensity)
                params.up_bin_density = maxDensity;//workaround
        }
        else{
            params.up = false;
        }
        if(index > 0){
            params.bin_down = data_interface.get_bin_range(index-1);
            params.down = true;
            params.down_bin_density = exp(data_interface.get_general_bin_info(index-1).density - min_density);
            if(std::isinf(params.down_bin_density) || params.down_bin_density > maxDensity)
                params.down_bin_density = maxDensity;//workaround
        }
        else{
            params.down = false;
        }

        return params;
    }

    void update_parameters_before_move(auto& current_ds_conformation,auto& next_ds_conformation,auto& WL_DS_Interface,auto& move_set,auto* physical_system){
        int index = current_ds_conformation.bin_index;
        if(WL_DS_Interface.get_ms_bin_info(index).search_best_cone){

            Gradient_Move_Params move_params = get_move_params(current_ds_conformation,WL_DS_Interface);

            for(int j = 0; j < WL_DS_Interface.get_ms_bin_info(index).cone_distribution_search.size(); j++){

                //replace the distribution with search distribution
                move_params.cone_distribution = WL_DS_Interface.get_ms_bin_info(index).cone_distribution_search[j];

                //then generate a new point and gather statistics. Thius new point is ignored by WL.
                //std::tuple<double, bool, bool> res_ = Base::sample_next_point(i,slow_check);
                auto move_res = move_set.generate_conformation(current_ds_conformation.pt,next_ds_conformation.pt,move_params,physical_system);
                auto move_stats = move_res.second;
                if(physical_system->check_boundary_condition_fast(next_ds_conformation.pt)){

                    WL_DS_Interface.get_ms_bin_info(index).cones_trials_number[j]++;
                    if(move_stats.interval_up)
                        WL_DS_Interface.get_ms_bin_info(index).cones_trials_sucess_up[j]++;
                    if(move_stats.interval_down)
                        WL_DS_Interface.get_ms_bin_info(index).cones_trials_sucess_down[j]++;
                }
            }
        }
    }

    std::vector<int> update_parameters(auto& WL_DS_Interface){

        std::vector<int> bins_to_split;

        //std::cout << "B"<<WL_DS_Interface.get_num_steps() << " " << WL_DS_Interface.get_gamma_index() << std::endl;;
        //std::cout << controller_params.update_parameters_frequency << " " << controller_params.update_stopping_time << std::endl;
        //std::cout << WL_DS_Interface.get_num_steps() % controller_params.update_parameters_frequency <<std::endl;

        if(WL_DS_Interface.get_num_steps() % controller_params.update_parameters_frequency == 0
                && WL_DS_Interface.get_gamma_index() < controller_params.update_stopping_time){

            //std::cout << "A"<<std::endl;

            if(controller_params.use_cone){

                bool splitted = false;
                for(int i = 0; i < WL_DS_Interface.get_number_of_bins(); i++){


                    //no cone is used yet
                    if(!WL_DS_Interface.get_ms_bin_info(i).use_cone){

                        double num_interval_down = (double)WL_DS_Interface.get_ms_bin_info(i).num_interval_down / (double)WL_DS_Interface.get_ms_bin_info(i).tot_stats;
                        double num_interval_up = (double)WL_DS_Interface.get_ms_bin_info(i).num_interval_up / (double)WL_DS_Interface.get_ms_bin_info(i).tot_stats;
                        double threshold = 0.05;

                        if(WL_DS_Interface.get_ms_bin_info(i).tot_stats > 10000){
                            if((num_interval_down < threshold && i > 0) || (num_interval_up < threshold && i < WL_DS_Interface.get_number_of_bins()-1)){

                                std::cout << "start search for cone in bin "<< i <<  " i down "<<  num_interval_down << " i up " << num_interval_up << std::endl;

                                WL_DS_Interface.get_ms_bin_info(i).use_cone = true;
                                WL_DS_Interface.get_ms_bin_info(i).search_best_cone = true;

                                //even when searching for the proper cone, this cone is used
                                double angle = 0;
                                angle = M_PI/4.;//M_PI*3/8; //magic number here, TODO remove
                                std::cout << "angle created " << angle << std::endl;
                                unsigned int dim = controller_params.reduced_dimension;
                                WL_DS_Interface.get_ms_bin_info(i).cone_distribution = Cone_Distribution<double*>(angle,dim);

                                //create search cones
                                double min_angle = 0.3;
                                double max_angle = 0.8 * M_PI/2.;//TODO: 0.8 should be a param...

                                for(int j = 0 ; j < WL_DS_Interface.get_ms_bin_info(i).cone_distribution_search.size();j++){
                                    double angle = min_angle + (max_angle-min_angle)/(WL_DS_Interface.get_ms_bin_info(i).cone_distribution_search.size() - 1.) * j;
                                    WL_DS_Interface.get_ms_bin_info(i).cone_distribution_search[j] = Cone_Distribution<double*>(angle,dim);
                                    WL_DS_Interface.get_ms_bin_info(i).cones_trials_number[j] = 0;
                                    WL_DS_Interface.get_ms_bin_info(i).cones_trials_sucess_up[j] = 0;
                                    WL_DS_Interface.get_ms_bin_info(i).cones_trials_sucess_down[j] = 0;
                                }

                                //TODO change this so that we keep histo... or maybe reset histo for everyone?
                                WL_DS_Interface.get_ms_bin_info(i).tot_stats = 0;
                                WL_DS_Interface.get_ms_bin_info(i).num_intervals = 0;
                                WL_DS_Interface.get_ms_bin_info(i).num_interval_up = 0;
                                WL_DS_Interface.get_ms_bin_info(i).num_interval_down = 0;
                            }
                        }

                    }

                    //we are searching for the best cone
                    if(WL_DS_Interface.get_ms_bin_info(i).use_cone && WL_DS_Interface.get_ms_bin_info(i).search_best_cone){

                        double proba_cone = controller_params.proba_cone;
                        double threshold = 0.8 * proba_cone / 2.;
                        bool should_split = true;

                        for(int j = 0 ; j < WL_DS_Interface.get_ms_bin_info(i).cone_distribution_search.size();j++){

                            double succes_up = (double)WL_DS_Interface.get_ms_bin_info(i).cones_trials_sucess_up[j] / (double)WL_DS_Interface.get_ms_bin_info(i).cones_trials_number[j];
                            double succes_down = (double)WL_DS_Interface.get_ms_bin_info(i).cones_trials_sucess_down[j] / (double)WL_DS_Interface.get_ms_bin_info(i).cones_trials_number[j];

                            if(WL_DS_Interface.get_ms_bin_info(i).cones_trials_number[j] > 10000){

                                //did we find a suitable cone?
                                if(( succes_up > threshold || i == WL_DS_Interface.get_number_of_bins() - 1 )
                                     && ( succes_down > threshold  || i == 0 ) ){

                                    std::cout << "suitable cone found for bin " << i << " angle: " << WL_DS_Interface.get_ms_bin_info(i).cone_distribution_search[j].get_angle() <<
                                    succes_up <<  " " << succes_down << std::endl;
                                    WL_DS_Interface.get_ms_bin_info(i).search_best_cone = false;
                                    WL_DS_Interface.get_ms_bin_info(i).cone_distribution = WL_DS_Interface.get_ms_bin_info(i).cone_distribution_search[j];
                                    should_split = false;
                                }
                                else{
                                    std::cout << "angle not suitable for cone " << i << " angle: "
                                              << WL_DS_Interface.get_ms_bin_info(i).cone_distribution_search[j].get_angle() << " sucess up "
                                              << succes_up <<  " sucess down " << succes_down <<  " num trials " << WL_DS_Interface.get_ms_bin_info(i).cones_trials_number[j] <<std::endl;
                                    //should_split = false;
                                }
                            }
                            else{
                                should_split = false;
                            }
                        }

                        if(should_split){
                            std::cout << "no suitable cone found, splitting if allowded " << i << "splitting allowded : " << controller_params.allow_splitting << std::endl;
                            if(controller_params.allow_splitting)
                                bins_to_split.push_back(i);
                        }


                        //if for every search cone, there was a suffisent number of trials AND no suitable cone was found, the bin should be splitted
                        //TODO: dichotomic search before
                        /*if(controller_params.allow_splitting && should_split){

                            std::cout << "splitting bin " << i << std::endl;
                            WL_DS_Interface.get_ms_bin_info(i).search_best_cone = false;
                            Base::WL_ds.split_bin(i);
                            if(i >0 && i < WL_DS_Interface.get_number_of_bins()-1){
                                i++; // the bin was divided so the array is larger!
                            }
                            Base::WL_ds.reset_histogram();
                            index_invalidated = true;
                        }*/
                    }
                }
            }

        }

        return bins_to_split;

    }


private:
    Parameters controller_params;
};


//========================================================================================================================================================
//========================================================================================================================================================
//========================================================================================================================================================
//========================================================================================================================================================

//Physical conformation needs a function get_grad, compute_energy and get_energy and a member data
//TODO: get_hess?
template <class Conformation>
class Gradient_Move_Set{
public:

    //typedef typename Physical_Conformation::Data_Type Data_Type;
    //typedef typename Physical_Conformation::Float_Type Float_Type;
    typedef std::vector<double> Data_Type;
    typedef double Float_Type;

    typedef Gradient_Move_Params Move_Params;
    typedef Gradient_Move_Stats Move_Stats;

    struct Parameters{
        std::vector<int> coords_to_remove;
    };

public:

    Gradient_Move_Set() = default;

    Gradient_Move_Set(auto* physical_system,Parameters params):
    coords_to_remove(params.coords_to_remove),
      rng(std::random_device{}())
    {
        internal_conf = new Conformation();
        physical_system->get_starting_sample(internal_conf);
        direction.resize(internal_conf->get_data().size());
        dimension = internal_conf->get_data().size();
        reduced_dimension = internal_conf->get_data().size() - coords_to_remove.size();
        reduced_direction.resize(reduced_dimension);
        reduced_grad.resize(reduced_dimension);

        //compute the coordinates map for coord to remove:
        for(int i =0; i < dimension;i++){
            if(std::find(coords_to_remove.begin(),coords_to_remove.end(),i) == coords_to_remove.end())
                coordinates_map.push_back(i);
        }
    }

    /*Gradient_Move_Set(Conformation* conf_):
        rng(std::random_device{}()),
        internal_conf(conf_)
    {}*/


    std::pair<double,Gradient_Move_Stats> generate_conformation(Conformation* const startingConf, Conformation* const newConformation,Move_Params& move_params, auto* physical_system){

        adaptative = move_params.adaptative;
        proba_cone = move_params.proba_cone;
        proba_exploration = move_params.proba_exploration;
        proba_sphere = 1 - proba_cone;

        bool use_gauss = false;

        generate_direction(startingConf,move_params);

        double dist = 0;

        //then generate the distance
        std::tuple<std::vector<double>,std::vector<double>,bool,bool,bool,bool> distrib_params = generate_distribution(startingConf,move_params,physical_system);
        bool interval_down = std::get<2>(distrib_params);
        bool interval_up = std::get<3>(distrib_params);
        bool interval_down_exists = std::get<4>(distrib_params);
        bool interval_up_exists = std::get<5>(distrib_params);

        /*std::cout << "move" << std::endl;
        auto intervals_ = std::get<0>(distrib_params);
        for(auto d:intervals_){
            for(int i = 0; i < internal_conf->get_data().size(); i++){
                internal_conf->get_data()[i] = startingConf->get_data()[i] + direction[i] * d;
            }
            physical_system->compute_energy(internal_conf);
            std::cout << "inter E " << internal_conf->get_energy() << std::endl;
        }
        std::cout << std::endl;*/

        std::bernoulli_distribution bernoulli(proba_exploration);

        bool use_exploration = bernoulli(rng);

        if(use_exploration){
            //std::cout << "use exploration" << std::endl;
            double gauss_sd = move_params.radius;
            //std::cout << "radius " << gauss_sd << std::endl;
            std::normal_distribution<> gaussian(0,gauss_sd);
            dist = gaussian(rng);
            //std::cout << dist << std::endl;
            use_gauss = true;
        }
        else{

            //this is dumb, optimize this some day
            std::vector<double> dist_intervals;
            std::vector<double> weight;
            dist_intervals.push_back(std::get<0>(distrib_params)[0]);
            dist_intervals.push_back(std::get<0>(distrib_params)[1]);
            dist_intervals.push_back(std::get<0>(distrib_params)[3]);
            weight.push_back(std::get<1>(distrib_params)[0]);
            weight.push_back(std::get<1>(distrib_params)[1]);
            for(int i = 2; i < std::get<1>(distrib_params).size();i++){
                if(std::get<0>(distrib_params)[2*i] < dist_intervals[0]){
                    dist_intervals.insert(dist_intervals.begin(),std::get<0>(distrib_params)[2*i]);
                    weight.insert(weight.begin(),std::get<1>(distrib_params)[i]);
                }
                else{
                    dist_intervals.push_back(std::get<0>(distrib_params)[2*i+1]);
                    weight.push_back(std::get<1>(distrib_params)[i]);
                }
            }

            std::piecewise_constant_distribution<double> prob_distrib(dist_intervals.begin(),dist_intervals.end(),weight.begin());
            dist = prob_distrib(rng);

        }

        //last step is to compute the probability of the dist we just computed for metropolis-hasting correction
        proba_last_move = probability_of_move(dist,std::get<0>(distrib_params),std::get<1>(distrib_params),startingConf,move_params);
        dist_last_move = dist;

        //compute new comfomation position and gradient
        for (int i = 0; i < dimension; i++){
            newConformation->get_data()[i] = startingConf->get_data()[i] + dist * direction[i];
        }
        physical_system->compute_energy(newConformation);

        bool is_cone = is_direction_in_cone(startingConf->get_grad(),move_params.cone_distribution.get_angle());

        //final step: compute metropolis correction
        //std::pair<std::vector<double>,std::vector<double>> new_distrib_params = generate_distribution(newConformation);
        //newConformation->metropolis_correction = probability_of_move(-dist,new_distrib_params.first,newConformation) / proba_last_move;
        //std::cout << probability_of_move(-dist,new_distrib_params.first,newConformation) << " " << proba << std::endl;

        //==================================================================================================================
        //this is for stats for adaptivity
        //sucess? check if point is in on of the bins

        Gradient_Move_Stats move_stats;
        move_stats.move_set_used = true;

        //move_stats.move_probability = proba_last_move;

        move_stats.interval_down = interval_down_exists;
        move_stats.interval_up = interval_up_exists;

        //move_stats.cone_down = false;
        if(!use_exploration && used_cone){
            std::vector<double> intervals = std::get<0>(distrib_params);
            //we are using the cone, study the metropolis correction
            if(dist > intervals[2] && dist < intervals[3]){
                move_stats.cone_down = true;
                //move_stats.cone_down_metropolis = newConformation->metropolis_correction;
            }
        }

        std::vector<double> intervals = std::get<0>(distrib_params);
        if(use_gauss){
            move_stats.sucess = true;
            move_stats.try_same = false;
            move_stats.try_up = false;
            move_stats.try_down = false;
        }
        else{
            move_stats.sucess = false;
            double e = newConformation->get_energy();
            if(e > move_params.bin_down.first && e < move_params.bin_down.second && move_params.down)
                move_stats.sucess = true;
            if(e > move_params.bin_up.first && e < move_params.bin_up.second && move_params.up)
                move_stats.sucess = true;
            if(e > move_params.current_bin.first && e < move_params.current_bin.second)
                move_stats.sucess = true;

            move_stats.sucess_same = false;
            move_stats.try_same = false;

            move_stats.sucess_up = false;
            move_stats.try_up = false;

            move_stats.sucess_down = false;
            move_stats.try_down = false;

            if(interval_down && interval_up){

                if(dist > intervals[0] && dist < intervals[3]){
                    move_stats.try_same = true;
                    if(e > move_params.current_bin.first && e < move_params.current_bin.second){
                        move_stats.sucess_same = true;
                    }
                }
                if(dist > intervals[4] && dist < intervals[5]){
                    move_stats.try_down = true;
                    if(e > move_params.bin_down.first && e < move_params.bin_down.second){
                        move_stats.sucess_down = true;
                    }
                    /*else{
                        std::cout << "bug1";
                        std::tuple<std::vector<double>,std::vector<double>,bool,bool,bool,bool> distrib_params2 = generate_distribution(startingConf);
                    }*/
                }

                if(dist > intervals[6] && dist < intervals[7]){
                    move_stats.try_up = true;
                    if(e > move_params.bin_up.first && e < move_params.bin_up.second){
                        move_stats.sucess_up = true;
                    }
                }
            }

            if(interval_down && (!interval_up)){
                if(dist > intervals[0] && dist < intervals[3]){
                    move_stats.try_same = true;
                    if(e > move_params.current_bin.first && e < move_params.current_bin.second){
                        move_stats.sucess_same = true;
                    }
                }
                if(dist > intervals[4] && dist < intervals[5]){
                    move_stats.try_down = true;
                    if(e > move_params.bin_down.first && e < move_params.bin_down.second){
                        move_stats.sucess_down = true;
                    }
                    /*else{
                        std::cout << "bug2";
                        std::tuple<std::vector<double>,std::vector<double>,bool,bool,bool,bool> distrib_params2 = generate_distribution(startingConf);
                    }*/
                }
            }

            if((!interval_down) && interval_up){
                if(dist > intervals[0] && dist < intervals[3]){
                    move_stats.try_same = true;
                    if(e > move_params.current_bin.first && e < move_params.current_bin.second){
                        move_stats.sucess_same = true;
                    }
                }
                if(dist > intervals[4] && dist < intervals[5]){
                    move_stats.try_up = true;
                    if(e > move_params.bin_up.first && e < move_params.bin_up.second){
                        move_stats.sucess_up = true;
                    }
                }
            }

            if((!interval_down) && (!interval_up)){
                move_stats.try_same = true;
                if(e > move_params.current_bin.first && e < move_params.current_bin.second){
                    move_stats.sucess_same = true;
                }
            }

        }
        move_stats.num_interval = intervals.size()/2;

        return {proba_last_move,move_stats};
    }

    double get_move_probability(Conformation* const start, Conformation* const end,Move_Params params, auto* physical_system){

        adaptative = params.adaptative;
        proba_cone = params.proba_cone;
        proba_exploration = params.proba_exploration;
        proba_sphere = 1 - proba_cone;

        /*auto intervals = std::get<0>(start_distrib_params);
        for(auto d:intervals){
            for(int i = 0; i < internal_conf->get_data().size(); i++){
                internal_conf->get_data()[i] = start->get_data()[i] + direction[i] * d;
            }
            physical_system->compute_energy(internal_conf);
            std::cout << "inter E " << internal_conf->get_energy() << std::endl;
        }
        std::cout << std::endl;*/

        double dist_move = 0;
        for(int i = 0; i < start->get_data().size(); i++){
            direction[i] = end->get_data()[i] - start->get_data()[i];
            dist_move += (start->get_data()[i] - end->get_data()[i])*(start->get_data()[i] - end->get_data()[i]);
        }
        dist_move = std::sqrt(dist_move);
        for(int i = 0; i < start->get_data().size(); i++){
            direction[i] = direction[i] / dist_move;
        }
        //if(end->get_data()[0] - start->get_data()[0] < 0)
        //    dist_move = - dist_move;


        std::tuple<std::vector<double>,std::vector<double>,bool,bool,bool,bool> start_distrib_params = generate_distribution(start,params,physical_system);

        double proba = probability_of_move(dist_move,std::get<0>(start_distrib_params),std::get<1>(start_distrib_params),start,params);
        //std::tuple<std::vector<double>,std::vector<double>,bool,bool,bool,bool> start_distrib_params2 = generate_distribution(start,params,physical_system);

        //std::cout << "P " << proba << " dist " << dist_move << std::endl;

        return proba;
    }

public:

    void set_dimension(unsigned int dim){
        dimension = dim;
        internal_pos.resize(dim);
        direction.resize(dim);
    }

    unsigned int get_dimension(){
        return dimension;
    }

    std::pair<double,double> get_Taylor(const Conformation* const startingConf, auto* physical_system){

        double derivative = 0;

        //very small step to estimate hessian matrix
        double epsilon = 0.00000001;
        for (int i = 0; i < dimension; i++){
            internal_conf->get_data()[i] = startingConf->get_data()[i] + epsilon * direction[i];
            derivative += startingConf->get_grad()[i] * direction[i];
        }

        physical_system->compute_energy(internal_conf);
        double derivative2 = 0;
        for (int i = 0; i < dimension; i++){
            derivative2 += internal_conf->get_grad()[i] * direction[i];
        }

        double hessianFactor = (derivative2 - derivative) / epsilon;
        return {derivative,hessianFactor};
    }


    std::tuple<double,double,bool> getIntersection(double e0,double d1,double d2,double e){
        //e(h) = e(x_0 + h*direction) = e_0 + d1*h + d2/2*h^2 + O(h^2)
        //e(h) = e
        //d2/2*h^2 + d1*h + e_0 - e = 0

        //special case for linear functions. TODO: change this to epsilon??
        if(d2 == 0){
            double h1 = (e - e0)/d1;
            return {h1,h1,true};
        }

        double delta = d1*d1 - 2 * d2 * (e0 - e);
        if(delta > 0){
            double h1 = (-d1 - sqrt(delta)) / (d2);
            double h2 = (-d1 + sqrt(delta)) / (d2);

            if(std::abs(h1) < std::abs(h2))
                return {h1,h2,true};
            else
                return {h2,h1,true};
        }
        else{
            //no solution!
            return {0,0,false};
        }

    }

    void generate_direction_sphere(){

        //TODO:use sphere distribution from Cone_Stribution.hpp
        std::normal_distribution<> gaussian(0,1);

        for(int i = 0; i < dimension; i++){
            direction[i]=0;
        }
        double norm = 0;
        for(int i = 0; i < reduced_dimension;i++){
            direction[coordinates_map[i]] = gaussian(rng);
            norm += direction[coordinates_map[i]]*direction[coordinates_map[i]];
        }

        norm = sqrt(norm);

        for(int i = 0; i < direction.size();i++){
            direction[i] = direction[i]/norm;
        }

    }

    void generate_direction_cone(Cone_Distribution<double*>& cone,double* grad){

        double* direction_ = (double*)reduced_direction.data();

        for(int i = 0; i < reduced_dimension;i++){
            reduced_grad[i] = grad[coordinates_map[i]];
        }
        double* grad_ = (double*)reduced_grad.data();
        //this generate in the half cone, so with proba one half take -direction
        cone(rng,direction_,grad_);
        std::bernoulli_distribution bernoulli(0.5);
        for(int i = 0; i < dimension; i++){
            direction[i] = 0;
        }
        if(bernoulli(rng)){
            for(int i = 0; i < reduced_dimension;i++){
                direction[coordinates_map[i]] = -reduced_direction[i];
            }
        }
        else{
            for(int i = 0; i < reduced_dimension;i++){
                direction[coordinates_map[i]] = reduced_direction[i];
            }
        }
    }

    void generate_direction(Conformation* const conf, Move_Params& move_params){
        bool use_cone = move_params.use_cone;
        used_cone = false;
        if(use_cone){
            std::discrete_distribution<> d({proba_cone,proba_sphere});
            int sphere = d(rng);
            if(sphere){
                generate_direction_sphere();
            }
            else{
                generate_direction_cone(move_params.cone_distribution,conf->get_grad_as_C_array());
            }
        }
        else{
            generate_direction_sphere();
        }
    }

    std::pair<int,std::array<double,4>> get_interval(double d1,double d2,double e0,std::pair<double,double> bin){

        std::tuple<double,double,bool> Ia;
        std::tuple<double,double,bool> Ib;

        Ia = getIntersection(e0,d1,d2,bin.first);
        Ib = getIntersection(e0,d1,d2,bin.second);

        std::array<double,4> res;
        int intervalNumber = 0;

        if(std::get<2>(Ia) && std::get<2>(Ib)){
            double a1 = std::get<0>(Ia);
            double a2 = std::get<1>(Ia);
            double b1 = std::get<0>(Ib);
            double b2 = std::get<1>(Ib);

            std::array<std::pair<double,bool>,4> pts;
            pts[0] = {a1,true};
            pts[1] = {a2,true};
            pts[2] = {b1,false};
            pts[3] = {b2,false};
            [](std::pair<double,bool> a, std::pair<double,bool> b) {return a.first < b.first;};
            struct {
                bool operator()(std::pair<double,bool>a,std::pair<double,bool>b )const{return a.first<b.first;}
            } customLess;
            std::sort(pts.begin(),pts.end(),customLess);

            for(int i = 0 ; i < 3; i++){
                if(pts[i].second != pts[i+1].second){
                    res[2*intervalNumber] = pts[i].first;
                    res[2*intervalNumber+1] = pts[i+1].first;
                    intervalNumber++;
                }
            }

        }
        else{
            if(std::get<2>(Ia)){
                intervalNumber = 1;
                res[0] = std::get<0>(Ia);
                res[1] = std::get<1>(Ia);
            }
            else{
                intervalNumber = 1;
                res[0] = std::get<0>(Ib);
                res[1] = std::get<1>(Ib);
            }
        }

        if(res[0] > res[1]){
            double c = res[0];
            res[0] = res[1];
            res[1] = c;
        }
        if(res[2] > res[3]){
            double c = res[2];
            res[2] = res[3];
            res[3] = c;
        }

        double epsilon = 0.0001;//TODO remove?
        if(intervalNumber == 2){
            if(std::abs(res[2] - res[1]) < epsilon){
                intervalNumber = 1;
                res[1] = res[3];
            }
            if(std::abs(res[0] - res[3]) < epsilon){
                intervalNumber = 1;
                res[0] = res[2];
            }
        }

        return {intervalNumber,res};
    }


    bool are_intervals_adjacents(const std::pair<double,double>& i1,const std::pair<double,double>& i2){
        double epsilon = 0.0000001; // TODO remove this
        double a = std::abs(i1.first - i2.second);
        double b = std::abs(i1.second - i2.first);
        if(std::abs(i1.first - i2.second) < epsilon || std::abs(i1.second - i2.first) < epsilon)
            return true;
        else
            return false;
    }

    std::tuple<std::vector<double>,std::vector<double>,bool,bool,bool,bool> generate_distribution(const Conformation* const startingConf,
                                                                                                  Move_Params& move_params, auto* physical_system){
        std::pair<double,double> taylor = get_Taylor(startingConf,physical_system);
        double d1 = taylor.first;
        double d2 = taylor.second;
        double e0 = startingConf->get_energy();

        //DEBUG
        double dot = 0;
        double norm = 0;
        for(int i = 0 ; i < dimension; i++){
            norm += startingConf->get_data()[i]*startingConf->get_data()[i];
            dot += startingConf->get_data()[i] * direction[i];
        }
        norm = sqrt(norm);
        dot = dot / norm;
        //END DEBUG

        std::array<std::tuple<double,double,bool>,3> Ia;
        std::array<std::tuple<double,double,bool>,3> Ib;

        int bin_number = 1;


        //this can probably be optimized with an array instead...
        std::vector<double> intervals;
        std::vector<double> weight;
        bool interval_up = false;
        bool interval_up_exists = false;
        bool interval_down = false;
        bool interval_down_exists = false;

        double length_same = 0;
        double weight_same = 0;
        double weight_down = 0;
        double weight_up = 0;

        auto res_current_ = get_interval(d1,d2,e0,move_params.current_bin);
        std::pair<double,double> res_current;
        if(res_current_.first > 0){
            if(res_current_.second[0] * res_current_.second[1] < 0){
                res_current.first = res_current_.second[0];
                res_current.second = res_current_.second[1];
            }
            else{
                res_current.first = res_current_.second[2];
                res_current.second = res_current_.second[3];
            }
        }

        if(res_current_.first){
            intervals.push_back(res_current.first);
            intervals.push_back((res_current.second + res_current.first) / 2.);
            intervals.push_back((res_current.second + res_current.first) / 2.);
            intervals.push_back(res_current.second);
            //weight.push_back(1./std::abs(res_current.second.first - res_current.second.second));
            //weight.push_back(1./std::abs(res_current.second.first - res_current.second.second));
            if(!adaptative){
                weight.push_back(1./3.);
                weight.push_back(1./3.);
            }
            else{
                weight.push_back(0.5);
                weight.push_back(0.5);
            }
            length_same = std::abs(res_current.first - res_current.second) /2;
        }
        else{
            std::cout << "No solution for interval - It is either a bug in WL or your gradient / energy is wrong.  [" <<
                         move_params.current_bin.first << "," << move_params.current_bin.second << "]  " <<
                         d1 << " " << d2 << " " << e0 << std::endl;
        }


        if(move_params.down){

            auto res_down_ = get_interval(d1,d2,e0,move_params.bin_down);
            if(res_down_.first > 0){

                for(int i = 0; i < res_down_.first; i++){

                    std::pair<double,double> res_down = {res_down_.second[2*i],res_down_.second[2*i+1]};

                    if(are_intervals_adjacents(res_current,res_down)){
                        interval_down_exists = true;

                        //if( (res_down.first < intervals[1] && intervals[0] * intervals[1] < 0) || (res_down.first > intervals[1] && intervals[2] * intervals[3] < 0)){
                            interval_down = true;
                            if(res_down.first < intervals[1]){
                                intervals.push_back((res_down.second + res_down.first) / 2.);
                                intervals.push_back(res_down.second);
                            }
                            else{
                                intervals.push_back(res_down.first);
                                intervals.push_back((res_down.second + res_down.first) / 2.);
                            }

                            if(!adaptative){
                                weight.push_back(1./3);
                            }
                            else{

                                double length_down = std::abs(res_down.first - res_down.second)/2.;

                                if(length_down < 0.0000000001 || length_down > 0.1){
                                    std::cout << "length down " << length_down << " ";
                                }

                                double weight_down_ = move_params.current_bin_density;// move_params.cone_distribution_down.get_cone_proportion();
                                double weight_same_ = move_params.down_bin_density;
                                double tot = weight_down_*length_down + weight_same_*length_same;
                                //std::cout << "tot down " << tot << " " << weight_down_ << " "  << weight_same_;
                                if(std::isnan(tot) || std::isnan(weight_down_) || std::isnan(weight_same_) || tot == 0 || std::isnan(weight_down)){
                                    std::cout << " NAN down" << tot << " " << weight_down_ << " " << weight_same_ << std::endl;
                                }
                                weight_down = 0.5*length_down * weight_down_ / tot;
                                weight.push_back(weight_down);
                                if(res_down.first < intervals[1]){
                                    weight[0] =  0.5*length_same * weight_same_ / tot;
                                    weight[1] =  0.5;
                                }
                                else{
                                    weight[1] = 0.5*length_same * weight_same_ / tot;
                                    weight[0] = 0.5;
                                }
                                //std::cout << weight_down << std::endl ;
                                weight_same = 0.5 * weight_same_ / tot;

                            }
                       // }
                    }
                }
            }
        }


        if(move_params.up){

            auto res_up_ = get_interval(d1,d2,e0,move_params.bin_up);
            if(res_up_.first > 0){

                for(int i = 0; i < res_up_.first; i++){

                    std::pair<double,double> res_up = {res_up_.second[2*i],res_up_.second[2*i+1]};
                    double a = res_up_.second[2*i];
                    double b = res_up_.second[2*i+1];
                    if(are_intervals_adjacents(res_current,res_up)){

                        interval_up_exists = true;

                        //if( (res_up.first < intervals[1] && intervals[0] * intervals[1] < 0) || (res_up.first > intervals[1] && intervals[2] * intervals[3] < 0)){
                            interval_up = true;
                            //intervals.push_back(res_up.second.first);
                            //intervals.push_back(res_up.second.second);
                            if(res_up.first < intervals[1]){
                                intervals.push_back((res_up.second + res_up.first) / 2.);
                                intervals.push_back(res_up.second);
                            }
                            else{
                                intervals.push_back(res_up.first);
                                intervals.push_back((res_up.second + res_up.first) / 2.);
                            }

                            if(!adaptative){
                                weight.push_back(1./3);
                            }
                            else{

                                double length_up = std::abs(res_up.first - res_up.second)/2.;
                                //double weight_up_ = move_params.up_bin_density;
                                //double weight_same_ = move_params.current_bin_density;
                                double weight_up_ = move_params.current_bin_density;// move_params.cone_distribution_up.get_cone_proportion();
                                double weight_same_ = move_params.up_bin_density;
                                double tot = weight_up_*length_up + weight_same_*length_same;
                                //std::cout << "tot up " << tot << " " << weight_up_ << " "  << weight_same_;
                                weight_up = 0.5*length_up* weight_up_ / tot;
                                if(std::isnan(tot) || std::isnan(weight_up_) || std::isnan(weight_same_) || tot == 0 || std::isnan(weight_up)){
                                    std::cout << " NAN up" << tot << " " << weight_up_ << " " << weight_same_ << std::endl;
                                }
                                weight.push_back(weight_up);
                                if(res_up.first < intervals[1]){
                                    weight[0] =  0.5*length_same *  weight_same_ / tot;
                                    weight[1] =  0.5;
                                }
                                else{
                                    weight[1] = 0.5*length_same * weight_same_ / tot;
                                    weight[0] = 0.5;
                                }
                                //std::cout << weight_up << std::endl ;
                                weight_same = 0.5 * weight_same_ / tot;

                            }
                        //}
                    }
                }
            }
        }



        //TODO: remove when not in debug
        for(int i = 0; i < weight.size();i++){
            if(std::isnan(weight[i])){
                std::cout << "NAN" << i << std::endl;
                std::cout << weight_down << " " << weight_same << " " <<weight_up << std::endl;
            }
        }
        return {intervals,weight,interval_down,interval_up,interval_down_exists,interval_up_exists};
    }

    bool is_direction_in_cone(const Data_Type& cone_dir,double cone_angle){
        double dot_cone_direction = 0;
        double cone_dir_norm = 0;
        for(int i = 0; i < direction.size();i++){
            dot_cone_direction += direction[i] * cone_dir[i];
            cone_dir_norm += cone_dir[i]*cone_dir[i];
        }
        cone_dir_norm = sqrt(cone_dir_norm);
        double angle = std::acos(dot_cone_direction/cone_dir_norm);
        if(angle < cone_angle || angle > M_PI - cone_angle){
            return true;
        }
        else{
            return false;
        }
    }

    //this is not renormalized by the area of the sphere
    double get_proba_of_direction(Conformation* const conf, Move_Params& move_params){

        double vol_sphere = get_sphere_area(1,reduced_dimension);
        if(move_params.use_cone){

            bool is_in_cone = is_direction_in_cone(conf->get_grad(),move_params.cone_distribution.get_angle());
            double cone_ratio = 2*move_params.cone_distribution.get_cone_proportion();
            return 2*(is_in_cone*proba_cone/cone_ratio + proba_sphere) / vol_sphere;
        }
        else{
            return 2 / vol_sphere; //return 2 because dir or -dir gives the same results
        }
    }

    //TODO renomralize interval weights
    double proba_from_intervals(std::vector<double> intervals, std::vector<double> weights, double dist){

        int num_intervals = intervals.size()/2;
        double prob_interval = 0;
        double prob_tot = 0;

        for(int i = 0; i < num_intervals;i++){
            if(dist > intervals[2*i] && dist < intervals[2*i+1])
                prob_interval = weights[i]/std::abs(intervals[2*i+1]-intervals[2*i]);//1./num_intervals / (intervals[2*i+1]-intervals[2*i]);
            prob_tot += weights[i];//* std::abs(intervals[2*i+1]-intervals[2*i]);
        }


        return prob_interval / prob_tot;
    }


    double probability_of_move(double distance, std::vector<double> intervals , std::vector<double> weights, Conformation* const conf, Move_Params& move_params){

        double gauss_sd = move_params.radius;
        double prob_gauss = exp(-distance*distance/2/gauss_sd/gauss_sd)/gauss_sd/sqrt(2*M_PI);

        //double proba_dir = get_proba_of_direction(conf,move_params);
        //double vol_sphere = get_sphere_area(std::abs(distance),reduced_dimension);
        //std::cout << "dist" << distance << "  " << std::pow(distance,reduced_dimension-1) << "\n";
        double proba = get_proba_of_direction(conf,move_params) *
                ( (1 - proba_exploration) * proba_from_intervals(intervals,weights,distance) /std::pow(std::abs(distance),reduced_dimension-1) /// get_sphere_area(std::abs(distance),reduced_dimension)
                  + proba_exploration * prob_gauss );
        return proba;
    }



    void set_proba_exploration(double proba){
        proba_exploration = proba;
    }

    void set_adaptativity(bool adapt){
        adaptative = adapt;
    }

    void set_proba_cone(double prob_cone){
        proba_cone = prob_cone;
        proba_sphere = 1 - proba_cone;
    }

    double get_proba_cone(){
        return proba_cone;
    }


public:
    double proba_last_move = 0;
    double dist_last_move = 0;

    double proba_sphere = 1;
    double proba_cone = 1 - proba_sphere;

    bool used_cone = false;//internal state for stats

    double proba_exploration = 0;


    Conformation* internal_conf;
    std::vector<Float_Type> internal_pos;

    std::vector<Float_Type> direction;
    std::vector<double> reduced_direction;
    std::vector<double> reduced_grad;

    bool adaptative = false;

    std::vector<int> coords_to_remove;

private:
    unsigned int dimension = 0;
    unsigned int reduced_dimension = 0;
    std::vector<int> coordinates_map;
    std::mt19937 rng;    // random-number engine used (Mersenne-Twister in this case)

};


//template <class Conformation>
class Gradient_Move_Set_Traits{
public:

    //typedef Gradient_Move_Params Move_Params;
    //typedef Gradient_Move_Set Move_Set;
    template<class Conformation>
    using Move_Set = Gradient_Move_Set<Conformation>;
    //typedef Gradient_Move_Stats Move_Stats;
    template<class Conformation>
    using Controller = Gradient_Move_Set_Controller<Conformation>;
    //template<class Conformation>
    //using Data_Updater = Gradient_Move_Set_Data_Updater;//<Conformation>;

    /*class Move_Set_DS{
    public:
        struct Bin_Info{};

        void update_info(const T_DS_conformation<Conformation>& newpt,const T_DS_conformation<Conformation>& oldpt,
                         const bool& accepted,const bool& boundary_check,
                         std::vector<Bin_properties_MS<Bin_Info>>& Bin_properties, const std::vector<Bin_energy_range>& bin_ranges){

        }

        void reset_bin_info(Bin_Info& bin_info){}
    };*/
};

#endif
