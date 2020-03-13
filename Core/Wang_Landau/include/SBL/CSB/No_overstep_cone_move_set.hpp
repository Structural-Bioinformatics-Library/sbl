#ifndef ADAPTATIVE_MOVE_SET_HPP
#define ADAPTATIVE_MOVE_SET_HPP

#include <algorithm>

//#include <SBL/CSB/WL_MS.hpp>
#include <SBL/CSB/Cone_distribution.hpp>
#include <SBL/CSB/No_overstep_1D.hpp>

namespace SBL
{

namespace GT
{

//!
//! \brief No overstep cone move set params.
//! 
struct No_Overstep_Cone_Move_Params{

    double proba_cone;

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


//!
//! \brief No overstep cone move set stats.
//! 
struct No_Overstep_Cone_Move_Stats{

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
};

//template<class Conformation>


//========================================================================================================================================================
//========================================================================================================================================================
//========================================================================================================================================================
//========================================================================================================================================================

//!
//! \brief No overstep cone move set controller.
//! 
template <class Conformation>
class T_No_Overstep_Cone_Move_Set_Controller{
public:

    struct Parameters{
        int update_parameters_frequency = 1;
        int update_stopping_time = 1;
        bool use_cone = false;
        bool allow_splitting = false;
        int reduced_dimension = 0;
        double proba_cone = 0.1;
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

    T_No_Overstep_Cone_Move_Set_Controller() = default;

    T_No_Overstep_Cone_Move_Set_Controller(Parameters params):controller_params(params){}

    void update_info(const auto& newpt,const auto& oldpt,
                     const bool& accepted,const bool& boundary_check, No_Overstep_Cone_Move_Stats& move_stats,
                     auto& data_interface){

        if(move_stats.move_set_used){
            if(boundary_check){


                if(move_stats.interval_down){
                    data_interface.get_ms_bin_info(oldpt.bin_index).num_interval_down++;
                }
                if(move_stats.interval_up){
                    data_interface.get_ms_bin_info(oldpt.bin_index).num_interval_up++;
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

                data_interface.get_ms_bin_info(oldpt.bin_index).num_intervals += move_stats.num_interval;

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

        move_set_data.metropolis_correction = 0;
        move_set_data.num_accepted = 0;

        for(int i = 0; i <move_set_data.cones_trials_number.size(); i++){
            move_set_data.cones_trials_number[i] = 0;
            move_set_data.cones_trials_sucess_up[i] = 0;
            move_set_data.cones_trials_sucess_down[i] = 0;
        }
    }

    //helper functions
public:

    No_Overstep_Cone_Move_Params get_move_params(auto& x,auto& data_interface){

        No_Overstep_Cone_Move_Params params;

        params.proba_cone = controller_params.proba_cone;

        int index = x.bin_index;
        params.current_bin = data_interface.get_bin_range(index);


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
            params.cone_distribution = data_interface.get_ms_bin_info(index).cone_distribution;
        }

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

            No_Overstep_Cone_Move_Params move_params = get_move_params(current_ds_conformation,WL_DS_Interface);

            for(int j = 0; j < WL_DS_Interface.get_ms_bin_info(index).cone_distribution_search.size(); j++){

                //replace the distribution with search distribution
                move_params.cone_distribution = WL_DS_Interface.get_ms_bin_info(index).cone_distribution_search[j];
                move_params.proba_cone = 1;

                //then generate a new point and gather statistics. Thius new point is ignored by WL.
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

        if(WL_DS_Interface.get_num_steps() % controller_params.update_parameters_frequency == 0
                && WL_DS_Interface.get_gamma_index() < controller_params.update_stopping_time){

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

                        double proba_cone = 1;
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

//!
//! \brief No overstep cone move set.
//! 
template <class Conformation>
class T_No_Overstep_Cone_Move_Set{
public:

    typedef std::vector<double> Data_Type;
    typedef double Float_Type;

    typedef No_Overstep_Cone_Move_Params Move_Params;
    typedef No_Overstep_Cone_Move_Stats Move_Stats;

    struct Parameters{
        std::vector<int> coords_to_remove;
    };

public:

    T_No_Overstep_Cone_Move_Set() = default;

    T_No_Overstep_Cone_Move_Set(auto* physical_system,Parameters params):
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

        no_overstep = No_Overstep<Float_Type,Conformation>(dimension,physical_system);

        //compute the coordinates map for coord to remove:
        for(int i =0; i < dimension;i++){
            if(std::find(coords_to_remove.begin(),coords_to_remove.end(),i) == coords_to_remove.end())
                coordinates_map.push_back(i);
        }
    }


    template<class Physical_System>
    std::pair<double,No_Overstep_Cone_Move_Stats> generate_conformation(Conformation* const startingConf, Conformation* const newConformation,Move_Params& move_params, Physical_System* physical_system){

        proba_cone = move_params.proba_cone;
        proba_sphere = 1 - proba_cone;

        generate_direction(startingConf,move_params);

        std::pair<double,No_Overstep_Cone_Move_Stats> res_no_overstep = no_overstep.template generate_conformation<Move_Params,Move_Stats,Physical_System,std::mt19937>
                (startingConf,newConformation,direction,move_params,physical_system,rng);
        No_Overstep_Cone_Move_Stats move_stats = res_no_overstep.second;
        move_stats.move_set_used = true;


        double dist_move = 0;
        for(int i = 0; i < startingConf->get_data().size(); i++){
            dist_move += (startingConf->get_data()[i] - newConformation->get_data()[i])*(startingConf->get_data()[i] - newConformation->get_data()[i]);
        }
        //This way, the '1D' proba of the move from the No overstep class to avoid recomputing Taylor expension.
        proba_last_move = get_proba_of_direction(startingConf,move_params)*res_no_overstep.first/std::pow(std::abs(dist_move),reduced_dimension-1);

        return {proba_last_move,move_stats};
    }

    double get_move_probability(Conformation* const start, Conformation* const end,Move_Params move_params, auto* physical_system){

        proba_cone = move_params.proba_cone;
        proba_sphere = 1 - proba_cone;

        double dist_move = 0;
        for(int i = 0; i < start->get_data().size(); i++){
            dist_move += (start->get_data()[i] - end->get_data()[i])*(start->get_data()[i] - end->get_data()[i]);
        }
        return get_proba_of_direction(start,move_params)*
                no_overstep.get_move_probability(start,end,move_params,physical_system)/std::pow(std::abs(dist_move),reduced_dimension-1);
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



public:
    double proba_last_move = 0;
    double dist_last_move = 0;

    double proba_sphere = 1;
    double proba_cone = 1 - proba_sphere;

    bool used_cone = false;//internal state for stats


    Conformation* internal_conf;
    std::vector<Float_Type> internal_pos;

    std::vector<Float_Type> direction;
    std::vector<double> reduced_direction;
    std::vector<double> reduced_grad;

    std::vector<int> coords_to_remove;

private:
    unsigned int dimension = 0;
    unsigned int reduced_dimension = 0;
    std::vector<int> coordinates_map;
    std::mt19937 rng;    // random-number engine used (Mersenne-Twister in this case)

    No_Overstep<Float_Type,Conformation> no_overstep;

};

//!
//! \brief No overstep cone move set traits: a move set that aims to sample neighbourings energy strata, and uses the cone strategy for better mixing. See paper for details.
//! 
class No_Overstep_Cone_Move_Set_Traits{
public:

    template<class Conformation>
    using Move_Set = T_No_Overstep_Cone_Move_Set<Conformation>;
    template<class Conformation>
    using Controller = T_No_Overstep_Cone_Move_Set_Controller<Conformation>;

};

}//end namespace GT

}//end namespace SBL

#endif
