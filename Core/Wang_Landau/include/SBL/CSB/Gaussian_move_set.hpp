#ifndef WL_MS
#define WL_MS

#include <iostream>
#include <map>
#include <random>
#include <vector>


struct Gaussian_Move_Params{

    double sigma = 1;
};


struct Gaussian_Move_Stats{

    bool move_set_used = false;
};

//template<class Conformation>


//========================================================================================================================================================
//========================================================================================================================================================
//========================================================================================================================================================
//========================================================================================================================================================

template <class Conformation>
class Gaussian_Move_Set_Controller{
public:

    struct Parameters{
        double sigma = 1;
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


        //energy average inside the bin, used for improving accuracy of integral computation,
        //see Obviating the bin width effect of the 1/talgorithm formultidimensional numerical integration
        double energy_average = 0;
        double energy_average_num_pts = 0;

        uint64_t num_accepted = 0;

    };

    Gaussian_Move_Set_Controller() = default;

    Gaussian_Move_Set_Controller(Parameters params):controller_params(params){}

    void update_info(const auto& newpt,const auto& oldpt,
                     const bool& accepted,const bool& boundary_check, Gaussian_Move_Stats& move_stats,
                     auto& data_interface){

        if(move_stats.move_set_used){
            if(boundary_check){


                if(accepted) data_interface.get_ms_bin_info(oldpt.bin_index).num_accepted++;
                if(accepted) data_interface.get_ms_bin_info(newpt.bin_index).tot_stats++;
                else data_interface.get_ms_bin_info(oldpt.bin_index).tot_stats++;

                if(newpt.bin_index > oldpt.bin_index) data_interface.get_ms_bin_info(oldpt.bin_index).rw_up++;
                if(newpt.bin_index == oldpt.bin_index) data_interface.get_ms_bin_info(oldpt.bin_index).rw_same++;
                if(newpt.bin_index < oldpt.bin_index) data_interface.get_ms_bin_info(oldpt.bin_index).rw_down++;

                if(newpt.bin_index == oldpt.bin_index -1) data_interface.get_ms_bin_info(oldpt.bin_index).rw_one_down++;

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

            }
            else{
                data_interface.get_ms_bin_info(oldpt.bin_index).rw_out_of_domain = 0;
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


        move_set_data.num_accepted = 0;

    }


    //helper functions
public:

    Gaussian_Move_Params get_move_params(auto& x,auto& data_interface){

        Gaussian_Move_Params params;
        params.sigma = controller_params.sigma;

        return params;
    }

    void update_parameters_before_move(auto& current_ds_conformation,auto& next_ds_conformation,auto& WL_DS_Interface,auto& move_set,auto* physical_system){
    }

    std::vector<int> update_parameters(auto& WL_DS_Interface){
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
class Gaussian_Move_Set{
public:

    //typedef typename Physical_Conformation::Data_Type Data_Type;
    //typedef typename Physical_Conformation::Float_Type Float_Type;
    typedef std::vector<double> Data_Type;
    typedef double Float_Type;

    typedef Gaussian_Move_Params Move_Params;
    typedef Gaussian_Move_Stats Move_Stats;

    struct Parameters{
        std::vector<int> coords_to_remove;
    };

public:

    Gaussian_Move_Set() = default;

    Gaussian_Move_Set(auto* physical_system,Parameters params):
    coords_to_remove(params.coords_to_remove),
      rng(std::random_device{}())
    {
        Conformation* internal_conf = new Conformation();
        physical_system->get_starting_sample(internal_conf);
        dimension = internal_conf->get_data().size();
        reduced_dimension = internal_conf->get_data().size() - coords_to_remove.size();

        //compute the coordinates map for coord to remove:
        for(int i =0; i < dimension;i++){
            if(std::find(coords_to_remove.begin(),coords_to_remove.end(),i) == coords_to_remove.end())
                coordinates_map.push_back(i);
        }

        delete internal_conf;
    }


    template<class Physical_System>
    std::pair<double,Gaussian_Move_Stats> generate_conformation(Conformation* const startingConf, Conformation* const newConformation,Move_Params& move_params,Physical_System* physical_system){

        std::normal_distribution<> gaussian(0,move_params.sigma);

        for(int i = 0; i < reduced_dimension;i++){
            int k = coordinates_map[i];
            newConformation->get_data()[k] = startingConf->get_data()[k] + gaussian(rng);
        }

        physical_system->compute_energy(newConformation);

        Move_Stats stats;
        double proba = get_move_probability(startingConf,newConformation,move_params,physical_system);
        return {proba,stats};
    }

    double get_move_probability(Conformation* const start, Conformation* const end,Move_Params& move_params, auto* physical_system){

        double distance = 0;
        for(int i = 0; i < start->get_data().size(); i++){
            distance += (start->get_data()[i] - end->get_data()[i])*(start->get_data()[i] - end->get_data()[i]);
        }
        distance = std::sqrt(distance);
        return exp(-distance*distance/2/move_params.sigma/move_params.sigma)/move_params.sigma/sqrt(2*M_PI);
    }

    int dimension;
    int reduced_dimension;
    std::vector<int> coordinates_map;
    std::vector<int> coords_to_remove;
    std::mt19937 rng;
};


class Gaussian_Move_Set_Traits{
public:

    template<class Conformation>
    using Move_Set = Gaussian_Move_Set<Conformation>;
    template<class Conformation>
    using Controller = Gaussian_Move_Set_Controller<Conformation>;

};




#endif
