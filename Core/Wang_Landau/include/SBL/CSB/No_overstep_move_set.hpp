#ifndef NO_OVERSTEP_MOVE_SET
#define NO_OVERSTEP_MOVE_SET

#include <algorithm>

//#include <SBL/CSB/WL_MS.hpp>
#include <SBL/CSB/Cone_distribution.hpp>
#include <SBL/CSB/No_overstep_1D.hpp>

struct No_Overstep_Move_Params{


    std::pair<double,double> current_bin;
    double current_bin_density;

    bool up;
    std::pair<double,double> bin_up;
    double up_bin_density;

    bool down;
    std::pair<double,double> bin_down;
    double down_bin_density;
};


struct No_Overstep_Move_Stats{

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
class No_Overstep_Move_Set_Controller{
public:

    struct Parameters{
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


        uint64_t num_interval_down = 0;
        uint64_t num_interval_up = 0;


        //energy average inside the bin, used for improving accuracy of integral computation,
        //see Obviating the bin width effect of the 1/talgorithm formultidimensional numerical integration
        double energy_average = 0;
        double energy_average_num_pts = 0;

        double metropolis_correction = 0;

        uint64_t num_accepted = 0;

    };

    No_Overstep_Move_Set_Controller() = default;

    No_Overstep_Move_Set_Controller(Parameters params):controller_params(params){}

    void update_info(const auto& newpt,const auto& oldpt,
                     const bool& accepted,const bool& boundary_check, No_Overstep_Move_Stats& move_stats,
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

    }


    //helper functions
public:

    No_Overstep_Move_Params get_move_params(auto& x,auto& data_interface){

        No_Overstep_Move_Params params;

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
    }

    std::vector<int> update_parameters(auto& WL_DS_Interface){
        std::vector<int> empty_vec;
        return empty_vec;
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
class No_Overstep_Move_Set{
public:

    //typedef typename Physical_Conformation::Data_Type Data_Type;
    //typedef typename Physical_Conformation::Float_Type Float_Type;
    typedef std::vector<double> Data_Type;
    typedef double Float_Type;

    typedef No_Overstep_Move_Params Move_Params;
    typedef No_Overstep_Move_Stats Move_Stats;

    struct Parameters{
        std::vector<int> coords_to_remove;
    };

public:

    No_Overstep_Move_Set() = default;

    No_Overstep_Move_Set(auto* physical_system,Parameters params):
    coords_to_remove(params.coords_to_remove),
      rng(std::random_device{}())
    {
        internal_conf = new Conformation();
        physical_system->get_starting_sample(internal_conf);
        direction.resize(internal_conf->get_data().size());
        dimension = internal_conf->get_data().size();
        reduced_dimension = internal_conf->get_data().size() - coords_to_remove.size();
        reduced_direction.resize(reduced_dimension);
        no_overstep = No_Overstep<Float_Type,Conformation>(dimension,physical_system);

        //compute the coordinates map for coord to remove:
        for(int i =0; i < dimension;i++){
            if(std::find(coords_to_remove.begin(),coords_to_remove.end(),i) == coords_to_remove.end())
                coordinates_map.push_back(i);
        }
    }


    template<class Physical_System>
    std::pair<double,No_Overstep_Move_Stats> generate_conformation(Conformation* const startingConf, Conformation* const newConformation,Move_Params& move_params,Physical_System* physical_system){

        generate_direction_sphere();

        std::pair<double,No_Overstep_Move_Stats> res_no_overstep = no_overstep.template generate_conformation<Move_Params,Move_Stats,Physical_System,std::mt19937>
                (startingConf,newConformation,direction,move_params,physical_system,rng);
        No_Overstep_Move_Stats move_stats = res_no_overstep.second;
        move_stats.move_set_used = true;


        double dist_move = 0;
        for(int i = 0; i < startingConf->get_data().size(); i++){
            dist_move += (startingConf->get_data()[i] - newConformation->get_data()[i])*(startingConf->get_data()[i] - newConformation->get_data()[i]);
        }
        //This way, the '1D' proba of the move from the No overstep class to avoid recomputing Taylor expension.
        proba_last_move = get_proba_of_direction(startingConf,move_params)*res_no_overstep.first/std::pow(std::abs(dist_move),reduced_dimension-1);

        return {proba_last_move,move_stats};
    }

    double get_move_probability(Conformation* const start, Conformation* const end,Move_Params& move_params, auto* physical_system){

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

    //this is not renormalized by the area of the sphere
    double get_proba_of_direction(Conformation* const conf, Move_Params& move_params){

        double vol_sphere = get_sphere_area(1,reduced_dimension);
        return 2 / vol_sphere; //return 2 because dir or -dir gives the same results
    }




public:
    double proba_last_move = 0;
    double dist_last_move = 0;


    Conformation* internal_conf;
    std::vector<Float_Type> internal_pos;

    std::vector<Float_Type> direction;
    std::vector<double> reduced_direction;

    bool adaptative = false;

    std::vector<int> coords_to_remove;

private:
    unsigned int dimension = 0;
    unsigned int reduced_dimension = 0;
    std::vector<int> coordinates_map;
    std::mt19937 rng;    // random-number engine used (Mersenne-Twister in this case)

    No_Overstep<Float_Type,Conformation> no_overstep;

};


class No_Overstep_Move_Set_Traits{
public:

    template<class Conformation>
    using Move_Set = No_Overstep_Move_Set<Conformation>;

    template<class Conformation>
    using Controller = No_Overstep_Move_Set_Controller<Conformation>;

};



#endif
