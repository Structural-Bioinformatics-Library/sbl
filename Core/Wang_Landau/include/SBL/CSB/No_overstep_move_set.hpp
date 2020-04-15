#ifndef NO_OVERSTEP_MOVE_SET
#define NO_OVERSTEP_MOVE_SET

#include <algorithm>

//#include <SBL/CSB/WL_MS.hpp>
#include <SBL/CSB/Cone_distribution.hpp>
#include <SBL/CSB/No_overstep_1D.hpp>

namespace SBL
{

namespace GT
{


//!
//! \brief No overstep move set params.
//! 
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

//!
//! \brief No overstep move set stats.
//! 
struct No_Overstep_Move_Stats{

    bool move_set_used = false;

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


//========================================================================================================================================================
//========================================================================================================================================================
//========================================================================================================================================================
//========================================================================================================================================================

//!
//! \brief No overstep move set controller.
//! 
template <class Conformation>
class T_No_Overstep_Move_Set_Controller{
public:

    struct Parameters{
    };

    class Move_Set_Controller_Data{
    public:

    };

    T_No_Overstep_Move_Set_Controller() = default;

    T_No_Overstep_Move_Set_Controller(Parameters params):controller_params(params){}

    void update_info(const auto& newpt,const auto& oldpt,
                     const bool& accepted,const bool& boundary_check, No_Overstep_Move_Stats& move_stats,
                     auto& data_interface){

    }

    void reset_bin_info(Move_Set_Controller_Data& move_set_data){
    }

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

//!
//! \brief No overstep move set.
//! 
template <class Conformation>
class T_No_Overstep_Move_Set{
public:

    typedef std::vector<double> Data_Type;
    typedef double Float_Type;

    typedef No_Overstep_Move_Params Move_Params;
    typedef No_Overstep_Move_Stats Move_Stats;

    struct Parameters{
        std::vector<int> coords_to_remove;
    };

public:

    T_No_Overstep_Move_Set() = default;

    T_No_Overstep_Move_Set(auto* physical_system,Parameters params):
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

//!
//! \brief No overstep move set traits: a move set that aims to sample neighbourings energy strata. See paper for details.
//! 
class No_Overstep_Move_Set_Traits{
public:

    template<class Conformation>
    using Move_Set = T_No_Overstep_Move_Set<Conformation>;

    template<class Conformation>
    using Controller = T_No_Overstep_Move_Set_Controller<Conformation>;

};


}//end namespace GT

}//end namespace SBL

#endif
