#ifndef GAUSSIAN_MOVE_SET
#define GAUSSIAN_MOVE_SET

#include <iostream>
#include <map>
#include <random>
#include <vector>

namespace SBL
{

namespace GT
{

//!
//! \brief Gaussian Move params
//! 
struct Gaussian_Move_Params{

    double sigma = 1;
};

//!
//! \brief Gaussian Move Set stats
//! 
struct Gaussian_Move_Stats{

    bool move_set_used = false;
};


//========================================================================================================================================================
//========================================================================================================================================================
//========================================================================================================================================================
//========================================================================================================================================================

//!
//! \brief Gaussian Move Set controller
//! 
template <class Conformation>
class T_Gaussian_Move_Set_Controller{
public:

    struct Parameters{
        double sigma = 1;
    };

    class Move_Set_Controller_Data{
    public:

    };

    T_Gaussian_Move_Set_Controller() = default;

    T_Gaussian_Move_Set_Controller(Parameters params):controller_params(params){}

    void update_info(const auto& newpt,const auto& oldpt,
                     const bool& accepted,const bool& boundary_check, Gaussian_Move_Stats& move_stats,
                     auto& data_interface){
    }

    void reset_bin_info(Move_Set_Controller_Data& move_set_data){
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
//! \brief Gaussian Move Set
//! 
template <class Conformation>
class T_Gaussian_Move_Set{
public:
    typedef std::vector<double> Data_Type;
    typedef double Float_Type;

    typedef Gaussian_Move_Params Move_Params;
    typedef Gaussian_Move_Stats Move_Stats;

    struct Parameters{
        std::vector<int> coords_to_remove;
    };

public:

    T_Gaussian_Move_Set() = default;

    T_Gaussian_Move_Set(auto* physical_system,Parameters params):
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


//!
//! \brief Gaussian Move Set, simplest move set provided. Propose a move sampled from a normal distribution centered on the starting point.
//! 
class Gaussian_Move_Set_Traits{
public:

    template<class Conformation>
    using Move_Set = T_Gaussian_Move_Set<Conformation>;

    template<class Conformation>
    using Controller = T_Gaussian_Move_Set_Controller<Conformation>;

};


}//end namespace GT

}//end namespace SBL

#endif
