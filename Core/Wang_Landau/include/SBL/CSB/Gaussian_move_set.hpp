#ifndef WL_MS
#define WL_MS

#include <iostream>
#include <map>
#include <random>
#include <vector>
#include <array>
#include <list>
#include <chrono>
#include <cstdint>




#include <SBL/CSB/WL_v3.hpp>
#include <SBL/CSB/WL_DS_MS.hpp>

// Gaussian width
struct Gaussian_Move_Params{
    double sigma = 1;
};


template <class Conformation>
class Gaussian_Move_Set{//: public Move_Set_Base<Conformation,Gaussian_Move_Params>{
public:
    typedef Gaussian_Move_Params Move_Params;

    struct Move_Stats{
        double move_probability;
    };

    Gaussian_Move_Set():rng(std::random_device{}()){}

    Move_Stats generate_conformation(Conformation* start, Conformation* end, Move_Params params){
        std::normal_distribution<> gaussian(0,params.sigma);

        for(int i = 0; i < start->get_data().size();i++){
            end->get_data()[i] = start->get_data()[i] + gaussian(rng);
        }

        end->compute_energy();

        Move_Stats stats;
        stats.move_probability = get_move_probability(start,end,params);
        return stats;
    }

    double get_move_probability(Conformation* start, Conformation* end, Move_Params params){
        double distance = 0;
        for(int i = 0; i < start->get_data().size(); i++){
            distance += (start->get_data()[i] - end->get_data()[i])*(start->get_data()[i] - end->get_data()[i]);
        }
        distance = std::sqrt(distance);
        return exp(-distance*distance/2/params.sigma/params.sigma)/params.sigma/sqrt(2*M_PI);
    }



private:
    std::mt19937 rng;
};


class Gaussian_Controller{
public:

    struct Parameters{
        double sigma = 1;
    };

    Gaussian_Controller() = default;

    Gaussian_Controller(Parameters params):sigma(params.sigma){}

    Gaussian_Move_Params get_move_params(auto& x,auto& WL_DS_Interface){
        Gaussian_Move_Params params;
        params.sigma = sigma;
        return params;
    }

private:
    double sigma;
};


template <class Conformation>
class Gaussian_Move_Set_Traits{
public:

    typedef Gaussian_Move_Params Move_Params;
    typedef Gaussian_Move_Set<Conformation> Move_Set;
    typedef Gaussian_Controller Controller;

    class Move_Set_DS{
    public:
        struct Bin_Info{};

        void update_info(const T_DS_conformation<Conformation>& newpt,const T_DS_conformation<Conformation>& oldpt,
                         const bool& accepted,const bool& boundary_check,
                         std::vector<Bin_properties_MS<Bin_Info>>& Bin_properties, const std::vector<Bin_energy_range>& bin_ranges){

        }

        void reset_bin_info(Bin_Info& bin_info){}
    };
};


#endif
