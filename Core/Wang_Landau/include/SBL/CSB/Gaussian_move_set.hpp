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

//#include "WL_energy_bin_partition.hpp"
//#include "WL_density_of_states_updater.hpp"



#include <SBL/CSB/WL_v3.hpp>
#include <SBL/CSB/WL_DS_MS.hpp>


/*template <class Conformation,class Move_Params>
class Move_Set_Base{
public:
    virtual double generate_conformation(Conformation* start, Conformation* end, Move_Params params) = 0;
    virtual double get_move_probability(Conformation* start, Conformation* end, Move_Params params) = 0;
};*/


/*template <class Physical_System>
class Example_Move_Set_Traits{
public:

    struct Move_Params{

    };

    typedef typename Physical_System::Conformation Conformation;

    typedef Move_Set_Base<Conformation,Move_Params> Move_Set;

    class Controller{
    public:
        Move_Params get_move_params(Conformation* x){
            Move_Params params;
            return params;
        }
    };

    struct Move_Set_Bin_Data{

    };
};*/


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

//===========================================================================================================================================================
//===========================================================================================================================================================

/*template<class Physical_System, template <typename ...> class Move_Set_Traits,
         int NumCores = 1,
         class WL_DS = T_WL_Data_Structure_MS<typename Physical_System::Conformation,
                                              typename Move_Set_Traits<typename Physical_System::Conformation>::Move_Set_DS,NumCores>>
class T_Wang_Landau_MS: public T_Wang_Landau<Physical_System,Move_Set_Traits,WL_DS,NumCores>{
public:

    //typedef T_WL_Data_Structure_Adaptative<typename Physical_System::Conformation,NumCores> WL_DS;

    typedef T_Wang_Landau<Physical_System,Move_Set_Traits,WL_DS,NumCores> Base;


    class Parameters:public Base::Parameters{
    public:
        bool use_cone = true;

        bool allow_splitting;
        int bin_splits_stopping_time = 1;
        int bin_split_check_frequency;
        double start_radius;

        int debug_display_rate = 10000000;

        double radius_decrease_rate = 0.9;
        double radius_increase_rate = 1.1;

        //!
        //! \brief min_radius role is to prevent radius from beeing too small and disapearing in numerical errors (if you reach this limit though, you can expect slow convergence)
        //!
        double min_radius = 0.000000001; //TODO implement this
        double max_radius = 0.0000001;

        double rw_down_one_bin_threshold = 0.1;
        double rw_down_threshold = 0.1;
        double rw_up_threshold = 0.1;
    };

    typedef typename Base::Physical_systems_parameters  Physical_systems_parameters;
    typedef typename Base::WL_DS_Parameters             WL_DS_Parameters;
    typedef typename Base::DS_Conformation                      DS_Conformation;

protected:
    typedef typename Base::Restoration_Point Restoration_Point;

public:

    T_Wang_Landau_MS(Parameters parameters,const Physical_systems_parameters& phy_sys_params,const WL_DS_Parameters& ds_params):
        Base(std::make_shared<Parameters>(parameters),std::make_shared<Restoration_Point>(),phy_sys_params,ds_params),
        mParams(std::static_pointer_cast<Parameters>(Base::mParams)),
        restoration_pt(std::static_pointer_cast<Restoration_Point>(Base::restoration_pt))
    {
        Bin_properties_Adaptative::rw_default_radius = 1;//mParams->start_radius;
        //move_params.radius = mParams->start_radius;
        //restoration_pt->move_params = move_params;
    }

    void set_move_params(DS_Conformation& conf){

        //first set radius
        conf.pt->current_move_params.radius = mParams->start_radius;

        int index = conf.bin_index;
        conf.pt->current_move_params.current_bin = Base::WL_ds.bin_ranges[index];
        //std::cout << "index " << index << " bin ["  << Base::WL_ds.bin_ranges[index].first << "," <<Base::WL_ds.bin_ranges[index].second << "]" <<std::endl;
        //std::cout << "energy" << conf.energy << std::endl;

        double min_density = Base::WL_ds.bin_properties[0].density;
        for(int i = 0 ; i < Base::WL_ds.bin_properties.size();i++){
            if(min_density > Base::WL_ds.bin_properties[i].density)
                min_density = Base::WL_ds.bin_properties[i].density;
        }

        conf.pt->current_move_params.current_bin_density = exp(Base::WL_ds.bin_properties[index].density - min_density);
        double maxDensity = 1000000000000000000000000000.;//workaround....
        if(std::isinf(conf.pt->current_move_params.current_bin_density) || conf.pt->current_move_params.current_bin_density > maxDensity)
            conf.pt->current_move_params.current_bin_density = maxDensity;//workaround

        conf.pt->current_move_params.use_cone = Base::WL_ds.bin_properties[index].use_cone;
        if(conf.pt->current_move_params.use_cone){
            //std::cout << "using cone"<<std::endl;
            conf.pt->current_move_params.cone_distribution = Base::WL_ds.bin_properties[index].cone_distribution;
        }

        //TODO check index size
        if(index < Base::WL_ds.bin_ranges.size() - 1){
            conf.pt->current_move_params.bin_up = Base::WL_ds.bin_ranges[index+1];
            conf.pt->current_move_params.up = true;
            conf.pt->current_move_params.up_bin_density = exp(Base::WL_ds.bin_properties[index+1].density - min_density);
            if(std::isinf(conf.pt->current_move_params.up_bin_density) || conf.pt->current_move_params.up_bin_density > maxDensity)
                conf.pt->current_move_params.up_bin_density = maxDensity;//workaround
        }
        else{
            conf.pt->current_move_params.up = false;
        }
        if(index > 0){
            conf.pt->current_move_params.bin_down = Base::WL_ds.bin_ranges[index-1];
            conf.pt->current_move_params.down = true;
            conf.pt->current_move_params.down_bin_density = exp(Base::WL_ds.bin_properties[index-1].density - min_density);
            if(std::isinf(conf.pt->current_move_params.down_bin_density) || conf.pt->current_move_params.down_bin_density > maxDensity)
                conf.pt->current_move_params.down_bin_density = maxDensity;//workaround
        }
        else{
            conf.pt->current_move_params.down = false;
        }
    }

    virtual std::tuple<double, bool, bool>  sample_next_point(int i,bool slow_check){

        //first if we are searching for best cone, gather statistics before generating the point. This slow down the algorithm but speed up the search for the right cone
        int index = Base::current_ds_conformations[i].bin_index;
        if(Base::WL_ds.bin_properties[index].search_best_cone){

            set_move_params(Base::current_ds_conformations[i]);

            for(int j = 0; j < Base::WL_ds.bin_properties[index].cone_distribution_search.size(); j++){

                //replace the distribution with search distribution
                Base::current_ds_conformations[i].pt->current_move_params.cone_distribution = Base::WL_ds.bin_properties[index].cone_distribution_search[j];

                //then generate a new point and gather statistics. Thius new point is ignored by WL.
                std::tuple<double, bool, bool> res_ = Base::sample_next_point(i,slow_check);
                if(std::get<1>(res_) && std::get<2>(res_)){

                    Base::WL_ds.bin_properties[index].cones_trials_number[j]++;
                    if(Base::next_ds_conformations[i].pt->current_move_params.interval_up)
                        Base::WL_ds.bin_properties[index].cones_trials_sucess_up[j]++;
                    if(Base::next_ds_conformations[i].pt->current_move_params.interval_down)
                        Base::WL_ds.bin_properties[index].cones_trials_sucess_down[j]++;
                }
            }
        }


        set_move_params(Base::current_ds_conformations[i]);

        //generate new point
        std::tuple<double, bool, bool> res = Base::sample_next_point(i,slow_check);

        //if point is in boundary:
        if(std::get<1>(res) && std::get<2>(res)){

            //set radius to newlygenerated point, might not be needed
            double correction = 1;//if enery is not in range, it means a new bin. We can't compute metrpolis correction here. TODO FIX THiS
            if(Base::WL_ds.is_energy_in_range(Base::next_ds_conformations[i])){

                set_move_params(Base::next_ds_conformations[i]);

                //computing metropolis correction
                Base::physical_systems[i]->get_move_set().compute_metropolis_correction(Base::current_ds_conformations[i].pt,Base::next_ds_conformations[i].pt);
                correction = Base::next_ds_conformations[i].pt->metropolis_correction;
            }

            Base::next_ds_conformations[i].pt->parent_move_params.radius = Base::current_ds_conformations[i].pt->current_move_params.radius;

            std::get<0>(res) = correction;
        }

        return res;

    }

    virtual bool update_adaptivity_parameters(){

        // xfc remove constant + clarify the notion of state
        if(Base::num_steps%mParams->debug_display_rate ==0 ){
            Base::WL_ds.display_state();
        }

        return false;
        //return index_invalidated;
    }

private:

    std::shared_ptr<Parameters> mParams;
    std::shared_ptr<Restoration_Point> restoration_pt;

    //typename Physical_System::Move_Set::Move_params move_params;

};*/

#endif
