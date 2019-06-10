#ifndef DARTING_MOVE_SET_HPP
#define DARTING_MOVE_SET_HPP

#include <algorithm>
#include <vector>

#include "Ellipse_Sampler.hpp"
#include <eigen3/Eigen/Dense>











struct Darting_Move_Params{

};


struct Darting_Move_Stats{

    bool move_set_used = false;
    double p_xy;
    double p_yx;
    //int staring_min;
    int ending_min;
};



//========================================================================================================================================================
//========================================================================================================================================================
//========================================================================================================================================================
//========================================================================================================================================================

class Darting_Move_Set_Controller{
public:

    struct Parameters{

    };

    class Move_Set_Controller_Data{
    public:

        double accepted;
        double tried;
        double out;

        double p_xy;
        double p_yx;
    };


    Darting_Move_Set_Controller() = default;

    Darting_Move_Set_Controller(Parameters params):controller_params(params){}

    Darting_Move_Params get_move_params(auto& x,auto& data_interface){

        Darting_Move_Params params;

        return params;
    }

    void update_parameters_before_move(auto& current_ds_conformation,auto& next_ds_conformation,auto& WL_DS_Interface,auto& move_set,auto* physical_system){

    }

    std::vector<int> update_parameters(auto& WL_DS_Interface){

        std::vector<int> bins_to_split;

        if(WL_DS_Interface.get_num_steps() % 10000 == 0){
            int tot = 0;
            for (int i = 0; i < WL_DS_Interface.get_number_of_bins(); i++){
                tot += WL_DS_Interface.get_ms_bin_info(i).accepted;
                std::cout << i << " tried " << WL_DS_Interface.get_ms_bin_info(i).tried << " accepted " << WL_DS_Interface.get_ms_bin_info(i).accepted
                          << " ratio " << WL_DS_Interface.get_ms_bin_info(i).accepted/WL_DS_Interface.get_ms_bin_info(i).tried
                          << " out " << WL_DS_Interface.get_ms_bin_info(i).out << std::endl;
            }
            std::cout << "total number of jumps: " << tot << std::endl;

        }

        return bins_to_split;
    }

    void update_info(const auto& newpt,const auto& oldpt,
                     const bool& accepted,const bool& boundary_check, Darting_Move_Stats& move_stats,
                     auto& data_interface){

        if(move_stats.move_set_used){
            /*if(boundary_check)
                std::cout << "new bin index " << newpt.bin_index << " old bin index " << oldpt.bin_index << "\n";
            else
                std::cout << "new bin index " << "-1" << " old bin index " << oldpt.bin_index << "\n";*/
            data_interface.get_ms_bin_info(oldpt.bin_index).tried += 1;
            if(accepted)
                data_interface.get_ms_bin_info(oldpt.bin_index).accepted += 1;
            if(!boundary_check)
                data_interface.get_ms_bin_info(oldpt.bin_index).out += 1;
            else{
                double a = 0;
            }
        }
    }

    void reset_bin_info(Move_Set_Controller_Data& move_set_data){
        move_set_data.accepted = 0;
        move_set_data.tried = 0;
        move_set_data.out = 0;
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
class Darting_Move_Set{
public:

    typedef std::vector<double> Data_Type;
    typedef double Float_Type;

    typedef Darting_Move_Params Move_Params;
    using Move_Stats = Darting_Move_Stats;

    struct Parameters{
        std::vector<std::vector<double>> minimas;
        std::vector<int> coord_to_remove;
        double threshold;
        double min_eigenvalue = 10;
    };

public:

    Darting_Move_Set() = default;

    Darting_Move_Set(auto* physical_system,Parameters params):
    coord_to_remove(params.coord_to_remove),threshold(params.threshold),rng(std::random_device{}()),min_eigenvalue(params.min_eigenvalue){
        Conformation conf;
        physical_system->get_starting_sample(&conf);
        for(int i = 0; i < params.minimas.size();i++){
            for(int j = 0; j < params.minimas[i].size(); j++){
                conf.get_data()[j] = params.minimas[i][j];
            }
            physical_system->compute_energy(&conf);
            physical_system->compute_hessian(&conf);
            Ellipse_Sampler minima(conf.get_data(),conf.get_grad(),conf.get_hessian(),
                                   coord_to_remove,0,min_eigenvalue);//conf.get_energy());
            minimas.push_back(minima);
            minimas_E.push_back(conf.get_energy());
            //std::cout << " minima " << i << " energy " << conf.get_energy() << std::endl;
        }
    }


    std::pair<double,Darting_Move_Stats> generate_conformation(Conformation* const startingConf, Conformation* const newConformation,Move_Params& move_params, auto* physical_system){

        //return move_stats;
        std::uniform_int_distribution<int> minima_distrib(0,minimas.size() - 1);
        int min_index = minima_distrib(rng);
        //std::cout << "SAMPLING " << min_index << std::endl;
        //minimas[min_index].sample_point(newConformation->get_data(),threshold,rng);
        double e = get_min_level(startingConf);
        //e = e * 0.95 ;
        //e = startingConf->get_energy() - minimas_E[0];
        double a = std::max(e-1,0.);
        double b = std::min(e+1,threshold);
        std::uniform_real_distribution<double> distrib2(a,b);
        double newe = distrib2(rng);
        /*double sigma = 0.1;
        std::normal_distribution<double> nd{e,sigma};

        double newe = nd(rng);
        while(newe < 0){
            newe = nd(rng);
            //std::cout << te << " ";
        }*/
        //e = 200;
        minimas[min_index].sample_point_in_energy_level(newConformation->get_data(),newe,rng);
        //std::cout << "olde " << e << " e " << newe << " true lavel " << minimas[min_index].get_energy_level(newConformation->get_data()) << " -- ";
        physical_system->compute_energy(newConformation);
        double proba = get_move_probability(startingConf,newConformation,move_params,physical_system);
        double proba_return = get_move_probability(newConformation,startingConf,move_params,physical_system);

        /*if(min_index == 1){

            std::cout << " P "<< proba << " " << proba_return << " " << newConformation->get_energy() << std::endl;
            std::cout << "start " << minimas[0].get_energy_level(startingConf->get_data()) <<
                         " end " <<  minimas[1].get_energy_level(newConformation->get_data()) <<
                         " e " << e << " " << get_closest_min(startingConf).first <<  std::endl;
        }*/

        /*if(get_min_level(newConformation) > threshold){
            double aa = get_min_level(newConformation);
            std::cout << "BUG " << aa << std::endl;
        }*/
        /*std::cout << "minima number " << min_index << " p_xy " << proba << " p_yx " << proba_return << " ratio " << proba_return/proba;
        std::cout << " energy " << newConformation->get_energy() <<
                     " expected energy " << minimas_E[min_index] + minimas[min_index].get_energy_level(newConformation->get_data()) <<
                     " old energy " << startingConf->get_energy() <<"\n";*/
        //std::cout << "A";
        //std::cout << "END SAMPLING " << std::endl;
        Move_Stats move_stats;
                 return {proba,move_stats};
        //double proba = 1./(double) minimas.size() * minimas[min_index].get_proba_move(startingConf->get_data(),newConformation->get_data(),threshold);
        //TODO: handle overlap?
    }

    double get_move_probability(Conformation* const start, Conformation* const end,Move_Params params, auto* physical_system){

        //std::pair<int,double> m0 = get_min_level(start);
        //std::pair<int,double> m1 = get_min_level(end);

        //int i0 = m0.first;
        //int i1 = m1.first;
        double e0 = get_min_level(start);
        double a = std::max(e0-1,0.);
        double b = std::min(e0+1,threshold);
        //e0 = e0 * 0.95;
        //double e0 = start->get_energy() - minimas_E[0];
        //double e1 = m1.second;

        double proba = 0;
        for(int i = 0; i < minimas.size(); i++){
            double e = minimas[i].get_energy_level(end->get_data());
            //std::cout << e << " ";
            if(a < e && e < b){
                //proba += minimas[i].get_vol_ellispoide(e)/(2*e0);
                proba += 1./minimas[i].get_area_energy_level(e)/(b-a);
                //double sigma = 0.1;
                //proba +=proba_truncated_normal(e0,sigma,e,0) * std::sqrt(e) * 2 / minimas[i].get_area_energy_level(e);
                //proba += 1. / minimas[i].get_area_energy_level(e);
            }
        }
        /*if(proba == 0){
            std::cout << " min energy level " << get_min_level(end);
            for(int i = 0; i < minimas.size(); i++){
                double e = minimas[i].get_energy_level(end->get_data());
                std::cout << "min " << i << " e " << minimas[i].get_energy_level(end->get_data()) << " e0 " << e0 << std::endl;
            }
            std::cout<< "BUG" << std::endl;
        }*/
        //proba *= std::exp(100);

        /*double proba = 0;
        for(int i = 0; i < minimas.size(); i++){
            proba += minimas[i].get_proba_move(start->get_data(),end->get_data(),threshold);
        }
        proba = proba / (double) minimas.size();*/
        //std::cout << proba << " " ;
        //return std::exp(100);
        return proba;//*std::exp(100);
    }

    std::pair<int,double> get_closest_min(Conformation* const conf){
        double min_E = minimas[0].get_energy_level(conf->get_data());
        int index = 0;
        for(int i = 1; i < minimas.size(); i++){
            double E = minimas[i].get_energy_level(conf->get_data());
            if(E < min_E){
                min_E = E;
                index = i;
            }
        }
        //std::cout min_E
        return {index,min_E};
    }

    double get_min_level(Conformation* const conf){
        double min_E = minimas[0].get_energy_level(conf->get_data());
        for(int i = 1; i < minimas.size(); i++){
            double E = minimas[i].get_energy_level(conf->get_data());
            if(E < min_E)
                min_E = E;
        }
        //std::cout min_E
        return min_E;
    }

public:

    /*double get_dist(std::vector<double>& a,std::vector<double>& b){
        double d = 0;
        for(int i = 0; i < a.size(); i++){
            d += (a[i] - b[i])*(a[i] - b[i]);
        }
        return std::sqrt(d);
    }

    int get_closest_minima(std::vector<double>& point){

        //double min_dist = params.minima_list;
        int min_index = 0;
        for(int i = 0; i < params.minima_list.size(); i++){

        }
    }*/

    std::mt19937 rng;    // random-number engine used (Mersenne-Twister in this case)

public:
    //Parameters params;
    std::vector<Ellipse_Sampler> minimas;
    std::vector<double> minimas_E;
    std::vector<int> coord_to_remove;
    double threshold;
    double min_eigenvalue;
};


//template <class Conformation>
class Darting_Move_Set_Traits{
public:

    template<class Conformation>
    using Move_Set = Darting_Move_Set<Conformation>;

    template<class Conformation>
    using Controller = Darting_Move_Set_Controller;
};

#endif
