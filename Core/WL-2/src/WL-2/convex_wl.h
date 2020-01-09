#ifndef CONVEX_WL_H
#define CONVEX_WL_H

#include <SBL/CSB/WL_v2.hpp>
#include "wl_ds_convex.h"


template<class Physical_System,
         int NumCores = 1>
class T_Wang_Landau_2_Adaptative_Convex: public T_Wang_Landau_2<Physical_System,T_WL_Data_Structure_Convex<typename Physical_System::Conformation,NumCores>,NumCores>{
public:

    typedef T_WL_Data_Structure_Convex<typename Physical_System::Conformation,NumCores> WL_DS;

    typedef T_Wang_Landau_2<Physical_System,WL_DS,NumCores> Base;


    class Initial_Parameters:public Base::Initial_Parameters{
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

    typedef typename Base::Physical_systems_initial_parameters  Physical_systems_initial_parameters;
    typedef typename Base::WL_DS_Initial_Parameters             WL_DS_Initial_Parameters;
    typedef typename Base::DS_Conformation                      DS_Conformation;

protected:
    typedef typename Base::Restoration_Point Restoration_Point;

public:

    T_Wang_Landau_2_Adaptative_Convex(Initial_Parameters parameters,const Physical_systems_initial_parameters& phy_sys_params,const WL_DS_Initial_Parameters& ds_params):
        Base(std::make_shared<Initial_Parameters>(parameters),std::make_shared<Restoration_Point>(),phy_sys_params,ds_params),
        mParams(std::static_pointer_cast<Initial_Parameters>(Base::mParams)),
        restoration_pt(std::static_pointer_cast<Restoration_Point>(Base::restoration_pt))
    {
        Bin_properties_Adaptative::rw_default_radius = 1;//mParams->start_radius;
        //move_params.radius = mParams->start_radius;
        //restoration_pt->move_params = move_params;
    }

    //thanks stack overflow
    double myErfInv2(double x){
        double tt1, tt2, lnx, sgn;
        sgn = (x < 0) ? -1.0f : 1.0f;

        x = (1 - x)*(1 + x);        // x = 1 - x*x;
        lnx = logf(x);

        tt1 = 2/(M_PI*0.147) + 0.5f * lnx;
        tt2 = 1/(0.147) * lnx;

        return(sgn*sqrtf(-tt1 + sqrtf(tt1*tt1 - tt2)));
    }

    double get_radius_from_grad(int i,double grad){
        std::pair<double,double> bin = Base::WL_ds.bin_ranges[i];

        double a = 0;
        double b = (bin.second - bin.first)/grad;

        //double x = Base::current_ds_conformations[i].energy;

        double dist_to_mean = b/2;
        //double prob = erf(dist_to_mean/radius/sqrt(2.));
        //erfinv(0.5) = dist_to_mean/rqdius/sqrt(2.);
        return dist_to_mean/myErfInv2(0.5) / sqrt(2.);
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
                Base::generators[i]->get_move_set().compute_metropolis_correction(Base::current_ds_conformations[i].pt,Base::next_ds_conformations[i].pt);
                correction = Base::next_ds_conformations[i].pt->metropolis_correction;
            }

            Base::next_ds_conformations[i].pt->parent_move_params.radius = Base::current_ds_conformations[i].pt->current_move_params.radius;

            std::get<0>(res) = correction;
        }

        //now compute the addition corrections, special for convexes!! ! !! !
        for(int j = 0; j < Base::next_ds_conformations[i].pt->current_move_params.trials.size(); j++){
            double energy = std::get<0>(Base::next_ds_conformations[i].pt->current_move_params.trials[j]);
            int index_additional = Base::WL_ds.get_bin_index_from_energy(energy);
            std::get<3>(Base::next_ds_conformations[i].pt->current_move_params.trials[j]) = index_additional;
            if(Base::WL_ds.is_bin_index_valid(index_additional)){
                bool use_cone = Base::WL_ds.bin_properties[index_additional].use_cone;
                double angle = 0;
                double proportion = 0;
                if(use_cone){
                    angle = Base::WL_ds.bin_properties[index_additional].cone_distribution.get_angle();
                    proportion = Base::WL_ds.bin_properties[index_additional].cone_distribution.get_cone_proportion();
                }
                Base::generators[i]->get_move_set().compute_additional_metropolis_correction(Base::next_ds_conformations[i].pt,
                                                                                             Base::next_ds_conformations[i].pt->current_move_params.trials[j],
                                                                                             use_cone,angle,proportion);
                double correction = std::get<1>(Base::next_ds_conformations[i].pt->current_move_params.trials[j]);
                bool accepted = Base::metropolis_hastings(index,index_additional,correction,i);
                std::get<4>(Base::next_ds_conformations[i].pt->current_move_params.trials[j]) = accepted;
            }
        }

        return res;

    }

    //!
    //! \brief getStatisticThreshold: assume you have X1,...,Xn bernoulli IID variables of parameter p.
    //! You have acess to a realisation Y = (X1+...+Xn)/n and n, and you want to estimate if p < targetThreshold,
    //! y is this an estimation of p, and the more sample you get, the closer to p it is. What this function compute is a
    //! newThresold such that for all p > newThresold, P[Y < targetThreshold] < epsilon,
    //! ie the probability of getting the test wrong is less than epsilon.
    //! \param numSamples
    //! \param targetThreshold
    //! \param epsilon
    //! \return
    //!
    double getStatisticThreshold(int numSamples,double targetThreshold,double epsilon = 0.000001){
        //double N = half_hist[2 * bin] +half_hist[2 * bin +1 ];
        //double epsilon = 0.000001;
        return targetThreshold - sqrt(-log(epsilon)/(2 * numSamples));
    }

    virtual bool update_adaptivity_parameters(){

        // xfc remove constant + clarify the notion of state
        if(Base::num_steps%mParams->debug_display_rate ==0 ){
            Base::WL_ds.display_state();
        }

        //return false;

        bool event = false;
        bool index_invalidated = true;
        if(Base::num_steps % mParams->bin_split_check_frequency == 0 && Base::WL_ds.gamma_index < mParams->bin_splits_stopping_time){

            if(mParams->use_cone){

                bool splitted = false;
                for(int i = 0; i < Base::WL_ds.bin_properties.size(); i++){


                    //no cone is used yet
                    if(!Base::WL_ds.bin_properties[i].use_cone){

                        double num_interval_down = (double)Base::WL_ds.bin_properties[i].num_interval_down / (double)Base::WL_ds.bin_properties[i].tot_stats;
                        double num_interval_up = (double)Base::WL_ds.bin_properties[i].num_interval_up / (double)Base::WL_ds.bin_properties[i].tot_stats;
                        double threshold = 0.05;

                        if(Base::WL_ds.bin_properties[i].tot_stats > 1000){
                            if((num_interval_down < threshold && i > 0) ){// && i >0 && i < Base::WL_ds.bin_properties.size()-1){
                                //if(i > 0){

                                std::cout << "start search for cone in bin "<< i <<  " i down "<<  num_interval_down << " i up " << num_interval_up << std::endl;

                                Base::WL_ds.bin_properties[i].use_cone = true;
                                Base::WL_ds.bin_properties[i].search_best_cone = true;

                                //even when searching for the proper cone, this cone is used
                                double angle = 0;
                                angle = M_PI/4.;//M_PI*3/8; //magic number here, TODO remove
                                std::cout << "angle created " << angle << std::endl;
                                unsigned int dim = Base::generators[0]->get_dimension();
                                Base::WL_ds.bin_properties[i].cone_distribution = Cone_Distribution<double*>(angle,dim);

                                //create search cones
                                double min_angle = 0.3;
                                double max_angle = 0.8 * M_PI/2.;//TODO: 0.8 should be a param...

                                for(int j = 0 ; j < Base::WL_ds.bin_properties[i].cone_distribution_search.size();j++){
                                    double angle = min_angle + (max_angle-min_angle)/(Base::WL_ds.bin_properties[i].cone_distribution_search.size() - 1.) * j;
                                    Base::WL_ds.bin_properties[i].cone_distribution_search[j] = Cone_Distribution<double*>(angle,dim);
                                    Base::WL_ds.bin_properties[i].cones_trials_number[j] = 0;
                                    Base::WL_ds.bin_properties[i].cones_trials_sucess_up[j] = 0;
                                    Base::WL_ds.bin_properties[i].cones_trials_sucess_down[j] = 0;
                                }

                                //std::cout << "BBBB" << std::endl;
                                //TODO change this so that we keep histo... or maybe reset histo for everyone?
                                Base::WL_ds.bin_properties[i].tot_stats = 0;
                                Base::WL_ds.bin_properties[i].num_intervals = 0;
                                Base::WL_ds.bin_properties[i].num_interval_up = 0;
                                Base::WL_ds.bin_properties[i].num_interval_down = 0;
                            }
                        }

                    }

                    //we are searching for the best cone
                    if(Base::WL_ds.bin_properties[i].use_cone && Base::WL_ds.bin_properties[i].search_best_cone){

                        double proba_cone = Base::generators[0]->get_move_set().get_proba_cone();
                        double threshold = 0.8 * proba_cone / 2.;
                        bool should_split = true;

                        for(int j = 0 ; j < Base::WL_ds.bin_properties[i].cone_distribution_search.size();j++){

                            double succes_up = (double)Base::WL_ds.bin_properties[i].cones_trials_sucess_up[j] / (double)Base::WL_ds.bin_properties[i].cones_trials_number[j];
                            double succes_down = (double)Base::WL_ds.bin_properties[i].cones_trials_sucess_down[j] / (double)Base::WL_ds.bin_properties[i].cones_trials_number[j];

                            if(Base::WL_ds.bin_properties[i].cones_trials_number[j] > 100){

                                //did we find a suitable cone?
                                if( succes_down > threshold  || i == 0 ){

                                    std::cout << "suitable cone found for bin " << i << " angle: " << Base::WL_ds.bin_properties[i].cone_distribution_search[j].get_angle() <<
                                    succes_up <<  " " << succes_down << std::endl;
                                    Base::WL_ds.bin_properties[i].search_best_cone = false;
                                    Base::WL_ds.bin_properties[i].cone_distribution = Base::WL_ds.bin_properties[i].cone_distribution_search[j];
                                    should_split = false;
                                }
                                else{
                                    std::cout << "angle not suitable for cone " << i << " angle: "
                                              << Base::WL_ds.bin_properties[i].cone_distribution_search[j].get_angle() << " sucess up "
                                              << succes_up <<  " sucess down " << succes_down <<  " num trials " << Base::WL_ds.bin_properties[i].cones_trials_number[j] <<std::endl;
                                    //should_split = false;
                                }
                            }
                            else{
                                should_split = false;
                            }
                        }

                        if(should_split){
                            std::cout << "no suitable cone found, splitting if allowded " << i << "splitting allowded : " << mParams->allow_splitting << std::endl;
                        }

                        //if for every search cone, there was a suffisent number of trials AND no suitable cone was found, the bin should be splitted
                        //TODO: dichotomic search before
                        if(mParams->allow_splitting && should_split){

                            std::cout << "splitting bin " << i << std::endl;
                            Base::WL_ds.bin_properties[i].search_best_cone = false;
                            Base::WL_ds.split_bin(i);
                            if(i >0 && i < Base::WL_ds.bin_ranges.size()-1){
                                i++; // the bin was divided so the array is larger!
                            }
                            Base::WL_ds.reset_histogram();
                            index_invalidated = true;
                        }

                    }

                    if( mParams->allow_splitting &&
                        ((Base::WL_ds.bin_properties[i].use_cone && !Base::WL_ds.bin_properties[i].search_best_cone)  || !mParams->use_cone)){

                        double tot_down = Base::WL_ds.bin_properties[i].accepted_down + Base::WL_ds.bin_properties[i].rejected_down;
                        double sucess_down = Base::WL_ds.bin_properties[i].accepted_down / tot_down;

                        double tot_up = Base::WL_ds.bin_properties[i].accepted_up + Base::WL_ds.bin_properties[i].rejected_up;
                        double sucess_up = Base::WL_ds.bin_properties[i].accepted_down / tot_up;

                        if((tot_down > 1000 && sucess_down < 0.01) || (tot_up > 1000 && sucess_up < 0.01)){

                            std::cout<< "sucess rate is too low, splitting bin " << i << " sucess up " << sucess_up << " " << tot_up <<
                                        " sucess down " << sucess_down << " " << tot_down << std::endl;
                            Base::WL_ds.split_bin(i);
                            if(i >0 && i < Base::WL_ds.bin_ranges.size()-1){
                                i++; // the bin was divided so the array is larger!
                            }
                            Base::WL_ds.reset_histogram();
                            index_invalidated = true;
                        }
                    }
                }
            }
        }
        return index_invalidated;
    }



private:

    std::shared_ptr<Initial_Parameters> mParams;
    std::shared_ptr<Restoration_Point> restoration_pt;

    //typename Physical_System::Move_Set::Move_params move_params;

};


#endif // CONVEX_WL_H
