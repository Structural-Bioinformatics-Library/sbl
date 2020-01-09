#ifndef WL_DS_CONVEX_H
#define WL_DS_CONVEX_H

#include <SBL/CSB/WL_DS.hpp>

template<class Physical_System,   int NumCores>
class T_Wang_Landau_2_Adaptative_Convex;

template <class Conformation, int num_generators = 1>
class T_WL_Data_Structure_Convex : public T_WL_Data_Structure_Default<Conformation,Bin_properties_Adaptative,num_generators>{
public:

    //not perfect but well
    template<class Physical_System,
             int NumCores>
    friend class T_Wang_Landau_2_Adaptative_Convex;

    typedef T_WL_Data_Structure_Convex<Conformation,num_generators> Self;
    typedef T_WL_Data_Structure_Default<Conformation,Bin_properties_Adaptative,num_generators> Base;

    typedef typename Base::DS_conformation DS_conformation;
    typedef typename Base::Bin_index Bin_index;

    //typedef typename Base::Initial_Parameters Initial_Parameters;

    class Initial_Parameters{
    public:
        std::function<double(double)> integration_function = [](double x){return x;};
        typename Base::Initial_Parameters base_ds_params;

        typedef typename Base::Initial_Parameters::Flat_Histogram_Policy Flat_Histogram_Policy;
        typedef typename Base::Initial_Parameters::One_Over_t_Policy One_Over_t_Policy;
    };

    typedef typename Base::DS_snapshot DS_snapshot;
    typedef typename Base::Snapshot_ptr  Snapshot_ptr;

    T_WL_Data_Structure_Convex(){}

    T_WL_Data_Structure_Convex(Initial_Parameters parameters):
        mParams_adaptive(parameters),
        Base(parameters.base_ds_params)
    {
    }



    void update_histogram(const DS_conformation& newpt,const DS_conformation& oldpt,const bool& accepted,const bool& boundary_check){
        Base::update_histogram(newpt,oldpt,accepted,boundary_check);

        //take extra trials into account
        for(int i = 0; i < newpt.pt->current_move_params.trials.size(); i++){
            //std::cout << newpt.pt->current_move_params.trials.size() << " ";
            auto trial = newpt.pt->current_move_params.trials[i];
            bool accepted = std::get<4>(trial);
            int index = std::get<3>(trial);
            if(Base::is_bin_index_valid(index)){
                if(accepted){
                    Base::update_densities(index);
                    Base::bin_properties[index].histo++;
                }
                else{
                    Base::update_densities(oldpt.bin_index);
                    Base::bin_properties[oldpt.bin_index].histo++;
                }
                Base::h_tot++;
            }
            //else std::cout << "ob";
        }


        if((!accepted)||(!boundary_check)){
            Base::bin_properties[oldpt.bin_index].energy_average = Base::bin_properties[oldpt.bin_index].energy_average * Base::bin_properties[oldpt.bin_index].energy_average_num_pts
                                                                    / (Base::bin_properties[oldpt.bin_index].energy_average_num_pts +1)
                                                                    + mParams_adaptive.integration_function(oldpt.energy / (Base::bin_properties[oldpt.bin_index].energy_average_num_pts + 1));
            Base::bin_properties[oldpt.bin_index].energy_average_num_pts++;
        }
        else{
            Base::bin_properties[newpt.bin_index].energy_average = Base::bin_properties[newpt.bin_index].energy_average * Base::bin_properties[newpt.bin_index].energy_average_num_pts
                                                                    / (Base::bin_properties[newpt.bin_index].energy_average_num_pts +1)
                                                                    + mParams_adaptive.integration_function(newpt.energy / (Base::bin_properties[newpt.bin_index].energy_average_num_pts + 1));
            Base::bin_properties[newpt.bin_index].energy_average_num_pts++;
        }

        if(boundary_check){


            if(newpt.pt->current_move_params.interval_down){
                Base::bin_properties[oldpt.bin_index].num_interval_down++;
            }
            if(newpt.pt->current_move_params.interval_up){
                Base::bin_properties[oldpt.bin_index].num_interval_up++;
            }

            if(!accepted){
                double a = 0;
                //std::cout << "bug";
            }
            if(newpt.pt->current_move_params.cone_down){
                Base::bin_properties[oldpt.bin_index].num_cone_down++;
                Base::bin_properties[oldpt.bin_index].cone_down_metropolis += newpt.pt->current_move_params.cone_down_metropolis;
            }

            if(accepted) Base::bin_properties[oldpt.bin_index].num_accepted++;
            if(accepted) Base::bin_properties[newpt.bin_index].tot_stats++;
            else Base::bin_properties[oldpt.bin_index].tot_stats++;

            if(newpt.bin_index > oldpt.bin_index) Base::bin_properties[oldpt.bin_index].rw_up++;
            if(newpt.bin_index == oldpt.bin_index) Base::bin_properties[oldpt.bin_index].rw_same++;
            if(newpt.bin_index < oldpt.bin_index){
                Base::bin_properties[oldpt.bin_index].metropolis_correction += newpt.pt->metropolis_correction;
                Base::bin_properties[oldpt.bin_index].rw_down++;
            }
            if(newpt.bin_index == oldpt.bin_index -1) Base::bin_properties[oldpt.bin_index].rw_one_down++;

            if(newpt.pt->current_move_params.sucess) Base::bin_properties[oldpt.bin_index].sucess++;
            else Base::bin_properties[oldpt.bin_index].failure++;

            if(newpt.bin_index == oldpt.bin_index){
                if(accepted) Base::bin_properties[oldpt.bin_index].accepted_same++;
                else Base::bin_properties[oldpt.bin_index].rejected_same++;
            }

            if(newpt.bin_index == oldpt.bin_index - 1){
                if(accepted) Base::bin_properties[oldpt.bin_index].accepted_down++;
                else Base::bin_properties[oldpt.bin_index].rejected_down++;
            }

            if(newpt.bin_index == oldpt.bin_index + 1){
                if(accepted) Base::bin_properties[oldpt.bin_index].accepted_up++;
                else Base::bin_properties[oldpt.bin_index].rejected_up++;
            }


            if(newpt.pt->current_move_params.try_up){
                if(newpt.pt->current_move_params.sucess_up) Base::bin_properties[oldpt.bin_index].sucess_up++;
                else Base::bin_properties[oldpt.bin_index].failure_up++;
            }
            if(newpt.pt->current_move_params.try_same){
                if(newpt.pt->current_move_params.sucess_same) Base::bin_properties[oldpt.bin_index].sucess_same++;
                else Base::bin_properties[oldpt.bin_index].failure_same++;
            }
            if(newpt.pt->current_move_params.try_down){
                if(newpt.pt->current_move_params.sucess_down) Base::bin_properties[oldpt.bin_index].sucess_down++;
                else Base::bin_properties[oldpt.bin_index].failure_down++;
            }

            /*if(newpt.pt->current_move_params.try_same){
                //std::cout << "same";
                if(newpt.pt->current_move_params.sucess_same) Base::bin_properties[oldpt.bin_index].sucess_same++;
                else Base::bin_properties[oldpt.bin_index].failure_same++;
            }
            if(newpt.pt->current_move_params.try_up){
                if(newpt.pt->current_move_params.sucess_up) Base::bin_properties[oldpt.bin_index].sucess_up++;
                else Base::bin_properties[oldpt.bin_index].failure_up++;
            }
            if(newpt.pt->current_move_params.try_down){
                if(newpt.pt->current_move_params.sucess_down) Base::bin_properties[oldpt.bin_index].sucess_down++;
                else Base::bin_properties[oldpt.bin_index].failure_down++;
            }*/

            Base::bin_properties[oldpt.bin_index].num_intervals += newpt.pt->current_move_params.num_interval;




            /*if(Base::bin_properties[oldpt.bin_index].accepted_down + Base::bin_properties[oldpt.bin_index].rejected_down > 10000){
                Base::bin_properties[oldpt.bin_index].accepted_down = 0;
                Base::bin_properties[oldpt.bin_index].rejected_down = 0;
            }

            if(Base::bin_properties[oldpt.bin_index].accepted_up + Base::bin_properties[oldpt.bin_index].rejected_up > 10000){
                Base::bin_properties[oldpt.bin_index].accepted_up = 0;
                Base::bin_properties[oldpt.bin_index].rejected_up = 0;
            }

            if(Base::bin_properties[oldpt.bin_index].accepted_same + Base::bin_properties[oldpt.bin_index].rejected_same > 10000){
                Base::bin_properties[oldpt.bin_index].accepted_same = 0;
                Base::bin_properties[oldpt.bin_index].rejected_same = 0;
            }

            if(Base::bin_properties[oldpt.bin_index].tot_stats > 10000){
                Base::bin_properties[oldpt.bin_index].tot_stats = 0;
            }*/

        }
        else{
            Base::bin_properties[oldpt.bin_index].rw_out_of_domain = 0;
            Base::bin_properties[oldpt.bin_index].num_interval_down = 0;
            Base::bin_properties[oldpt.bin_index].num_interval_up = 0;
        }
    }

    virtual void reset_increment(){
    }
    /*bool update_increment(){
        bool reset_histo = Base::update_increment();
        if(reset_histo){

        }
        return reset_histo;
    }*/


protected:


    /*virtual bool flat_hist() const{
        double avg = 0;
        avg = Base::h_tot / (double)Base::bin_properties.size();//avg / (double)histo.size();


        double current_threshold = Base::mParams.flat_histogram_threshold;// / std::pow(1.414, gamma_index);
        if(Base::mParams.flat_histogram_threshold >= 0 ){
            if(Base::bin_properties.size()  > 3){
                for (unsigned int i = 0; i < Base::bin_properties.size() -1; i++){
                    if ((double)Base::bin_properties[i].histo / avg < 1 - current_threshold){
                        return false;
                    }
                }
                return true;
            }
            else{
                for (unsigned int i = 0; i < Base::bin_properties.size(); i++){
                    if ((double)Base::bin_properties[i].histo / avg < 1 - current_threshold){
                        return false;
                    }
                }
                return true;
            }
        }
        else{
            std::cerr << "invalid flat histogram thresold: " <<Base::mParams.flat_histogram_threshold << std::endl;
            return false;
        }
    }*/

    virtual bool flat_hist() const{
        double avg = 0;
        avg = Base::h_tot / (double)Base::bin_properties.size();//avg / (double)histo.size();

        double current_threshold = Base::mParams.flat_histogram_threshold;// / std::pow(1.414, gamma_index);
        if(Base::mParams.flat_histogram_threshold >= 0 ){
            for (unsigned int i = 0; i < Base::bin_properties.size(); i++){
                if ((double)Base::bin_properties[i].histo / avg < 1 - current_threshold){
                    return false;
                }
            }
            std::cout << "htot " << Base::h_tot<< std::endl;
            return true;
        }
        else{
            std::cerr << "invalid flat histogram thresold: " <<Base::mParams.flat_histogram_threshold << std::endl;
            return false;
        }
    }

    /*bool allow_splitting;
    int bin_splits_stopping_time;
    int bin_split_check_frequency;*/

    virtual void reset_histogram(){
        Base::reset_histogram();
        for(auto& bin_stats : Base::bin_properties){
            bin_stats.half_hist_up = 0;
            bin_stats.half_hist_down = 0;
            bin_stats.rw_up = 0;
            bin_stats.rw_same = 0;
            bin_stats.rw_down = 0;
            bin_stats.rw_one_down = 0;
            bin_stats.rw_out_of_domain = 0;

            /*bin_stats.sucess = 0;
            bin_stats.failure = 0;

            bin_stats.sucess_up = 0;
            bin_stats.failure_up = 0;

            bin_stats.sucess_same = 0;
            bin_stats.failure_same = 0;

            bin_stats.sucess_down = 0;
            bin_stats.failure_down = 0;

            bin_stats.num_intervals = 0;
            bin_stats.tot_stats = 0;*/

            bin_stats.metropolis_correction = 0;
            bin_stats.num_accepted = 0;

            bin_stats.cone_down_metropolis = 0;
            bin_stats.num_cone_down = 0;

            //bin_stats.num_interval_down = 0;
            //bin_stats.num_interval_up = 0;

            for(int i = 0; i <bin_stats.cones_trials_number.size(); i++){
                bin_stats.cones_trials_number[i] = 0;
                bin_stats.cones_trials_sucess_up[i] = 0;
                bin_stats.cones_trials_sucess_down[i] = 0;
            }
        }
    }

    bool split_bins(){
        bool splitted = false;
        for (unsigned int i = 0; i < Base::bin_properties.size();i++){
            if(-Base::bin_ranges[i].first + Base::bin_ranges[i].second > 0.05) //we don't want to small bin because precision TODO param
            {
                if (should_split_bin(i)){
                    splitted = true;
                    split_bin(i);
                    //for extremities, no new bins are created
                    if(i >0 && i <Base::bin_ranges.size()-1){
                        i++; // the bin was divided so the array is larger!
                    }
                    std::cout << "splitting";
                }
            }
        }
        return splitted;
    }

    bool should_split_bin(const Bin_index& bin){

        Bin_properties_Adaptative bin_stats = Base::bin_properties[bin];
        //NOTE: This function doesn't make sens for discret setting, so a continuous one is assumed!
        if (!Base::mParams.energy_levels_continuous) return false;

        double tot = bin_stats.rw_up + bin_stats.rw_same + bin_stats.rw_down;
        if(tot > 10 && bin_stats.rw_same/tot > 1){
            std::cout << bin_stats.rw_up << " "<< bin_stats.rw_same << " " << bin_stats.rw_down << " " << tot;
            //char a;
            //std::cin >> a;
        }
        //xfc constants???
        if(tot > 10000 && bin_stats.rw_same/tot > 0.9){
            std::cerr << "splitting TOO BIG " << bin_stats.rw_same/tot << " bin " << bin << "\n";
            return true;
        }

        //We don't split extremities
        if(bin == 0 || bin == Base::bin_properties.size() -1) return false;

        //now we know this bin is not at extremities. So if a half_hist is 0 it's not because it's an extremity, it's because it's unbalanced
        if(bin_stats.half_hist_down + bin_stats.half_hist_up == 0) return false; //let's not split bin which are empty....


        double N = bin_stats.half_hist_down + bin_stats.half_hist_up;
        //xfc constants
        double epsilon = 0.000001;
        double alpha = 0.25 - sqrt(-log(epsilon)/(2 * N));
        if(alpha > 0.25) alpha = 0.25;

        if( (double)bin_stats.half_hist_down / ((double)bin_stats.half_hist_down + (double)bin_stats.half_hist_up) < alpha
                || 1 - alpha < (double)bin_stats.half_hist_down / ((double)bin_stats.half_hist_down + (double)bin_stats.half_hist_up)){
            std::cerr << "\n" << "splitting UNBALANCED " << (double)bin_stats.half_hist_down / ((double)bin_stats.half_hist_down+ (double)bin_stats.half_hist_up)
                      << "  N:" << N << " alpha " << alpha << " bin " << bin <<"\n";
            return true;
        }

        return false;

    }


    void split_bin(const Bin_index& bin){

        //special case for extremities
        if(bin == 0){
            Base::bin_ranges[0].first = (Base::bin_ranges[0].first+Base::bin_ranges[0].second)/2.;
            Bin_properties_Adaptative prop;
            prop.density = Base::bin_properties[bin].density;
            Base::bin_properties[bin] = prop; //start with a clean state
            return;
        }
        if(bin == Base::bin_ranges.size()-1){
            Base::bin_ranges[bin].second = (Base::bin_ranges[bin].first+Base::bin_ranges[bin].second)/2.;
            Bin_properties_Adaptative prop;
            prop.density = Base::bin_properties[bin].density;
            Base::bin_properties[bin] = prop; //start with a clean state
            return;
        }

        //inserting in the bin vector
        double lower_e = Base::bin_ranges[bin].first;
        double upper_e = Base::bin_ranges[bin].second;
        double middle_e = (lower_e + upper_e) / 2.;

        Base::bin_ranges.insert(Base::bin_ranges.begin() + bin,{lower_e,middle_e});
        Base::bin_ranges[bin + 1 ] = {middle_e,upper_e};

        Base::averageInterbinSize = abs(Base::bin_ranges[0].first - Base::bin_ranges[Base::bin_ranges.size() - 1].second) / (double)Base::bin_ranges.size();

        //for now we reset histogram to 0 when we split bins. TODO: reset gamma too?

        std::cout << "Splitting LOG ==============================================================================" << std::endl;
        std::cout << "bin splitted "<< bin << std::endl;
        std::cout << "original density " << Base::bin_properties[bin].density << std::endl;
        std::cout << "original rw " << "up: " << Base::bin_properties[bin].rw_up << " down: " << Base::bin_properties[bin].rw_down
                  << " same: " << Base::bin_properties[bin].rw_same << " one down: "<<
                     Base::bin_properties[bin].rw_one_down<<std::endl;
        std::cout << "new density " << Base::bin_properties[bin].density - log(2) << std::endl;
        Bin_properties_Adaptative prop;
        prop.density = Base::bin_properties[bin].density - log(2);
        Base::bin_properties[bin] = prop; //start with a clean state
        std::cout << "effective new density " << Base::bin_properties[bin].density << std::endl;
        Base::bin_properties.insert(Base::bin_properties.begin() + bin,prop);


        //char a;
        //std::cin >> a;
    }

    virtual void display_state(){
        //in default, we do nothing, we just display some debug info
        boost::multiprecision::mpfr_float max = 0;
        std::vector<boost::multiprecision::mpfr_float> log_theta(Base::bin_properties.size());
        for(int i = 0; i < Base::bin_properties.size(); i++){
            log_theta[i] = boost::multiprecision::mpfr_float(Base::bin_properties[i].density);
        }

        //rescaling so that we don't get infinity
        for (int i = 0; i < Base::bin_properties.size(); i++){
            if(max < log_theta[i]) max = log_theta[i];
        }

        boost::multiprecision::mpfr_float tot = 0;
        for (int i = 0; i < Base::bin_properties.size(); i++){
            tot = tot + boost::multiprecision::exp(log_theta[i] - max);
        }


        std::cerr << "bins " << std::endl;
        for (unsigned int i = 0; i < Base::bin_properties.size(); i++){

            double sucess_up = (double)Base::bin_properties[i].sucess_up/((double)Base::bin_properties[i].sucess_up + Base::bin_properties[i].failure_up);
            double sucess_down = (double)Base::bin_properties[i].sucess_down/((double)Base::bin_properties[i].sucess_down + Base::bin_properties[i].failure_down);
            double sucess_same = (double)Base::bin_properties[i].sucess_same/((double)Base::bin_properties[i].sucess_same + Base::bin_properties[i].failure_same);
            double num_interval = (double)Base::bin_properties[i].num_intervals / (double)Base::bin_properties[i].tot_stats;
            double rw_out = (double)Base::bin_properties[i].rw_out_of_domain/(double)Base::bin_properties[i].histo;

            double num_interval_down = (double)Base::bin_properties[i].num_interval_down ;// / (double)Base::bin_properties[i].tot_stats;
            double num_interval_up = (double)Base::bin_properties[i].num_interval_up; // / (double)Base::bin_properties[i].tot_stats;

            double metropolis_down = Base::bin_properties[i].cone_down_metropolis / (double)Base::bin_properties[i].num_cone_down;

            double acceptance_rate= (double)Base::bin_properties[i].num_accepted/(double)Base::bin_properties[i].histo;

            std::cout << boost::multiprecision::exp(log_theta[i] - max) / tot  << "   [" << Base::bin_ranges[i].first
                      << "," << Base::bin_ranges[i].second << "] " << Base::bin_properties[i].density << " " << Base::bin_properties[i].histo << " " << i
                      << " down " << num_interval_down << " up " << num_interval_up <<
                         " num inter " << num_interval << //" metrpolis " << Base::bin_properties[i].metropolis_correction/Base::bin_properties[i].rw_down <<
                         //" metro cone " << metropolis_down <<
                         "boundary " << rw_out <<
                         " ts " << Base::bin_properties[i].tot_stats <<
                         " success down " << sucess_down << " " << Base::bin_properties[i].sucess_down  + Base::bin_properties[i].failure_down<<
                         " up " << sucess_up << " " << Base::bin_properties[i].sucess_up + Base::bin_properties[i].failure_up<<
                         " sa " << sucess_same << " " << Base::bin_properties[i].sucess_same + Base::bin_properties[i].failure_same<<
                         " acceptance rate " << acceptance_rate << std::endl;
        }
        std::cout << "gamma index " << Base::gamma_index << "  num steps " << Base::num_steps << " exp regime " << Base::exp_regime << std::endl;
    }

public:
    Initial_Parameters mParams_adaptive;

};


#endif // WL_DS_CONVEX_H
