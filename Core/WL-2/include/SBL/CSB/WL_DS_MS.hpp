#ifndef WL_DS_MS_H
#define WL_DS_MS_H

#include <SBL/CSB/WL_DS_v3.hpp>


template <class Move_Set_Controller_Data>
class Bin_properties_MS : public Bin_properties_Default{
public:
    Move_Set_Controller_Data MS_data;
};

template <class Conformation, class Move_Set_Controller>
class T_WL_Data_Structure_MS : public T_WL_Data_Structure_Default<Conformation,Bin_properties_MS<typename Move_Set_Controller::Move_Set_Controller_Data>>{
public:


    typedef T_WL_Data_Structure_MS<Conformation,Move_Set_Controller> Self;
    typedef T_WL_Data_Structure_Default<Conformation,Bin_properties_MS<typename Move_Set_Controller::Move_Set_Controller_Data>> Base;
    using Bin_Properties = Bin_properties_MS<typename Move_Set_Controller::Move_Set_Controller_Data>;

    typedef typename Base::DS_conformation DS_conformation;
    //typedef typename Base::Bin_index Bin_index;

    //typedef typename Base::Initial_Parameters Initial_Parameters;

    class Initial_Parameters{
    public:
        std::function<double(double)> integration_function = [](double x){return x;};
        typename Base::Initial_Parameters base_ds_params;

        typedef typename Base::Initial_Parameters::Flat_Histogram_Policy Flat_Histogram_Policy;
        typedef typename Base::Initial_Parameters::One_Over_t_Policy One_Over_t_Policy;

        int position_save_frequency = 10000;
    };

    class DS_Interface{
    public:
        DS_Interface(Self* wl_ds):ds(wl_ds){}

        Bin_energy_range& get_bin_range(int index){
            return ds->bin_ranges[index];
        }

        typename Move_Set_Controller::Move_Set_Controller_Data& get_ms_bin_info(int index){
            return ds->bin_properties[index].MS_data;
        }

        Bin_properties_Default& get_general_bin_info(int index){
            return ds->bin_properties[index];
        }

        int get_number_of_bins(){
            return ds->bin_ranges.size();
        }

    private:
        Self* ds;
    };

    typedef typename Base::DS_snapshot DS_snapshot;
    typedef typename Base::Snapshot_ptr  Snapshot_ptr;

    T_WL_Data_Structure_MS(){}

    T_WL_Data_Structure_MS(Initial_Parameters parameters):
        mParams_adaptive(parameters),
        Base(parameters.base_ds_params)
    {
    }


    void update_histogram(const DS_conformation& newpt,const DS_conformation& oldpt,const bool& accepted,const bool& boundary_check, auto& move_stats,
                          Move_Set_Controller& controller){
        Base::update_histogram(newpt,oldpt,accepted,boundary_check);

        DS_Interface interface(this);
        controller.update_info(newpt,oldpt,accepted,boundary_check,move_stats,interface);

        if(Base::num_steps% mParams_adaptive.position_save_frequency == 0){
            pos_list.push_back(oldpt.pt->get_data());
        }
    }

    void split_bin(const Bin_index& bin){

        //special case for extremities
        if(bin == 0){
            Base::bin_ranges[0].first = (Base::bin_ranges[0].first+Base::bin_ranges[0].second)/2.;
            Bin_Properties prop;
            prop.density = Base::bin_properties[bin].density;
            Base::bin_properties[bin] = prop; //start with a clean state
            return;
        }
        if(bin == Base::bin_ranges.size()-1){
            Base::bin_ranges[bin].second = (Base::bin_ranges[bin].first+Base::bin_ranges[bin].second)/2.;
            Bin_Properties prop;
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
        /*std::cout << "original rw " << "up: " << Base::bin_properties[bin].rw_up << " down: " << Base::bin_properties[bin].rw_down
                  << " same: " << Base::bin_properties[bin].rw_same << " one down: "<<
                     Base::bin_properties[bin].rw_one_down<<std::endl;
        std::cout << "new density " << Base::bin_properties[bin].density - log(2) << std::endl;*/
        Bin_Properties prop;
        prop.density = Base::bin_properties[bin].density - log(2);
        Base::bin_properties[bin] = prop; //start with a clean state
        std::cout << "effective new density " << Base::bin_properties[bin].density << std::endl;
        Base::bin_properties.insert(Base::bin_properties.begin() + bin,prop);


        //char a;
        //std::cin >> a;
    }


protected:
    /*bool allow_splitting;
    int bin_splits_stopping_time;
    int bin_split_check_frequency;*/

    virtual void reset_histogram(Move_Set_Controller& controller){
        Base::reset_histogram();
        for(auto& bin_data : Base::bin_properties){
            controller.reset_bin_info(bin_data.MS_data);
        }
    }

    /*bool split_bins(){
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
    }*/



    //virtual void display_state(){
        //in default, we do nothing, we just display some debug info
        /*boost::multiprecision::mpfr_float max = 0;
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
        std::cout << "gamma index " << Base::gamma_index << "  num steps " << Base::num_steps << " exp regime " << Base::exp_regime << std::endl;*/
    //}

public:
    std::vector<std::vector<double>> pos_list;
    Initial_Parameters mParams_adaptive;
    //Move_Set_D_Updater MS_DS;

};

#endif
