#ifndef WL_DS_MS_H
#define WL_DS_MS_H

#include <SBL/CSB/WL_data_structure_internal.hpp>

namespace SBL{
namespace GT{

template <class Move_Set_Controller_Data> class Bin_properties_MS;
template <class Conformation, class Move_Set_Controller,
          template<class> class Bin_properties_,
          template<class> class DS_Snapshot_>
class T_WL_Data_Structure_MS;


//!
//! \brief This class extends Bin_properties to record info from the move sets
//! 
//! 
template <class Move_Set_Controller_Data>
class T_Bin_properties : public Bin_properties_Internal{
public:
    Move_Set_Controller_Data MS_data;
    double f_accumulate = 0;
    uint64_t num_f_eval = 0;
};

//!
//! \brief This class specializes its internal counterpart to record additional info used by move sets.
//! 
template <class Conformation, class Move_Set_Controller,template<class> class Bin_properties_ = T_Bin_properties,
          template<class> class DS_Snapshot_ = T_DS_snapshot_default>
class T_WL_Data_Structure_MS : public T_WL_Data_Structure_Internal<Conformation,Bin_properties_<typename Move_Set_Controller::Move_Set_Controller_Data>,
        DS_Snapshot_>{
public:


    typedef T_WL_Data_Structure_MS<Conformation,Move_Set_Controller,Bin_properties_,DS_Snapshot_> Self;
    typedef T_WL_Data_Structure_Internal<Conformation,Bin_properties_<typename Move_Set_Controller::Move_Set_Controller_Data>,DS_Snapshot_> Base;
    using Bin_Properties = Bin_properties_<typename Move_Set_Controller::Move_Set_Controller_Data>;

    typedef typename Base::DS_conformation DS_conformation;

    using DS_Snapshot = typename Base::DS_snapshot;
    //typedef typename Base::Bin_index Bin_index;

    //typedef typename Base::Initial_Parameters Initial_Parameters;

    class Initial_Parameters{
    public:
        typename Base::Initial_Parameters base_ds_params;

        typedef typename Base::Initial_Parameters::Flat_Histogram_Policy Flat_Histogram_Policy;
        typedef typename Base::Initial_Parameters::One_Over_t_Policy One_Over_t_Policy;

        int position_save_frequency = 10000;

        bool integrate_function = false;
        std::function<double(const DS_conformation& x)> integration_function = [](const DS_conformation& x){return 0;};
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

        Bin_properties_Internal& get_general_bin_info(int index){
            return ds->bin_properties[index];
        }

        int get_number_of_bins(){
            return ds->bin_ranges.size();
        }

    private:
        Self* ds;
    };

    //typedef typename Base::DS_snapshot DS_snapshot;
    typedef typename Base::Snapshot_ptr  Snapshot_ptr;

    T_WL_Data_Structure_MS(){}

    T_WL_Data_Structure_MS(Initial_Parameters parameters):
        mParams_adaptive(parameters),
        Base(parameters.base_ds_params)
    {
    }

    virtual Snapshot_ptr create_snapshot(){

        Snapshot_ptr snap = Base::create_snapshot();
        return snap;
    }

public:

    void update_histogram(const DS_conformation& newpt,const DS_conformation& oldpt,const bool& accepted,const bool& boundary_check, auto& move_stats,
                          Move_Set_Controller& controller){
        Base::update_histogram(newpt,oldpt,accepted,boundary_check);

        DS_Interface interface(this);
        controller.update_info(newpt,oldpt,accepted,boundary_check,move_stats,interface);

        if(Base::num_steps% mParams_adaptive.position_save_frequency == 0){
            pos_list.push_back(oldpt.pt->get_data());
        }

        if(mParams_adaptive.integrate_function){
            if(accepted){
                Base::bin_properties[newpt.bin_index].f_accumulate += mParams_adaptive.integration_function(newpt);
                Base::bin_properties[newpt.bin_index].num_f_eval++;
            }
            else{
                Base::bin_properties[oldpt.bin_index].f_accumulate += mParams_adaptive.integration_function(oldpt);
                Base::bin_properties[oldpt.bin_index].num_f_eval++;
            }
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

private:
    static auto get_conf_data_type(){
        Conformation a;
        return a.get_data();
    }

public:
    std::vector<decltype(get_conf_data_type())> pos_list;
    Initial_Parameters mParams_adaptive;

};

}//end namespace GT

}//end namespace SBL

#endif
