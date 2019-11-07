#ifndef Wang_Landau
#define Wang_Landau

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



#include <thread>

#include <SBL/CSB/WL_data_structure.hpp>


enum class DoS_save_frequency_type {Log_scale, Normal_scale};


//!
//! \brief The  class providing the implementation of the Wang-Landau algorithm. Its  template parameters are
//! * the physical system
//! * the move set  aka proposal
//! * the WL data structure, for which a default is provided
//! Nb: the following class is a template class Move_Set_Traits::Controller
//!
template<class Physical_System, class Move_Set_Traits,
         class WL_DS_ = T_WL_Data_Structure_MS<typename Physical_System::Conformation,
                                              typename Move_Set_Traits::template Controller<typename Physical_System::Conformation>>,
         int NumCores = 1>
class T_Wang_Landau{
public:


    using WL_DS = WL_DS_;

    //Move Sets typedef
    typedef typename Move_Set_Traits::template Move_Set<typename Physical_System::Conformation> Move_Set;
    typedef typename Move_Set::Move_Stats Move_Stats;
    typedef typename Move_Set_Traits::template Controller<typename Physical_System::Conformation> Move_Set_Controller;
  
  // Main  parameters for the algorithm
    class Parameters{
    public:
        DoS_save_frequency_type save_type = DoS_save_frequency_type::Normal_scale;
        int save_frequency = 1;
        double save_rate = 1;

        int roll_back_check_frequency = 1;

        int debug_display_rate = 1;
    };

    typedef typename WL_DS::DS_conformation DS_Conformation;
    typedef typename WL_DS::Initial_Parameters  WL_DS_Parameters;
    typedef std::array<typename Physical_System::Initial_Parameters,NumCores>  Physical_systems_parameters;
    typedef std::array<typename Move_Set_Controller::Parameters,NumCores> MS_controllers_parameters;
    typedef std::array<typename Move_Set::Parameters,NumCores> Move_Set_Parameters;


    struct Snapshot{
        typename WL_DS::DS_snapshot ds_snapshot;
    };

protected:


    //====================================+++++++++++++++++++++============================
    //SFINAE trick to call the density function of the Physical system only if it exists, returns the density in A / density in B
    //This trick relies on the function ratio_density_impl implemented bellow
    //if the function exist, the first version will be called
    //if not, the second is used
    double ratio_density(typename Physical_System::Conformation* A,typename Physical_System::Conformation* B) {
        return ratio_density_impl(static_cast<Physical_System*>(nullptr),A,B);//static_cast<Physical_System*>(nullptr));
    }

private:
    //if function exists, this is called.
    template <typename U>
    auto ratio_density_impl(U* u,typename Physical_System::Conformation* A,typename Physical_System::Conformation* B)
    -> decltype(std::declval<U>().ratio_density(A,B), double()) {
        return physical_systems[0]->ratio_density(A,B);
    }

    // default: return 1 (ie Lebesgue measure)
    double ratio_density_impl(...) {
        return 1;
    }
    //end of the trick
    //====================================+++++++++++++++++++++============================

protected:
  //!
  //! \brief Informotion used to roll back, including the states for random number generators
  //!
    struct Roll_Back_Restoration_Point{
        uint64_t num_steps;
        double next_save_point;
        typename WL_DS::Snapshot_ptr  DS_snapshot;
        std::array<DS_Conformation, NumCores> current_ds_conformations;
        std::array<DS_Conformation, NumCores> next_ds_conformations;

        std::array<typename Physical_System::Conformation,NumCores> conformationA;
        std::array<typename Physical_System::Conformation,NumCores> conformationB;

        std::array<Move_Set_Controller, NumCores> move_set_controllers;
        std::array<Move_Set,NumCores> move_sets; //we store this to reset the state of random number generators in move sets, so we are able to get the same number sequence
        std::array<std::mt19937,NumCores> metropolis_rng; //same here
        std::array<std::uniform_real_distribution<double>,NumCores> unif_distribution; //these can have internal states.... so we need to save them too
    };

  //!
  //! \brief Class used by the move set controllers (one for each move set), to access information stored in the DS
  //! Nb: for WL, there is a single move set, the combined one
  //!
    class WL_DS_Interface{
    public:
        WL_DS_Interface(WL_DS* wl_ds):ds(wl_ds){}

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

        uint64_t get_num_steps(){
            return ds->num_steps;
        }

        int get_gamma_index(){
            return ds->gamma_index;
        }

    private:
        WL_DS* ds;
    };

public:

    T_Wang_Landau(Parameters parameters,WL_DS_Parameters ds_params,Physical_systems_parameters physical_sys_params,
                  MS_controllers_parameters ms_controller_params,Move_Set_Parameters ms_params);

    //T_Wang_Landau(std::shared_ptr<Parameters> parametersPtr,const Physical_systems_initial_parameters& physical_sys_params,const WL_DS_Initial_Parameters& ds_params);

    //T_Wang_Landau(std::shared_ptr<Parameters> parametersPtr, std::shared_ptr<Restoration_Point> restoration_point, const Physical_systems_initial_parameters& physical_sys_params,const WL_DS_Initial_Parameters& ds_params);


    virtual ~T_Wang_Landau();


    //!
    //! Run the Wang landau algorithm. Note: if one wants to launch the algorithm twice with the same parameters, this class should be instanciated twice, and one should not call twice this function on the same instance.
    //! \param[in] maxSteps    number of steps of the algorithm
    //!
    void run_WL(uint64_t maxSteps);


    //!
    //! \brief get_data_structure
    //! \return the data structure where all the info should be saved. WARNING: does not return a copy!
    //!
    const WL_DS& get_data_structure()const{
        return WL_ds;
    }

    const std::shared_ptr<Parameters> get_parameters() const {
        return mParams;
    }

    const std::vector<Snapshot>& get_snapshots() const {
        return snapshot_vector;
    }


protected:

    virtual bool update_adaptivity_parameters();

    virtual void save_snapshot(typename WL_DS::Snapshot_ptr&& snapshot){

        Snapshot snap;

        // force the copy into snap.ds_snapshot, as get() returns a pointer
        snap.ds_snapshot = *snapshot.get();
        snapshot_vector.push_back(snap);
    }

    bool metropolis_hastings(const Bin_index& i1, const Bin_index& i2,
                             const double& selection_correction, const unsigned int& chain_id);

    // This function also computes the correction for M-H
    virtual std::tuple<double,bool,bool,Move_Stats> sample_next_point(int core_number,bool slow_boundary_check);


    // Core function: each chain samples its next point
    // NumCores: NumChains
    // unsigned int is the index of the bin containing the sample just generated
    // nb: remove points and create a data member
    bool sample_next_points(bool slow_boundary_check);


    bool are_current_conformations_within_space_region();

    void conformation_out_of_space_region();

    // we store one valid conformation to possibly rewind the calculation.
    // useful when exploring a basin is the move set escaped from the basin
    virtual void create_restoration_pt();
    virtual void restore_from_restoration_pt();

protected:
    // current conformation, one per core is parallelism used
    // NB: upon accepting a conformation, conformations are swapped between arrays
    std::array<DS_Conformation, NumCores> current_ds_conformations;
    std::array<DS_Conformation, NumCores> next_ds_conformations;

    std::array<typename Physical_System::Conformation,NumCores> conformationA; //used for memory management
    std::array<typename Physical_System::Conformation,NumCores> conformationB; //same

    Roll_Back_Restoration_Point restoration_pt;

    // Counter for the number of steps
    uint64_t num_steps;

    std::array<std::mt19937,NumCores> metropolis_rng;
    std::array<std::uniform_real_distribution<double>,NumCores> unif_distribution;

    std::array<Physical_System*, NumCores> physical_systems;
    std::array<Move_Set, NumCores> move_sets;
    std::array<Move_Set_Controller, NumCores> move_set_controllers;

    std::shared_ptr<Parameters> mParams;//current parameters

    double next_save_point;

    WL_DS WL_ds;

    std::vector<Snapshot> snapshot_vector;
};



template<class Physical_System, class Move_Set_Traits,
         class WL_DS,
         int NumCores>
T_Wang_Landau<Physical_System,Move_Set_Traits,WL_DS,NumCores>::
T_Wang_Landau(Parameters parameters, WL_DS_Parameters ds_params,
              Physical_systems_parameters physical_sys_params, MS_controllers_parameters ms_controller_params, Move_Set_Parameters ms_params):
    mParams(std::make_shared<Parameters>(parameters))
{

    for (int i = 0; i < NumCores; i++){
        metropolis_rng[i] = std::mt19937(std::random_device{}()); // TODO change this? seems like C++11 is not good at seeding...
        unif_distribution[i] = std::uniform_real_distribution<double>(0, 1);

        physical_systems[i] = new Physical_System(physical_sys_params[i]);

        move_set_controllers[i] = Move_Set_Controller(ms_controller_params[i]);
        move_sets[i] = Move_Set(physical_systems[i],ms_params[i]);

        current_ds_conformations[i].pt = &conformationA[i];
        next_ds_conformations[i].pt = &conformationB[i];
    }

    WL_ds = WL_DS(ds_params);
}

/*template<class Physical_System, class Move_Set_Traits,
         class WL_DS,
         int NumCores>
T_Wang_Landau<Physical_System,Move_Set_Traits,WL_DS,NumCores>::
T_Wang_Landau(std::shared_ptr<Parameters> parametersPtr,const Physical_systems_parameters& physical_sys_params,const WL_DS_Parameters& ds_params):
    mParams(parametersPtr)
{
    for (int i = 0; i < NumCores; i++){
        metropolis_rng[i] = std::mt19937(std::random_device{}()); // TODO change this? seems like C++11 is not good at seeding...
        unif_distribution[i] = std::uniform_real_distribution<double>(0, 1);

        physical_systems[i] = new Physical_System(physical_sys_params[i]);

        current_ds_conformations[i].pt = &conformationA[i];
        next_ds_conformations[i].pt = &conformationB[i];
    }

    WL_ds = WL_DS(ds_params);
}



template<class Physical_System, class Move_Set_Traits,
         class WL_DS,
         int NumCores>
T_Wang_Landau<Physical_System,Move_Set_Traits,WL_DS,NumCores>::
T_Wang_Landau(std::shared_ptr<Parameters> parametersPtr, std::shared_ptr<Restoration_Point> restoration_point, const Physical_systems_parameters& physical_sys_params,const WL_DS_Parameters& ds_params):
    mParams(parametersPtr),
    restoration_pt(restoration_point)
{
    for (int i = 0; i < NumCores; i++){
        metropolis_rng[i] = std::mt19937(std::random_device{}()); // TODO change this? seems like C++11 is not good at seeding...
        unif_distribution[i] = std::uniform_real_distribution<double>(0, 1);

        physical_systems[i] = new Physical_System(physical_sys_params[i]);

        current_ds_conformations[i].pt = &conformationA[i];
        next_ds_conformations[i].pt = &conformationB[i];
    }

    WL_ds = WL_DS(ds_params);
}*/



template<class Physical_System, class Move_Set_Traits,
         class WL_DS,
         int NumCores>
T_Wang_Landau<Physical_System,Move_Set_Traits,WL_DS,NumCores>::
~T_Wang_Landau() {
    for (int i = 0; i < NumCores; i++){
        delete physical_systems[i];
    }
}



template<class Physical_System,  class Move_Set_Traits,
         class WL_DS, int NumCores>
bool T_Wang_Landau<Physical_System,Move_Set_Traits,WL_DS,NumCores>::
metropolis_hastings(const Bin_index& i1, const Bin_index& i2,
                    const double& selection_correction,const unsigned int& chain_id){

    double z = unif_distribution[chain_id](metropolis_rng[chain_id]);
    double val = exp( WL_ds.get_density(i1) - WL_ds.get_density(i2));
    double val2 = val * selection_correction;
    //std::cerr << z << std::endl;
    return z < exp( WL_ds.get_density(i1) - WL_ds.get_density(i2)) * selection_correction;
}


template<class Physical_System,  class Move_Set_Traits,class WL_DS, int NumCores>
std::tuple<double, bool, bool, typename T_Wang_Landau<Physical_System, Move_Set_Traits, WL_DS, NumCores>::Move_Stats> T_Wang_Landau<Physical_System, Move_Set_Traits, WL_DS, NumCores>::sample_next_point(int i,bool slow_boundary_check){


    WL_DS_Interface ds_interface(&WL_ds);


    move_set_controllers[i].update_parameters_before_move(current_ds_conformations[i],next_ds_conformations[i],ds_interface,move_sets[i],physical_systems[i]);


    std::tuple<double, bool, bool,typename T_Wang_Landau<Physical_System, Move_Set_Traits, WL_DS, NumCores>::Move_Stats> res;
    //generators[i]->get_constrained_conformation(current_ds_conformations[i].pt,next_ds_conformations[i].pt);
    auto move_params = move_set_controllers[i].get_move_params(current_ds_conformations[i],ds_interface);
    std::pair<double,Move_Stats> move_res = move_sets[i].generate_conformation(current_ds_conformations[i].pt,next_ds_conformations[i].pt,move_params,physical_systems[i]);
    Move_Stats move_stats = move_res.second;
    double p_xy = move_res.first;

    std::get<3>(res) = move_stats;

    std::get<0>(res) = 0;

    std::get<1>(res) = physical_systems[i]->check_boundary_condition_fast(next_ds_conformations[i].pt);
    if(slow_boundary_check)
        std::get<2>(res) = physical_systems[i]->check_boundary_condition_slow(next_ds_conformations[i].pt);
    else
        std::get<2>(res) = true;

    if(std::get<1>(res) && std::get<2>(res)){

        next_ds_conformations[i].energy = next_ds_conformations[i].pt->get_energy();
        next_ds_conformations[i].bin_index = WL_ds.get_bin_index_from_energy(next_ds_conformations[i].energy, current_ds_conformations[i].energy, current_ds_conformations[i].bin_index);

        if(WL_ds.is_energy_in_range(next_ds_conformations[i])){

            auto move_params_return = move_set_controllers[i].get_move_params(next_ds_conformations[i],ds_interface);
            double p_yx = move_sets[i].get_move_probability(next_ds_conformations[i].pt,current_ds_conformations[i].pt,move_params_return,physical_systems[i]);

            //computing metropolis correction:
            std::get<0>(res) = p_yx/p_xy;
        }
    }

    return res;
}

template<class Physical_System,  class Move_Set_Traits,class WL_DS, int NumCores>
bool T_Wang_Landau<Physical_System,Move_Set_Traits,WL_DS,NumCores>::sample_next_points(bool slow_boundary_check){
    bool new_bin = false;
    std::array<bool, NumCores> newBinNeeded;
    for (unsigned int i = 0; i < NumCores; i++){
        newBinNeeded[i] = false;
    }
    std::array<double, NumCores> newBinNeededCorrections;
    std::array<typename T_Wang_Landau<Physical_System, Move_Set_Traits, WL_DS, NumCores>::Move_Stats,NumCores> moves_stats;

    bool in_boundary_slow = true;

    //#pragma omp parallel for
    for (int i = 0; i < NumCores; i++){

        std::tuple<double,bool,bool,T_Wang_Landau::Move_Stats> res = sample_next_point(i,slow_boundary_check);

        //this is added for readablity, it'll most likely be optimized by the compiler anyway
        double MH_correction = std::get<0>(res) * ratio_density(next_ds_conformations[i].pt,current_ds_conformations[i].pt);
        bool boundary_check = std::get<1>(res) && std::get<2>(res);
        in_boundary_slow = in_boundary_slow && std::get<2>(res);
        auto move_stats = std::get<3>(res);
        moves_stats[i] = move_stats;

        //if a point does not satisfy boundary condition, we have to refuse the move
        if(boundary_check){
            if (!WL_ds.is_energy_in_range(next_ds_conformations[i])){
                new_bin = true;
                newBinNeeded[i] = true;
                newBinNeededCorrections[i] = MH_correction;
            }
            else{
                if (metropolis_hastings(current_ds_conformations[i].bin_index, next_ds_conformations[i].bin_index,MH_correction,i)){
                    WL_ds.update_histogram(next_ds_conformations[i],current_ds_conformations[i],true,true,move_stats,move_set_controllers[i]);

                    //swapping next and current
                    DS_Conformation conf = current_ds_conformations[i];
                    current_ds_conformations[i] = next_ds_conformations[i];
                    next_ds_conformations[i] = conf;
                }
                else{
                    WL_ds.update_histogram(next_ds_conformations[i],current_ds_conformations[i],false,true,move_stats,move_set_controllers[i]);
                }
            }
        }
        else{
            WL_ds.update_histogram(next_ds_conformations[i],current_ds_conformations[i],false,false,move_stats,move_set_controllers[i]);
        }
    }

    //in case a new bin is needed, this is not parallelized so that it's thread safe!
    if (new_bin){
        WL_ds.reset_increment();
        for (unsigned int i = 0; i < NumCores; i++){
            if (newBinNeeded[i]){

                std::pair<bool,typename WL_DS::Snapshot_ptr> res = WL_ds.energy_out_of_range(next_ds_conformations[i]);
                if(!res.first){
                    std::cerr<< "NEW BIN NOT SUPPORTED! " << std::endl;
                }
                if(res.second){
                    save_snapshot(std::move(res.second));
                }
                std::cerr << "ENERGY NOT IN BIN, ADDING NEW BINS!";

                current_ds_conformations[i].bin_index = WL_ds.get_bin_index_from_energy(current_ds_conformations[i].energy);
                next_ds_conformations[i].bin_index = WL_ds.get_bin_index_from_energy(next_ds_conformations[i].energy);

                if (metropolis_hastings(current_ds_conformations[i].bin_index, next_ds_conformations[i].bin_index,newBinNeededCorrections[i],i)){
                    WL_ds.update_histogram(next_ds_conformations[i],current_ds_conformations[i],true,true,moves_stats[i],move_set_controllers[i]);

                    //swapping next and current
                    DS_Conformation conf = current_ds_conformations[i];
                    current_ds_conformations[i] = next_ds_conformations[i];
                    next_ds_conformations[i] = conf;
                }
                else{
                    WL_ds.update_histogram(next_ds_conformations[i],current_ds_conformations[i],false,true,moves_stats[i],move_set_controllers[i]);
                }
            }
        }
        for (unsigned int i = 0; i < NumCores; i++){
            current_ds_conformations[i].bin_index = WL_ds.get_bin_index_from_energy(current_ds_conformations[i].energy);
        }
    }

    return in_boundary_slow;
}



template<class Physical_System,  class Move_Set_Traits, class WL_DS,int NumCores>
void T_Wang_Landau<Physical_System,Move_Set_Traits,WL_DS,NumCores>::
run_WL(uint64_t maxSteps){

    //omp_set_num_threads(NumCores);

    next_save_point = 1000;//mParams->save_frequency;

    for (unsigned i = 0; i < NumCores; i++){
        physical_systems[i]->get_starting_sample(current_ds_conformations[i].pt);
        current_ds_conformations[i].energy = current_ds_conformations[i].pt->get_energy();
        current_ds_conformations[i].bin_index = WL_ds.get_bin_index_from_energy(current_ds_conformations[i].energy);

        if(!WL_ds.is_energy_in_range(current_ds_conformations[i]))
            WL_ds.energy_out_of_range(current_ds_conformations[i]);

        //just making sure everything is properly initialized:
        physical_systems[i]->get_starting_sample(next_ds_conformations[i].pt);
    }

    //index changes when a new bin is created so they should be computed again
    for (unsigned i = 0; i < NumCores; i++){
        current_ds_conformations[i].bin_index = WL_ds.get_bin_index_from_energy(current_ds_conformations[i].energy);
    }

    num_steps = 0;

    create_restoration_pt();

    bool boundary_check_slow = false;

    while(num_steps < maxSteps){

        num_steps++;
        bool boundary_slow_res = sample_next_points(boundary_check_slow);

        for (unsigned i = 0; i < NumCores; i++)
            WL_ds.update_densities(current_ds_conformations[i].bin_index);

        typename WL_DS::Snapshot_ptr&& res = WL_ds.update_increment();
        if(res) save_snapshot(std::move(res));


        //if true is returned, index are invalidated
        // bin indices need to be re-initialized
        if(update_adaptivity_parameters()){
            //TODO:save event?
            bool new_bin = false;
            std::array<bool, NumCores> newBinNeeded;
            for (unsigned i = 0; i < NumCores; i++){
                current_ds_conformations[i].bin_index = WL_ds.get_bin_index_from_energy(current_ds_conformations[i].energy);
                if(current_ds_conformations[i].bin_index == -1){
                    new_bin = true;
                    newBinNeeded[i] = true;
                }
                else{
                    newBinNeeded[i] = false;
                }
            }
            if(new_bin){
                for (unsigned i = 0; i < NumCores; i++){
                    if(newBinNeeded[i]){
                        std::pair<bool,typename WL_DS::Snapshot_ptr> res = WL_ds.energy_out_of_range(next_ds_conformations[i]);
                        if(!res.first){
                            std::cerr<< "NEW BIN NOT SUPPORTED! " << std::endl;
                        }
                        if(res.second){
                            save_snapshot(std::move(res.second));
                        }
                        std::cerr << "ENERGY NOT IN BIN, ADDING NEW BINS!";

                        current_ds_conformations[i].bin_index = WL_ds.get_bin_index_from_energy(current_ds_conformations[i].energy);
                        next_ds_conformations[i].bin_index = WL_ds.get_bin_index_from_energy(next_ds_conformations[i].energy);
                    }
                }
                for (unsigned int i = 0; i < NumCores; i++){
                    current_ds_conformations[i].bin_index = WL_ds.get_bin_index_from_energy(current_ds_conformations[i].energy);
                }
            }

        }

        if(mParams->save_type == DoS_save_frequency_type::Normal_scale){
            if (num_steps % mParams->save_frequency == 0){
                save_snapshot(std::move(WL_ds.create_snapshot()));
            }
        }
        if(mParams->save_type == DoS_save_frequency_type::Log_scale){
            if(num_steps > next_save_point){
                next_save_point = next_save_point * mParams->save_rate;
                save_snapshot(std::move(WL_ds.create_snapshot()));
            }
        }
        //xfc constant
        if(num_steps % mParams->roll_back_check_frequency == 0){
            if(are_current_conformations_within_space_region()){
                create_restoration_pt();
                if(boundary_check_slow && boundary_slow_res) boundary_check_slow = false;

            }
            else{
                conformation_out_of_space_region();
                boundary_check_slow = true;
                //create_restoration_pt();
            }

        }

        if(num_steps % mParams->debug_display_rate ==0)
            WL_ds.display_state();
    }

    save_snapshot(std::move(WL_ds.create_snapshot()));
}



template<class Physical_System,  class Move_Set_Traits,class WL_DS,int NumCores>
bool T_Wang_Landau<Physical_System,Move_Set_Traits,WL_DS,NumCores>::update_adaptivity_parameters(){
    bool res = false;
    //TODO: this does not suppose more than one core!
    if(NumCores > 1) std::cout << "Warning: currently doesn't support more that one core, bins might be splitted twice!" << std::endl;
    for(int i = 0; i < NumCores; i++){
        WL_DS_Interface interface(&WL_ds);
        std::vector<int> to_split = move_set_controllers[i].update_parameters(interface);

        if(!to_split.empty()) res = true;
        //sort the bins to split in ascending order so that the indexes do not get messed up when splitting
        std::sort(to_split.begin(), to_split.end(), std::greater<>());
        for(auto& bin : to_split){
            WL_ds.split_bin(bin);
        }
        //if(move_set_controllers[i].update_parameters(interface)) res = true;
    }
    return res;
}


//TODO:repair that
template<class Physical_System, class Move_Set_Traits,class WL_DS,int NumCores>
void T_Wang_Landau<Physical_System,Move_Set_Traits,WL_DS,NumCores>::create_restoration_pt(){
    restoration_pt.DS_snapshot = WL_ds.create_snapshot();
    restoration_pt.next_save_point = next_save_point;
    restoration_pt.num_steps = num_steps;
    restoration_pt.current_ds_conformations = current_ds_conformations;
    restoration_pt.next_ds_conformations = next_ds_conformations;
    for(int i = 0; i < NumCores;i++){
        restoration_pt.move_sets[i] = move_sets[i];
        restoration_pt.move_set_controllers[i] = move_set_controllers[i];
    }
    restoration_pt.metropolis_rng = metropolis_rng;
    restoration_pt.unif_distribution = unif_distribution;

    restoration_pt.conformationA = conformationA;
    restoration_pt.conformationB = conformationB;
}


//TODO:repair that
template<class Physical_System,  class Move_Set_Traits, class WL_DS, int NumCores>
void T_Wang_Landau<Physical_System,Move_Set_Traits,WL_DS,NumCores>::restore_from_restoration_pt(){
    WL_ds.restore_state(restoration_pt.DS_snapshot.get());
    next_save_point = restoration_pt.next_save_point;
    num_steps = restoration_pt.num_steps;
    current_ds_conformations = restoration_pt.current_ds_conformations;
    next_ds_conformations = restoration_pt.next_ds_conformations;
    for(int i = 0; i < NumCores;i++){
        move_sets[i] = restoration_pt.move_sets[i];
        move_set_controllers[i] = restoration_pt.move_set_controllers[i];
    }
    metropolis_rng = restoration_pt.metropolis_rng;
    unif_distribution = restoration_pt.unif_distribution;

    conformationA = restoration_pt.conformationA;
    conformationB = restoration_pt.conformationB;
}



//TODO:  remove snapshot in the saver...
template<class Physical_System,  class Move_Set_Traits,
         class WL_DS,
         int NumCores>
bool T_Wang_Landau<Physical_System,Move_Set_Traits,WL_DS,NumCores>::are_current_conformations_within_space_region(){
    bool out_of_boundary = false;
    for(int i = 0; i < current_ds_conformations.size(); i++) {
        bool a = physical_systems[i]->check_boundary_condition_slow(current_ds_conformations[i].pt);
        if(!a){
            out_of_boundary = true;
        }
    }

    bool check = !out_of_boundary;

    return check;

    /*if(out_of_boundary){
        std::cout << "a point does not respect boundary condition,  rolling back." << std::endl;
        restore_from_restoration_pt();

        //find at which step the system went out

        //TODO:after a roll back, check more often for boundary condition
    }
    else{
        create_restoration_pt();
    }*/
}

template<class Physical_System,  class Move_Set_Traits,
         class WL_DS,
         int NumCores>
void T_Wang_Landau<Physical_System,Move_Set_Traits,WL_DS,NumCores>::conformation_out_of_space_region()
{
    //first we roll back
    std::cerr << "rolling back" << std::endl;
    restore_from_restoration_pt();

    /*bool boundary_check_slow = true;

    //then find when the system goes out
    //TODO: optimize this!
    while(boundary_check_slow){
        boundary_check_slow = sample_next_points(true);
        num_steps++;
        for (unsigned i = 0; i < NumCores; i++)
            WL_ds.update_densities(current_ds_conformations[i].bin_index);
    }

    //then we keep generating points until we find a point in the boundary: TODO move this?
    while(!boundary_check_slow){
        boundary_check_slow = sample_next_points(true);
        num_steps++;
        for (unsigned i = 0; i < NumCores; i++)
            WL_ds.update_densities(current_ds_conformations[i].bin_index);
    }*/


}




#endif
