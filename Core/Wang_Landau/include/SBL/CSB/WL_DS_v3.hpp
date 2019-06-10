#ifndef WL_DS_v3_H
#define WL_DS_v3_H

#include <iostream>
#include <map>
#include <random>
#include <vector>
#include <array>
#include <list>
#include <chrono>
#include <cstdint>
#include <memory>
#include <utility>
#include <functional>



//TODO:have a define which remove boost multiprecision
#include <boost/multiprecision/mpfi.hpp>
#include <boost/multiprecision/mpfr.hpp>

#include <SBL/CSB/Cone_Distribution.hpp>


typedef std::pair<double, double> Bin_energy_range;




//!
//! \brief The Bin_properties struct defines which properties are stored per bin.
//! by default, the density and the histogram, plus some custom user-defined stats.
//!
struct Bin_properties_Default{
    double density = 0;
    uint64_t histo = 0;
};

typedef int Bin_index;


template <class Conformation>
struct T_DS_conformation{

    T_DS_conformation() = default ;

    //DS_conformation():energy(0),bin_index(-1){}

    T_DS_conformation(const Conformation* pt_,const double& energy_,const Bin_index& index):
        pt(pt_),energy(energy_),bin_index(index){}

    Conformation* pt;
    double energy;
    Bin_index bin_index;
};

template <class Bin_properties>
class DS_snapshot_default{
public:
    std::vector<Bin_energy_range> bin_ranges;
    std::vector<Bin_properties>   bin_properties;

    double increment;
    int gamma_index;

    uint64_t num_steps;
    bool exp_regime;

    double averageInterbinSize;

    uint64_t num_steps_mixing = 0;
    uint64_t num_mixing = 0;
    std::vector<std::pair<uint64_t,uint64_t>> climbs;
    std::vector<std::pair<uint64_t,uint64_t>> descents;
};

//TODO: save conformation
template <class Conformation,class Bin_properties = Bin_properties_Default,template<class>class DS_snapshot_ = DS_snapshot_default>//,class Snapshot_Saver>
class T_WL_Data_Structure_Default{
public:
    //!
    //! \brief Bin_index is used to identify a bin. Here bins are stored in a vector, thus we get an int. -1 means that the bin is not valid
    //!

    //TODO: shared_ptr + constructeur
    typedef T_DS_conformation<Conformation> DS_conformation;
    using DS_snapshot = DS_snapshot_<Bin_properties>;

    // typedef T_WL_Data_Structure_Default<WL_DS_Traits,num_generators,Snapshot_Saver> Self;

    class Initial_Parameters{
    public:

        enum class Flat_Histogram_Policy{
            Fixed_Rate,
            Polynomial_Rate,
            Exponential_Rate,
            Custom
        };

        enum class One_Over_t_Policy{
            Original_WL,
            One_Over_t_Switch,
            One_Over_t_Deterministic
        };

        std::list<Bin_energy_range> initial_bins;

        // Bins policy: do we accept new bins? how do we create them (size)?
        bool energy_levels_continuous = true;
        bool accept_new_bins = true;
        double new_bins_size = 1;

        // Updating the density within bins
        int density_updater_type = 2;
        double learning_rate = -1;
        double gamma_0 = 1;

        // Flat histogram maintenance
        double flat_histogram_threshold = 0.1;
        Flat_Histogram_Policy flat_histogram_policy = Flat_Histogram_Policy::Fixed_Rate;
        std::function<double(int,double,int)> custom_threshold;
        double histogram_rate;
        int histo_check_frequency = 1000;
        One_Over_t_Policy one_over_t_algo = One_Over_t_Policy::One_Over_t_Switch;

        bool save_events = false;
    };//  Initial_Parameters


    typedef std::unique_ptr<DS_snapshot> Snapshot_ptr;


public:

    //required for compilation
    T_WL_Data_Structure_Default(){}

    T_WL_Data_Structure_Default(Initial_Parameters parameters)://,std::array<Point_Generator*,num_generators> generators):
        mParams(parameters),
        gamma_index(0),
        increment(mParams.gamma_0)
    {

        //creating initial bins
        bin_ranges.resize(parameters.initial_bins.size());
        bin_properties.resize(parameters.initial_bins.size());

        int i = 0;
        for(Bin_energy_range& bin : parameters.initial_bins){
            std::cout << bin.first << " " << bin.second << std::endl;
            bin_ranges[i] = bin;
            bin_properties[i].density = 0;
            bin_properties[i].histo = 0;
            //add code fore custom parameters here

            i++;
        }

        if(bin_ranges.empty()){
            averageInterbinSize = -1;
        }
        else{
            averageInterbinSize = abs(bin_ranges[0].first - bin_ranges[bin_ranges.size() - 1].second) / (double)bin_ranges.size();
        }

        h_tot = 0;

        num_steps = 0;
        exp_regime = true;
    }

public:
    //!
    //! \brief update_increment is called after new points have been generated and accepted(or not) in the WL algo.
    //! it updates the increment by which the (log) density is increased when a new point is generated in a given bin.
    //!
    virtual Snapshot_ptr update_increment(){
        bool reset_histo = false;
        if(mParams.one_over_t_algo == Initial_Parameters::One_Over_t_Policy::One_Over_t_Deterministic)
            exp_regime = false;

        if(mParams.flat_histogram_policy == Initial_Parameters::Flat_Histogram_Policy::Exponential_Rate){
            mParams.flat_histogram_threshold = std::min(0.999,std::pow(increment, mParams.histogram_rate));
        }
        if(mParams.flat_histogram_policy == Initial_Parameters::Flat_Histogram_Policy::Polynomial_Rate){
            mParams.flat_histogram_threshold = std::min(0.999,std::pow(std::exp(increment)-1, mParams.histogram_rate));
        }
        if(mParams.flat_histogram_policy == Initial_Parameters::Flat_Histogram_Policy::Custom){
            mParams.flat_histogram_threshold = std::min(0.999,mParams.custom_threshold(gamma_index,increment,bin_ranges.size()));
        }

        if(exp_regime){
            if(num_steps% mParams.histo_check_frequency == 0){
                if(flat_hist()){

                    std::cout << "flat histogram reached, gamma_index " << gamma_index << " increment " << increment
                              << " threshold " << mParams.flat_histogram_threshold << " exp increment " << std::exp(increment) << std::endl;

                    gamma_index++;
                    if(mParams.density_updater_type == 1){
                        increment = log(1+gamma(gamma_index));
                    }
                    if(mParams.density_updater_type == 2){
                        increment = increment/2.;
                    }

                    if(mParams.one_over_t_algo == Initial_Parameters::One_Over_t_Policy::One_Over_t_Switch)
                    {
                        if(increment < gamma(num_steps)){// && gamma_index > 10){
                            exp_regime = false;
                            increment = gamma(num_steps);
                            std::cerr << "leaving exponential regime" << increment <<  std::endl;
                            //char a;
                            //std::cin >> a;
                        }
                    }
                    reset_histogram();
                    reset_histo = true;
                }
            }
        }
        else{
            increment = gamma(num_steps);
            //std::cout << num_steps << "   " << increment << std::endl;
            //increment = 1./(num_steps+1);
        }
        num_steps++;
        if(mParams.save_events && exp_regime && reset_histo){
            return std::move(create_snapshot());
        }
        else{
            return Snapshot_ptr(nullptr);
        }
    }

    virtual void reset_increment(){
        exp_regime = true;
        increment = mParams.gamma_0;
        gamma_index = 0;
    }

    //!
    //! \brief update_densities updates the density vector when a new point is sampled by the WL algorithm.
    //! \param newPt
    //!
    void update_densities(const Bin_index& index){
        update_density(get_density(index));
    }


    virtual void display_state(){
        //in default, we do nothing, we just display some debug info
        boost::multiprecision::mpfr_float max = 0;
        std::vector<boost::multiprecision::mpfr_float> log_theta(bin_properties.size());
        for(int i = 0; i < bin_properties.size(); i++){
            log_theta[i] = boost::multiprecision::mpfr_float(bin_properties[i].density);
        }

        //rescaling so that we don't get infinity
        for (int i = 0; i < bin_properties.size(); i++){
            if(max < log_theta[i]) max = log_theta[i];
        }

        boost::multiprecision::mpfr_float tot = 0;
        for (int i = 0; i < bin_properties.size(); i++){
            tot = tot + boost::multiprecision::exp(log_theta[i] - max);
        }

        std::cerr << "bins " << std::endl;
        for (unsigned int i = 0; i < bin_properties.size(); i++){
            std::cout << boost::multiprecision::exp(log_theta[i] - max) / tot / (bin_ranges[i].second - bin_ranges[i].first) << "   [" << bin_ranges[i].first
                      << "," << bin_ranges[i].second << "] " << bin_properties[i].density << " " << bin_properties[i].histo << " " << i <<std::endl;
        }
        std::cout << "gamma index " << gamma_index << "  num steps " << num_steps << " exp regime " << exp_regime << std::endl;
    }


    //!
    //! \brief point_not_in_bin point_not_in_bin is called when a point is sampled in a not already existing bin. It should handle
    //! the creation of a new bin if supported. This should be modified to initialize Custom_per_bin_stats at propers values if needed.
    //! \param energy
    //! \return false is returned if this case is not supported. WL algorithm should then quit gracefully.
    //!
    std::pair<bool,Snapshot_ptr> energy_out_of_range(const DS_conformation& conf){
        if(mParams.accept_new_bins){
            std::list<Bin_energy_range> bins_to_add = get_new_bins_ranges(conf.energy);
            for (Bin_energy_range & bin : bins_to_add) {
                add_bin(bin);
            }
            if(mParams.save_events){
                return {true,std::move(create_snapshot())};
            }
            else{
                return {true,Snapshot_ptr(nullptr)};
            }
            //saver.save_snapshot(create_snapshot());
            //return true;
        }
        else{
            return {false,Snapshot_ptr(nullptr)};
        }
    }

    //!
    //! \brief update_histogram is called when a new point is sampled. It should be used to store some statistics
    //! on how the algorithm is working, which might be later used in update_parameters()
    //! \param oldpt previous point in the algorithm
    //! \param newpt point sampled by the Point_generator
    //! \param accepted is the new point accepted after the metropolis test
    //!
    void update_histogram(const DS_conformation& newpt,const DS_conformation& oldpt,const bool& accepted,const bool& boundary_check){
        if(accepted){
            bin_properties[newpt.bin_index].histo++;
        }
        else{
            bin_properties[oldpt.bin_index].histo++;
        }
        h_tot++;
    }

    //!
    //! \brief get_density returns the density of a point
    //! \param pt
    //! \return
    //!
    double& get_density(const Bin_index& index){
        return bin_properties[index].density;
    }

    //!
    //! \brief get_bin_index_from_energy finds the bin containing the energy e
    //! \param e
    //! \return return a Bin_index describing the bin contatining energy e. If no bin contains e, an invalid bin is returned (here -1)
    //!
    Bin_index get_bin_index_from_energy(const double& e){
        return get_bin_index_from_energy(e,bin_ranges[0].first,0);
    }

    //!
    //! \brief get_bin_index_from_energy should uses that the point previously sampled should be in a bin close to
    //! the new newly sampled point
    //! \param e new energy
    //! \param e1 previous energy
    //! \param i1 previous bin
    //! \return
    //!
    Bin_index get_bin_index_from_energy(const double& e,const double& e1,const Bin_index& i1){
        if(bin_ranges.empty()) return -1;

        int i = i1 - (e - e1) / averageInterbinSize;
        if (i >= 0 && i < bin_ranges.size()){
            if (bin_ranges[i].first > e){
                for (int j = i-1; j >= 0; j--){
                    if (bin_ranges[j].first <= e){
                        if (bin_ranges[j].second > e)
                            return j;
                        else{
                            //std::cout << "missing bin!";
                            return -1;
                        }
                    }
                }
            }
            else{
                for (unsigned int j = i; j < bin_ranges.size(); j++){
                    if (bin_ranges[j].second > e){
                        if (bin_ranges[j].first <= e)
                            return j;
                        else{
                            //std::cout << "missing bin!";
                            return -1;
                        }
                    }
                }
            }
        }
        else{
            for (unsigned int j = 0; j < bin_ranges.size(); j++){
                if (bin_ranges[j].first <= e && bin_ranges[j].second > e)
                    return j;
            }
        }
        std::cout << "missing bin!";
        return -1;
    }

    //!
    //! \brief is_bin_index_valid checks if a Bin_index is valid.
    //! \param index
    //! \return
    //!
    bool is_energy_in_range(const DS_conformation& conf){
        return conf.bin_index >=0 ;
    }

    bool is_bin_index_valid(Bin_index index){
        return index >=0;
    }

    unsigned int get_number_of_bins(){
        return bin_ranges.size();
    }

    virtual Snapshot_ptr create_snapshot(){

        Snapshot_ptr snap = std::unique_ptr<DS_snapshot>(new DS_snapshot);
        snap->bin_ranges = bin_ranges;
        snap->bin_properties = bin_properties;
        snap->increment = increment;
        snap->gamma_index = gamma_index;
        snap->exp_regime = exp_regime;
        snap->num_steps = num_steps;
        snap->averageInterbinSize = averageInterbinSize;
        return snap;
    }


    virtual void restore_state(const DS_snapshot* snap){
        bin_ranges = snap->bin_ranges;
        bin_properties = snap->bin_properties;
        increment = snap->increment;
        gamma_index = snap->gamma_index;
        exp_regime = snap->exp_regime;
        num_steps = snap->num_steps;
        averageInterbinSize = snap->averageInterbinSize;
        /*snap->bin_properties = bin_properties;
        snap->increment = increment;
        snap->gamma_index = gamma_index;
        snap->exp_regime = exp_regime;
        snap->num_steps = num_steps;*/
    }

    Initial_Parameters get_params() const {
        return mParams;
    }

    /*Snapshot_Saver& get_snapshot_saver(){
        return saver;
    }*/

    /*void save_snapshot(bool final_result){
        if(final_result){
            saver.save_snapshot(create_snapshot());
        }
        else{
            //saving results every save_frequency steps
            if(mParams.save_type == DoS_save_frequency_type::Normal_scale){
                if (num_steps % mParams.save_frequency == 0){
                    saver.save_snapshot(create_snapshot());
                }
            }
            if(mParams.save_type == DoS_save_frequency_type::Log_scale){
                if(num_steps == next_save_point){
                    next_save_point = next_save_point * mParams.save_frequency;
                    saver.save_snapshot(create_snapshot());
                }
            }
        }
    }*/


public:
    std::vector<Bin_energy_range> bin_ranges;
    std::vector<Bin_properties>   bin_properties;


protected:

    Initial_Parameters mParams;

    double averageInterbinSize;

    //===============================================================================================
    //flat histogram specific variables
    //===============================================================================================
    uint64_t h_tot;

public:
    //===============================================================================================
    //increment specific variables
    //===============================================================================================
    double increment;
    int gamma_index; // number of times the learning rate got updated;
    //double num_steps;

    uint64_t num_steps;
    bool exp_regime;


protected:

    double gamma(unsigned int n){
        return mParams.gamma_0 * std::pow((n+1.)/bin_ranges.size(),mParams.learning_rate);
        //return 1./(double)n;
    }

    void reset_gamma(){
        if(mParams.increment_type == 1){
            increment = log(1+gamma(1));
        }
        if(mParams.increment_type == 2){
            increment = gamma(1);
        }
        //std::cout << increment << std::endl;
        gamma_index = 1;
    }

    void update_density(double& density){
        density += increment;
    }

    double get_gamma(){return gamma(gamma_index);}

    double get_gamma_index(){return gamma_index;}

    virtual void reset_histogram(){
        for(int i = 0; i < bin_properties.size();i++){
            bin_properties[i].histo = 0;
        }
        h_tot = 0;
    }


    virtual std::list<Bin_energy_range> get_new_bins_ranges(const double& energy){
        std::cout << "creating new bins for energy " << energy << " " << mParams.new_bins_size << std::endl;
        double target_bin_size = mParams.new_bins_size;

        std::list<Bin_energy_range> new_intervals;

        if (bin_ranges.empty()){
            new_intervals.push_back({ energy - target_bin_size / 2.,
                                      energy + target_bin_size / 2. });
            return new_intervals;
        }

        if (energy < bin_ranges[0].first){
            double q = bin_ranges[0].first - energy;
            q = q / target_bin_size;
            q = (int)q + 1;

            if (mParams.energy_levels_continuous){
                for (unsigned int i = 1; i <= q; i++){
                    Bin_energy_range new_int = { bin_ranges[0].first - i*target_bin_size,
                                                 bin_ranges[0].first - (i - 1) *target_bin_size };
                    new_intervals.push_back(new_int);
                }
            }
            else{
                Bin_energy_range new_int = { bin_ranges[0].first - q*target_bin_size,
                                             bin_ranges[0].first - (q - 1) *target_bin_size };
                new_intervals.push_back(new_int);
            }
            return new_intervals;
        }

        if (energy > bin_ranges[bin_ranges.size() - 1].second){
            //TODO
            double q = energy - bin_ranges[bin_ranges.size() - 1].second;
            q = q / target_bin_size;
            q = (int)q;

            if (mParams.energy_levels_continuous){
                for (unsigned int i = 0; i <= q; i++){
                    Bin_energy_range new_int = { bin_ranges[bin_ranges.size() - 1].second + i*target_bin_size,
                                                 bin_ranges[bin_ranges.size() - 1].second + (i+1) *target_bin_size };
                    new_intervals.push_back(new_int);
                }
            }
            else{
                new_intervals.push_back({ bin_ranges[bin_ranges.size() - 1].second + q*target_bin_size,
                                          bin_ranges[bin_ranges.size() - 1].second + (q + 1)*target_bin_size });
            }

            return new_intervals;
        }


        //If the energy is not outside of the energy range already covered by the bins, then there is a problem!
        if (mParams.energy_levels_continuous){
            std::cerr << "error: bins are not continuous!" << std::endl;
            return new_intervals;
        }

        for (unsigned i = 0; i < bin_ranges.size(); i++){
            if (energy < bin_ranges[i].first){
                double q = bin_ranges[i-1].first - energy;
                q = q / target_bin_size;
                q = (int)q;
                Bin_energy_range new_int = std::make_pair(bin_ranges[i-1].first - q*target_bin_size,
                        bin_ranges[i-1].first - (q - 1) *target_bin_size);

                new_intervals.push_back(new_int);
                return new_intervals;
            }
        }

        std::cerr << "something strange happened in get_bin_ranges..." << std::endl;
        return new_intervals;
    }

    //!
    //! \brief add_bin is a helper function which add a bin to the bin vector/ properties vector
    //! \param bin
    //! \return
    //!
    Bin_index add_bin(Bin_energy_range bin){

        Bin_properties newProp;
        newProp.density = 0;
        newProp.histo = 0;

        for (unsigned i = 0; i < bin_ranges.size(); i++){
            if (bin.first < bin_ranges[i].first){
                bin_ranges.insert(bin_ranges.begin() + i, bin);
                bin_properties.insert(bin_properties.begin() + i,newProp);

                return i;
            }
        }

        bin_ranges.push_back(bin);
        bin_properties.push_back(newProp);

        averageInterbinSize = abs(bin_ranges[0].first - bin_ranges[bin_ranges.size() - 1].second) / (double)bin_ranges.size();

        return bin_ranges.size()-1;
    }


    virtual bool flat_hist() const{
        double avg = 0;
        /*for (int i = 0; i < histo.size(); i++){
             *	avg += histo[i];
    }*/
        avg = h_tot / (double)bin_properties.size();//avg / (double)histo.size();


        //std::cout << "avg: " << avg << std::endl;
        /*if (gamma_index <= 3){
                    uint64_t tot = 0;
                    for (unsigned int i = 0; i < bin_properties.size(); i++){
                            tot+=bin_properties[i].histo;
                    }
                    std::cout << "tot " << tot<<std::endl;
                    if ( tot < 100000)
                        return false;
                    for (unsigned int i = 0; i < bin_properties.size(); i++){
                            if ((double)bin_properties[i].histo / avg < 0.2){
                                    std::cout << (double)bin_properties[i].histo / avg << "\n";
                                    return false;
                            }
                    }
                    return true;
            }*/

        double current_threshold = mParams.flat_histogram_threshold;// / std::pow(1.414, gamma_index);
        if(mParams.flat_histogram_threshold >= 0 ){
            for (unsigned int i = 0; i < bin_properties.size(); i++){
                if ((double)bin_properties[i].histo / avg < 1 - current_threshold){
                    return false;
                }
            }
            return true;
        }
        else{
            std::cerr << "invalid flat histogram thresold: " <<mParams.flat_histogram_threshold << std::endl;
            return false;
        }
    }
};



//========================================================================================================================================================================
//========================================================================================================================================================================
//========================================================================================================================================================================
//========================================================================================================================================================================
//========================================================================================================================================================================
//========================================================================================================================================================================
//===========================================================  adaptative version of Wang Landau  ========================================================================


//!
//! \brief The Bin_properties struct defines which properties are stored per bin.
//! by default, the density and the histogram, plus some custom user-defined stats.
//!
class Bin_properties_Adaptative : public Bin_properties_Default{
public:

    Bin_properties_Adaptative():rw_radius(rw_default_radius){}
    uint64_t rw_up = 0;
    uint64_t rw_same = 0;
    uint64_t rw_down = 0;
    uint64_t rw_out_of_domain = 0;

    uint64_t rw_one_down = 0;

    uint64_t half_hist_down = 0;
    uint64_t half_hist_up = 0;

    double rw_radius;
    static double rw_default_radius;

    double radius_modification_up = 2;
    double radius_modification_down = 2;

    bool radius_reduced = false;
    bool radius_increased = false;

    uint64_t sucess = 0;
    uint64_t failure = 0;


    uint64_t sucess_same = 0;
    uint64_t failure_same = 0;

    uint64_t sucess_up = 0;
    uint64_t failure_up = 0;

    uint64_t sucess_down = 0;
    uint64_t failure_down = 0;

    uint64_t num_intervals = 0;
    uint64_t tot_stats = 0;

    uint64_t accepted_same = 0;
    uint64_t rejected_same = 0;

    uint64_t accepted_up = 0;
    uint64_t rejected_up = 0;

    uint64_t accepted_down = 0;
    uint64_t rejected_down = 0;


    uint64_t num_interval_down = 0;
    uint64_t num_interval_up = 0;

    //cone stuff
    bool use_cone = false;
    Cone_Distribution<double*> cone_distribution;

    double metropolis_correction = 0;

    uint64_t num_accepted = 0;

    double cone_down_metropolis = 0;
    uint64_t num_cone_down = 0;


    //energy average inside the bin, used for improving accuracy of integral computation,
    //see Obviating the bin width effect of the 1/talgorithm formultidimensional numerical integration
    double energy_average = 0;
    double energy_average_num_pts = 0;

    //when determining which cone to use
    bool search_best_cone = false;
    std::array<uint64_t,10> cones_trials_sucess_up = {0,0,0,0,0,0,0,0,0,0};
    std::array<uint64_t,10> cones_trials_sucess_down = {0,0,0,0,0,0,0,0,0,0};
    std::array<uint64_t,10> cones_trials_number = {0,0,0,0,0,0,0,0,0,0};
    std::array<Cone_Distribution<double*>,10> cone_distribution_search;
};

double Bin_properties_Adaptative::rw_default_radius = 1;

//forward declaration so that the Wang Landau main class can be friend with this one
template<class Physical_System,   int NumCores>
class T_Wang_Landau_2_Adaptative;

template<class Physical_System,   int NumCores>
class T_Wang_Landau_2_Adaptative_Grad;

template<class Physical_System,  int NumCores, class WL_DS>
class T_Wang_Landau_2_Adaptative_Hess;


template<class Physical_System,   int NumCores>
class T_Wang_Landau_2_Adaptative_Convex;


template <class Conformation>
class T_WL_Data_Structure_Adaptative : public T_WL_Data_Structure_Default<Conformation,Bin_properties_Adaptative>{
public:

    //not perfect but well
    template<class Physical_System,
             int NumCores>
    friend class T_Wang_Landau_2_Adaptative;
    template<class Physical_System,
             int NumCores>
    friend class T_Wang_Landau_2_Adaptative_Grad;
    template<class Physical_System,
             int NumCores,
             class WL_DS>
    friend class T_Wang_Landau_2_Adaptative_Hess;

    template<class Physical_System,
             int NumCores>
    friend class T_Wang_Landau_2_Adaptative_Convex;

    typedef T_WL_Data_Structure_Adaptative<Conformation> Self;
    typedef T_WL_Data_Structure_Default<Conformation,Bin_properties_Adaptative> Base;

    typedef typename Base::DS_conformation DS_conformation;
    //typedef typename Base::Bin_index Bin_index;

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

    T_WL_Data_Structure_Adaptative(){}

    T_WL_Data_Structure_Adaptative(Initial_Parameters parameters):
        mParams_adaptive(parameters),
        Base(parameters.base_ds_params)
    {
    }


    void update_histogram(const DS_conformation& newpt,const DS_conformation& oldpt,const bool& accepted,const bool& boundary_check){
        Base::update_histogram(newpt,oldpt,accepted,boundary_check);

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

    /*bool update_increment(){
        bool reset_histo = Base::update_increment();
        if(reset_histo){

        }
        return reset_histo;
    }*/


protected:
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




#endif
