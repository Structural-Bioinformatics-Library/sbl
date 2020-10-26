#ifndef WL_data_structure_internal_HPP
#define WL_data_structure_internal_HPP

#include <iostream>
#include <map>
#include <random>
#include <vector>
#include <array>
#include <list>
#include <functional>
#include <fstream>
#include <unordered_map>


//TODO:have a define which remove boost multiprecision
#include <boost/multiprecision/mpfi.hpp>
#include <boost/multiprecision/mpfr.hpp>


namespace SBL{
namespace GT{


struct Bin_properties_Internal;
template <class Conformation> struct T_DS_conformation;
template <class Bin_properties> class T_DS_snapshot_default;
template <class Conformation,class Bin_properties,template<class>class DS_snapshot_>
class T_WL_Data_Structure_Internal;
class WL_stats_serializer;

typedef std::pair<double, double> Bin_energy_range;




//!
//! \brief The Bin_properties struct defines which properties are stored per bin.
//! by default, the density and the histogram, plus some custom user-defined stats.
//!
struct Bin_properties_Internal{
    double density = 0;
    uint64_t histo = 0;

    std::unordered_map<int,std::pair<uint64_t,uint64_t>> rw_connectivity;
    uint64_t rw_trials;
};

typedef int Bin_index;


//!
//! \brief This class contains a conformation from the physical system, to
//! which we append information on the energy and the bin index
//!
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

//!
//! \brief A class storing the main pieces of information, at a given time stamp in the course of the algorithm
//!
template <class Bin_properties>
class T_DS_snapshot_default{
public:
    std::vector<Bin_energy_range> bin_ranges;
    std::vector<Bin_properties>   bin_properties;
  // 
    double increment; // increment in log scale, whence additive. two cases: exponential regime, then 1/t  rule
    int gamma_index;  // num of times the flat histo has been reached
  
    uint64_t num_steps;
    bool exp_regime;

    double averageInterbinSize;

    uint64_t num_steps_mixing = 0;
    uint64_t num_mixing = 0;
    std::vector<std::pair<uint64_t,uint64_t>> climbs; // for a climb: time begin, time end
    std::vector<std::pair<uint64_t,uint64_t>> descents;// for a descent: time begin, time end
};

//!
//! \brief bin management: main data structure used by Wang_landau algorithm
//! * manages  bins (creation, index of bin for point, etc)
//! * handles the flat histogram  or 1/t policy
//! * performs the DoS update for a new point
//! * records all relevant stats

template <class Conformation,class Bin_properties = Bin_properties_Internal,template<class>class DS_snapshot_ = T_DS_snapshot_default>//,class Snapshot_Saver>
class T_WL_Data_Structure_Internal{
public:
    typedef T_DS_conformation<Conformation> DS_conformation;
    using DS_snapshot = DS_snapshot_<Bin_properties>;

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
    T_WL_Data_Structure_Internal(){}

    T_WL_Data_Structure_Internal(Initial_Parameters parameters)://,std::array<Point_Generator*,num_generators> generators):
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
    //! \param index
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
    //! \brief energy_out_of_range is called when a point is sampled in a not already existing bin. It should handle
    //! the creation of a new bin if supported. This should be modified to initialize Custom_per_bin_stats at propers values if needed.
    //! \param conf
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
    //! \param boundary_check is the result of the boundary check
    //!
    void update_histogram(const DS_conformation& newpt,const DS_conformation& oldpt,const bool& accepted,const bool& boundary_check){
        if(accepted){
            bin_properties[newpt.bin_index].histo++;
        }
        else{
            bin_properties[oldpt.bin_index].histo++;
        }
        h_tot++;

        bin_properties[oldpt.bin_index].rw_trials++;
        if(boundary_check){
            if(bin_properties[oldpt.bin_index].rw_connectivity.find(newpt.bin_index) != bin_properties[oldpt.bin_index].rw_connectivity.end()){
                bin_properties[oldpt.bin_index].rw_connectivity[newpt.bin_index].first++;
                bin_properties[oldpt.bin_index].rw_connectivity[newpt.bin_index].second += accepted;
            }
            else{
                bin_properties[oldpt.bin_index].rw_connectivity[newpt.bin_index] = {1,accepted};
            }
        }
        else{
            if(bin_properties[oldpt.bin_index].rw_connectivity.find(-1) != bin_properties[oldpt.bin_index].rw_connectivity.end()){
                bin_properties[oldpt.bin_index].rw_connectivity[-1].first++;
                bin_properties[oldpt.bin_index].rw_connectivity[-1].second += accepted;
            }
            else{
                bin_properties[oldpt.bin_index].rw_connectivity[-1] = {1,accepted};
            }
        }

        if(oldpt.bin_index == bin_properties.size()-1){
            if(is_climbing){
                climbs[climbs.size()-1].second = num_steps;
                is_climbing = false;
            }
            if(!is_descending){
                descents.push_back({num_steps,0});
                is_descending = true;
            }
        }
        if(oldpt.bin_index == 0){
            if(is_descending){
                descents[descents.size()-1].second = num_steps;
                is_descending = false;
            }
            if(!is_climbing){
                climbs.push_back({num_steps,0});
                is_climbing = true;
            }
        }

    }

    //!
    //! \brief get_density returns the density of a point
    //! \param index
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
    //! \brief is_energy_in_range checks if a Bin_index is valid.
    //! \param conf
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
        snap->climbs = climbs;
        snap->descents = descents;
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
    }

    Initial_Parameters get_params() const {
        return mParams;
    }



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

    std::vector<std::pair<uint64_t,uint64_t>> climbs;
    std::vector<std::pair<uint64_t,uint64_t>> descents;
    bool is_climbing = false;
    bool is_descending = false;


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
        avg = h_tot / (double)bin_properties.size();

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


//!
//! \brief Helper class which stores into files:
//! * the DoS
//! * the connectivity info to build the ATM matrices
class WL_stats_serializer{
public:

    bool save_connectivity(std::string fileName,const auto& snap){

        std::ofstream connectivity_file;
        connectivity_file.open (fileName);
        for(int i =0; i< snap.ds_snapshot.bin_properties.size();i++){
            connectivity_file << snap.ds_snapshot.bin_ranges[i].first << " " << snap.ds_snapshot.bin_ranges[i].second
                              << " " << snap.ds_snapshot.bin_properties[i].rw_trials << " ";
            for(auto& c : snap.ds_snapshot.bin_properties[i].rw_connectivity){
                connectivity_file << c.first << " " << c.second.first << " " << c.second.second << " ";
            }
            connectivity_file << std::endl;
        }
        connectivity_file.close();
        return true;
    }

    bool save_histogram(std::string fileName,const auto& snap){

        std::ofstream file;
        file.open (fileName);

        boost::multiprecision::mpfr_float max = 0;
        std::vector<boost::multiprecision::mpfr_float> log_theta(snap.ds_snapshot.bin_properties.size());
        for(int i = 0; i < snap.ds_snapshot.bin_properties.size(); i++){
            log_theta[i] = boost::multiprecision::mpfr_float(snap.ds_snapshot.bin_properties[i].density);
        }

        //rescaling so that we don't get infinity
        for (int i = 0; i < snap.ds_snapshot.bin_properties.size(); i++){
            if(max < log_theta[i]) max = log_theta[i];
        }

        boost::multiprecision::mpfr_float tot = 0;
        for (int i = 0; i < snap.ds_snapshot.bin_properties.size(); i++){
            tot = tot + boost::multiprecision::exp(log_theta[i] - max);
        }

        boost::multiprecision::mpfr_float integral_res = 0;
        //boost::multiprecision::mpfr_float error = 0;
        for(int i = 0; i < snap.ds_snapshot.bin_properties.size();i++){
            double bin_up = snap.ds_snapshot.bin_ranges[i].second;
            double bin_down = snap.ds_snapshot.bin_ranges[i].first;
            boost::multiprecision::mpfr_float estimated = boost::multiprecision::exp(log_theta[i] - max) / tot;
            file << bin_down << " " << bin_up << " " << estimated.convert_to<double>() << std::endl;
        }

        file.close();
        return true;
    }

    std::vector<std::pair<Bin_energy_range,boost::multiprecision::mpfr_float>> get_histogram(const auto& snap){

        std::vector<std::pair<Bin_energy_range,boost::multiprecision::mpfr_float>> histogram;
        histogram.resize(snap.ds_snapshot.bin_properties.size());

        boost::multiprecision::mpfr_float max = 0;
        std::vector<boost::multiprecision::mpfr_float> log_theta(snap.ds_snapshot.bin_properties.size());
        for(int i = 0; i < snap.ds_snapshot.bin_properties.size(); i++){
            log_theta[i] = boost::multiprecision::mpfr_float(snap.ds_snapshot.bin_properties[i].density);
        }

        //rescaling so that we don't get infinity
        for (int i = 0; i < snap.ds_snapshot.bin_properties.size(); i++){
            if(max < log_theta[i]) max = log_theta[i];
        }

        boost::multiprecision::mpfr_float tot = 0;
        for (int i = 0; i < snap.ds_snapshot.bin_properties.size(); i++){
            tot = tot + boost::multiprecision::exp(log_theta[i] - max);
        }

        boost::multiprecision::mpfr_float integral_res = 0;
        //boost::multiprecision::mpfr_float error = 0;
        for(int i = 0; i < snap.ds_snapshot.bin_properties.size();i++){
            double bin_up = snap.ds_snapshot.bin_ranges[i].second;
            double bin_down = snap.ds_snapshot.bin_ranges[i].first;
            boost::multiprecision::mpfr_float estimated = boost::multiprecision::exp(log_theta[i] - max) / tot;
            histogram[i] = {{bin_down,bin_up},estimated};
        }

        return histogram;
    }


    bool save_climbs(std::string fileName,const auto& snap){

        std::ofstream climbs_file;
        climbs_file.open (fileName);
        for(auto c: snap.ds_snapshot.climbs){
            if(c.second > 0)
                climbs_file << c.first << " " << c.second << std::endl;
        }
        climbs_file.close();
        return true;
    }

    bool save_descents(std::string fileName,const auto& snap){

        std::ofstream descents_file;
        descents_file.open (fileName);
        for(auto c: snap.ds_snapshot.descents){
            if(c.second > 0)
                descents_file << c.first << " " << c.second << std::endl;
        }
        descents_file.close();
        return true;
    }
};

}//end namespace GT

}//end namespace SBL
#endif
