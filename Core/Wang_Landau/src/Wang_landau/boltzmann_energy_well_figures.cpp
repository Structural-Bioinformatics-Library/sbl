#include <iostream>
#include <random>
#include <vector>
#include <list>
#include <chrono>
#include <fstream>
#include <string>
#include <sstream>

//#include "WL.hpp"
//#include "Spin_systems.hpp"

//#include "NDexample.hpp"
//#include "Darting_example.hpp"
//#include "WL_ref.h"


//#include <SBL/CSB/Adaptative_Move_Set.hpp>
//#include <SBL/CSB/surface_move_set.hpp>
//#include <SBL/CSB/curvature_move_set.h>

//#include "2Dexample.h"

//#include "WL_density_of_states_updater.hpp"

//#include <SBL/CSB/WL_v2.hpp>
//#include <SBL/CSB/WL_MS.hpp>
//#include <SBL/CSB/Gradient_Move_Set.hpp>
//#include <SBL/CSB/Composition_Move_Set.hpp>
//#include <SBL/CSB/Darting_Move_Set.hpp>
#include "WL_simulation.hpp"
//#include <SBL/CSB/WL_XML_Serializer.hpp>

//#include "BLN69_example.hpp"

#include "boost/program_options.hpp"
#include <boost/format.hpp>
#include <boost/archive/xml_iarchive.hpp>
#include <boost/archive/xml_oarchive.hpp>
#include <boost/serialization/vector.hpp>
#include <boost/numeric/interval.hpp>
#include <boost/circular_buffer.hpp>

#include <Eigen/Eigen>


#include <omp.h>

//DEBUG
//#include "SFML/Graphics.hpp"
//#include <SFML/Window.hpp>

#include <iostream>
#include <fstream>





/*struct Parameters{
    uint64_t num_steps;
    int num_repeats;
    int dim;
    int use_cone;
    int allow_split;
    double proba_cone;
    double proba_gaussian;
    double flat_hist;
    double gaussian_sigma;
    std::string output_names;
    double T;

    std::string get_filename(){
        return output_names + "Boltzmann_potential_well_dim_" + std::to_string(dim) + "_use_cone_" + std::to_string(use_cone)
                + "_allow_split_" + std::to_string(allow_split) + "_proba_cone_" + std::to_string(proba_cone)
                + "_proba_gaussian_" + std::to_string(proba_gaussian) + "_sigma_" + std::to_string(gaussian_sigma)
                + "_flat_hist_" + std::to_string(flat_hist)
                + "_T_" + std::to_string(T) + ".txt";
    }
};


class Gaussian_Simulation{
public:

    Gaussian_Simulation(Parameters params):
        dimension(params.dim),
        use_cone(params.use_cone),
        allow_splitting(params.allow_split),
        proba_cone(params.proba_cone),
        proba_exploration(params.proba_gaussian),
        gaussian_sigma(params.gaussian_sigma),
        adaptative(false),
        flat_hist(params.flat_hist),
        filename(params.get_filename()),
        T(params.T)
    {}


    class Physical_System{
    public:

        class Conformation{
        public:
            typedef std::vector<double> Data_Type;
            typedef double Float_Type;

        public:
            std::vector<double> data;
            std::vector<double> grad;

        public:
            double energy;
            double boltz_density;

        public:
            double get_energy() const {return energy;}
            std::vector<double>& get_data(){return data;}
            const std::vector<double>& get_data()const{return data;}

            std::vector<double>& get_grad(){return grad;}
            const std::vector<double>& get_grad()const {return grad;}

            double* get_grad_as_C_array(){return grad.data();}

        };

        struct Initial_Parameters{
            int dimension = 0;
            double sigma = std::sqrt(0.4);
            double T = 0.1;
        };

    public:

        Physical_System(Initial_Parameters params):
            dim(params.dimension),sigma(params.sigma),T(params.T)
        {
        }

        void compute_energy(Conformation* conf){
            double r2 = 0;
            for(int i = 0 ; i < conf->data.size(); i++){
                r2+= std::pow(conf->data[i],2);
            }

            double renorm = 1;//./std::pow(2*M_PI*sigma*sigma,dim/2.);

            conf->energy = r2;//renorm * std::exp(-r2/2/sigma/sigma);
            //std::cout << conf->energy << " ";

            for(int i = 0 ; i < conf->data.size(); i++){
                conf->grad[i] = 2*conf->data[i];//renorm * std::exp(-r2/2/sigma/sigma) * (-conf->data[i]/sigma/sigma);
            }

            conf->boltz_density = std::exp(-conf->energy/kb/T);
        }

        virtual bool check_boundary_condition_fast(const Conformation* const pt) final{
            return std::sqrt(pt->energy) < 1;

            return true;
        }

        virtual bool check_boundary_condition_slow(const Conformation* const pt) final{
            return true;
        }

        virtual void get_starting_sample(Conformation* conf) final{

            conf->get_data().resize(dim);
            conf->get_grad().resize(dim);
            for(int i =0;i<dim;i++){
                conf->get_data()[i] = 0;
            }
            conf->get_data()[0] = 0;
            compute_energy(conf);
        }

        //density in A / density in B
        double ratio_density(Conformation* A,Conformation* B){//Conformation* A,Conformation* B){

            //double T = 10;
            //double kb = 1;

            return std::exp((B->energy - A->energy)/kb/T);
        }

        unsigned int get_dimension(){
            return dim;

        }

        int dim;
        double sigma;
        double T = 100000000000;//0.1;
        //double T = 0.1;
        double kb = 1;
    };


    class Move_Set_Selector{
    public:
        std::array<double,2> operator()(auto* const startingConf, auto* const newConformation,
                        auto& move_params, auto* physical_system) const{
            std::array<double,2> selector;
            selector[0] = 0.5;
            selector[1] = 0.5;
            return selector;
        }
    };

    using Move_Set_Traits = Gradient_Move_Set_Traits;//Composition_Move_Set_Traits_WL<Move_Set_Selector,Gradient_Move_Set_Traits,Gradient_Move_Set_Traits>;


    template <class Move_Set_Controller_Data>
    class Bin_properties_Integration : public Bin_properties_MS<Move_Set_Controller_Data>{
    public:
        double f_accumulate = 0;
        uint64_t num_f_eval = 0;
    };


    template<class Bin_properties>
    class DS_snapshot_custom : public DS_snapshot_default<Bin_properties>{
    public:
        uint64_t num_steps_mixing = 0;
        uint64_t num_mixing = 0;
        boost::circular_buffer<int> points_history;
        std::vector<std::pair<uint64_t,uint64_t>> climbs;
        std::vector<std::pair<uint64_t,uint64_t>> descents;
    };

    class custom_DS: public T_WL_Data_Structure_MS<typename Physical_System::Conformation,
            typename Move_Set_Traits::template Controller<typename Physical_System::Conformation>,Bin_properties_Integration,DS_snapshot_custom>{

    public:
        using Base = T_WL_Data_Structure_MS<typename Physical_System::Conformation,
        typename Move_Set_Traits::template Controller<typename Physical_System::Conformation>,Bin_properties_Integration,DS_snapshot_custom>;

        using Base::DS_Interface;
        using Base::DS_snapshot;

        using Base::T_WL_Data_Structure_MS;

        double f(const Base::DS_conformation& x){
            return 1./x.pt->boltz_density;
        }

        void update_histogram(const Base::DS_conformation& newpt,const Base::DS_conformation& oldpt,const bool& accepted,const bool& boundary_check, auto& move_stats,
                              auto& controller){
            Base::update_histogram(newpt,oldpt,accepted,boundary_check,move_stats,controller);

            if(accepted){
                Base::bin_properties[newpt.bin_index].f_accumulate += f(newpt);
                Base::bin_properties[newpt.bin_index].num_f_eval++;
            }
            else{
                Base::bin_properties[oldpt.bin_index].f_accumulate += f(oldpt);
                Base::bin_properties[oldpt.bin_index].num_f_eval++;
            }

            if(is_mixing){
                num_steps_mixing++;
                if(oldpt.bin_index == 0){
                    is_mixing = false;
                    num_mixing++;
                }
            }
            else{
                if(oldpt.bin_index == Base::bin_properties.size()-1){
                    is_mixing = true;
                }
            }
            if(oldpt.bin_index == Base::bin_properties.size()-1){
                if(is_climbing){
                    climbs[climbs.size()-1].second = Base::num_steps;
                    is_climbing = false;
                }
                if(!is_descending){
                    descents.push_back({Base::num_steps,0});
                    is_descending = true;
                }
            }
            if(oldpt.bin_index == 0){
                if(is_descending){
                    descents[descents.size()-1].second = Base::num_steps;
                    is_descending = false;
                }
                if(!is_climbing){
                    climbs.push_back({Base::num_steps,0});
                    is_climbing = true;
                }
            }
            points_history.push_back(oldpt.bin_index);
        }

        virtual Snapshot_ptr create_snapshot(){

            Snapshot_ptr snap = Base::create_snapshot();
            snap->num_mixing = num_mixing;
            snap->num_steps_mixing = num_steps_mixing;
            snap->points_history = points_history;
            snap->climbs = climbs;
            snap->descents = descents;
            return snap;
        }

        uint64_t num_steps_mixing = 0;
        uint64_t num_mixing = 0;
        bool is_mixing = false;
        boost::circular_buffer<int> points_history = boost::circular_buffer<int>(100000);
        std::vector<std::pair<uint64_t,uint64_t>> climbs;
        std::vector<std::pair<uint64_t,uint64_t>> descents;
        bool is_climbing = false;
        bool is_descending = false;
    };


    typedef T_Wang_Landau<Physical_System,Move_Set_Traits,custom_DS> WL_Radial;
    //typedef T_Wang_Landau<Physical_System,Move_Set_Traits> WL_Radial;

    void run(uint64_t num_steps){

        WL_Radial::Parameters params_test_adaptative;
        WL_Radial::Physical_systems_parameters params_phy;
        WL_Radial::WL_DS_Parameters params_ds;
        WL_Radial::MS_controllers_parameters ms_controller_params;
        WL_Radial::Move_Set_Parameters ms_params;

        //params_phy[0].radius = 0.1;
        params_phy[0].dimension = dimension;
        params_phy[0].T = T;


        params_ds.base_ds_params.gamma_0 = 0.1;
        params_ds.base_ds_params.learning_rate = -1;
        params_ds.base_ds_params.histo_check_frequency = 100;
        params_ds.base_ds_params.flat_histogram_threshold = flat_hist;
        params_ds.base_ds_params.density_updater_type = 2;
        params_ds.base_ds_params.accept_new_bins = true;
        params_ds.base_ds_params.energy_levels_continuous = true;
        params_ds.base_ds_params.new_bins_size = 0.1;

        //params_ds.base_ds_params.one_over_t_algo = WL_Radial::WL_DS_Parameters::One_Over_t_Policy::One_Over_t_Deterministic;

        //using ctrl_params_grad = decltype(std::get<0>(ms_params[0].params));

        Gradient_Move_Set_Controller<Physical_System::Conformation>::Parameters ms_controller_params_;

        ms_controller_params_.proba_exploration = proba_exploration;
        ms_controller_params_.adaptative = adaptative;
        ms_controller_params_.proba_cone = proba_cone;
        ms_controller_params_.radius = gaussian_sigma;
        ms_controller_params_.allow_splitting = allow_splitting;
        //std::cout << " allow_spl" << allow_split
        ms_controller_params_.update_stopping_time = 7;
        ms_controller_params_.update_parameters_frequency = 10000;
        ms_controller_params_.use_cone = use_cone;
        ms_controller_params_.reduced_dimension = dimension;

        //std::get<0>(ms_params[0].params) = ms_params_;
        //std::get<1>(ms_params[0].params) = ms_params_;
        ms_controller_params[0] = ms_controller_params_;
        //ms_controller_params[1] = ms_controller_params_;

        ms_params[0].coords_to_remove = {};
        //ms_params[1].coords_to_remove = {};


        params_test_adaptative.save_type = DoS_save_frequency_type::Log_scale;
        params_ds.base_ds_params.save_events = false;
        params_test_adaptative.save_rate = 1.005;
        params_test_adaptative.debug_display_rate = 100000;

        params_test_adaptative.roll_back_check_frequency = 2000;
        //params_test.WL_DS_params
        WL_Radial WL_test_radial(params_test_adaptative,params_ds,params_phy,ms_controller_params,ms_params);
        WL_test_radial.run_WL(num_steps);

        std::string res_filename = "integral_" + filename;
        std::ofstream res_file;
        res_file.open (res_filename);

        std::string hist_filename = "history_" + filename;
        std::ofstream hist_file;
        hist_file.open (hist_filename);

        std::string climbs_filename = "climbs_" + filename;
        std::ofstream climbs_file;
        climbs_file.open (climbs_filename);

        std::string descents_filename = "descents_" + filename;
        std::ofstream descents_file;
        descents_file.open (descents_filename);

        for (auto &snap : WL_test_radial.get_snapshots()){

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

            //boost::multiprecision::mpfr_float error = 0;
            //boost::multiprecision::mpfr_float I_f = 0;

            std::vector<boost::multiprecision::mpfr_float> g_boltz( snap.ds_snapshot.bin_properties.size());
            std::vector<boost::multiprecision::mpfr_float> I_boltz( snap.ds_snapshot.bin_properties.size());

            for(int i = 0; i < snap.ds_snapshot.bin_properties.size();i++){
                double bin_up = snap.ds_snapshot.bin_ranges[i].second;
                double bin_down = snap.ds_snapshot.bin_ranges[i].first;
                if(bin_down < 0) bin_down = 0;
                boost::multiprecision::mpfr_float proba = std::pow(bin_up,dimension/2.) - std::pow(bin_down,dimension/2.);
                boost::multiprecision::mpfr_float estimated = boost::multiprecision::exp(log_theta[i] - max) / tot;


                g_boltz[i] = boost::multiprecision::exp(log_theta[i] - max) / tot;
                I_boltz[i] = snap.ds_snapshot.bin_properties[i].f_accumulate / (double)snap.ds_snapshot.bin_properties[i].num_f_eval;
                //std::cout << estimated << " " << proba << std::endl;
                //error += boost::multiprecision::abs(estimated - proba)/proba;// + boost::multiprecision::abs(estimated - proba)/estimated;
            }

            //create the system matrix to go from blotzman to lebesgue
            Eigen::MatrixXd A(snap.ds_snapshot.bin_properties.size(),snap.ds_snapshot.bin_properties.size());
            Eigen::VectorXd b(snap.ds_snapshot.bin_properties.size());
            for(int i = 0; i < snap.ds_snapshot.bin_properties.size(); i++){
                for(int j = 0; j < snap.ds_snapshot.bin_properties.size(); j++){
                    if( i == j){
                        A(i,j) = (g_boltz[i] / I_boltz[j]).convert_to<double>();
                    }
                    else{
                        A(i,j) = (g_boltz[i] / I_boltz[j] + 1./I_boltz[i]).convert_to<double>();
                    }
                }
                b(i) = 1./I_boltz[i].convert_to<double>();
            }

            Eigen::VectorXd g_lambda = A.colPivHouseholderQr().solve(b);
            double error = 0;
            double sum = 0;
            for(int i = 0; i < snap.ds_snapshot.bin_properties.size(); i++){
                double bin_up = snap.ds_snapshot.bin_ranges[i].second;
                double bin_down = snap.ds_snapshot.bin_ranges[i].first;
                if(bin_down < 0) bin_down = 0;
                if(bin_up > 1*1) bin_up = 1*1;
                double true_val = (get_ball_volume(std::sqrt(bin_up),dimension) -get_ball_volume(std::sqrt(bin_down),dimension)) / get_ball_volume(1,dimension);
                //std::cout << true_val << " " << bin_down << " " << bin_up << "\n";
                error += std::abs(g_lambda[i] - true_val) / true_val;
                sum += g_lambda[i];
                std::cout <<  "["<<bin_down<<","<<bin_up<<"]  True " << true_val << " estimated " << g_lambda[i] << " boltz " << g_boltz[i].convert_to<double>() << "\n";
            }
            //std::cout << g_lambda << std::endl;
            //std::cout << "integral " << I_f <<  std::endl;
            error = error / snap.ds_snapshot.bin_properties.size();
            std::cout << "step " << snap.ds_snapshot.num_steps << " error " << error << "sum " << sum << std::endl;
            res_file << snap.ds_snapshot.num_steps << " " << error << std::endl;


            hist_file << snap.ds_snapshot.num_steps << " ";
            for(int i = 0; i < snap.ds_snapshot.points_history.size();i++){
                hist_file << snap.ds_snapshot.points_history[i] << " ";
                //std::cout << snap.ds_snapshot.points_history[i] << " ";
            }
            hist_file << std::endl;

            double e = error;//.convert_to<double>();
            error_res.push_back({e,snap.ds_snapshot.num_steps});
        }

        //last snapshot for climbs and stuff:
        auto snap = WL_test_radial.get_snapshots()[WL_test_radial.get_snapshots().size()-1];
        for(auto c: snap.ds_snapshot.climbs){
            if(c.second > 0)
                climbs_file << c.first << " " << c.second << std::endl;
        }
        for(auto c: snap.ds_snapshot.descents){
            if(c.second > 0)
                descents_file << c.first << " " << c.second << std::endl;
        }

        res_file.close();
        hist_file.close();
        climbs_file.close();
        descents_file.close();

        //Result_Serializer_XML<WL_Radial> serializer;
        //serializer.serialize("test",WL_test_radial);

    }

    int dimension;
    bool use_cone;
    bool allow_splitting;

    double proba_cone;
    double proba_exploration;
    double gaussian_sigma;
    bool adaptative;

    double flat_hist;
    double T;

    std::string filename;

    std::vector<std::pair<double,uint64_t>> error_res;
};*/


class Boltzman_Energy_Well_Physical_System{
public:

    class Conformation{
    public:
        typedef std::vector<double> Data_Type;
        typedef double Float_Type;

    public:
        std::vector<double> data;
        std::vector<double> grad;

    public:
        double energy;
        double boltz_density;

    public:
        double get_energy() const {return energy;}
        std::vector<double>& get_data(){return data;}
        const std::vector<double>& get_data()const{return data;}

        std::vector<double>& get_grad(){return grad;}
        const std::vector<double>& get_grad()const {return grad;}

        double* get_grad_as_C_array(){return grad.data();}

    };

    struct Initial_Parameters{
        int dimension = 0;
        double sigma = std::sqrt(0.4);
        double T = 0.1;
    };

public:

    Boltzman_Energy_Well_Physical_System(Initial_Parameters params):
        dim(params.dimension),sigma(params.sigma),T(params.T)
    {
    }

    void compute_energy(Conformation* conf){
        double r2 = 0;
        for(int i = 0 ; i < conf->data.size(); i++){
            r2+= std::pow(conf->data[i],2);
        }

        double renorm = 1;//./std::pow(2*M_PI*sigma*sigma,dim/2.);

        conf->energy = r2;//renorm * std::exp(-r2/2/sigma/sigma);
        //std::cout << conf->energy << " ";

        for(int i = 0 ; i < conf->data.size(); i++){
            conf->grad[i] = 2*conf->data[i];//renorm * std::exp(-r2/2/sigma/sigma) * (-conf->data[i]/sigma/sigma);
        }

        conf->boltz_density = std::exp(-conf->energy/kb/T);
    }

    virtual bool check_boundary_condition_fast(const Conformation* const pt) final{
        return std::sqrt(pt->energy) < 1;
        return true;
    }

    virtual bool check_boundary_condition_slow(const Conformation* const pt) final{
        return true;
    }

    virtual void get_starting_sample(Conformation* conf) final{

        conf->get_data().resize(dim);
        conf->get_grad().resize(dim);
        for(int i =0;i<dim;i++){
            conf->get_data()[i] = 0;
        }
        conf->get_data()[0] = 0;
        compute_energy(conf);
    }

    //density in A / density in B
    double ratio_density(Conformation* A,Conformation* B){//Conformation* A,Conformation* B){

        //double T = 10;
        //double kb = 1;

        //std::cout << "DDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDD  " <<  T << std::endl;
        return std::exp((B->energy - A->energy)/kb/T);
    }

    unsigned int get_dimension(){
        return dim;

    }

    int dim;
    double sigma;
    double T = 100000000000;//0.1;
    //double T = 0.1;
    double kb = 1;
};


class WL_Simulation_Boltzman_Energy_Well: public WL_Simulation_Combined<Boltzman_Energy_Well_Physical_System>{
public:
    WL_Simulation_Boltzman_Energy_Well(WL_Simulation_Parameters wl_params,double T_,int dim, double sigma_):
        WL_Simulation_Combined<Boltzman_Energy_Well_Physical_System>(wl_params),Base(wl_params),
        T(T_),dimension(dim),sigma(sigma_)
    {

    }

    virtual typename WL::Physical_systems_parameters set_physical_system_parameters(){

        typename WL::Physical_systems_parameters params_phy;

        params_phy[0].dimension = dimension;
        params_phy[0].T = T;
        params_phy[0].sigma = sigma;

        return params_phy;
    }

    virtual typename WL::WL_DS_Parameters set_WL_DS_parameters(){

        typename WL::WL_DS_Parameters params_ds = Base::set_WL_DS_parameters();

        params_ds.integration_function = [](const auto& x){return 1./x.pt->boltz_density;};
        params_ds.integrate_function = true;

        return params_ds;
    }

    virtual void save_results(WL& WL_instance){

        Base::save_results(WL_instance);

        std::string filename = params.get_filename();

        std::string res_filename = params.output_prefix + "integral_" + filename;
        std::ofstream res_file;
        res_file.open (res_filename);

        for (auto &snap : WL_instance.get_snapshots()){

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

            //boost::multiprecision::mpfr_float error = 0;
            //boost::multiprecision::mpfr_float I_f = 0;

            std::vector<boost::multiprecision::mpfr_float> g_boltz( snap.ds_snapshot.bin_properties.size());
            std::vector<boost::multiprecision::mpfr_float> I_boltz( snap.ds_snapshot.bin_properties.size());

            for(int i = 0; i < snap.ds_snapshot.bin_properties.size();i++){
                double bin_up = snap.ds_snapshot.bin_ranges[i].second;
                double bin_down = snap.ds_snapshot.bin_ranges[i].first;
                if(bin_down < 0) bin_down = 0;
                boost::multiprecision::mpfr_float proba = std::pow(bin_up,dimension/2.) - std::pow(bin_down,dimension/2.);
                boost::multiprecision::mpfr_float estimated = boost::multiprecision::exp(log_theta[i] - max) / tot;


                g_boltz[i] = boost::multiprecision::exp(log_theta[i] - max) / tot;
                I_boltz[i] = snap.ds_snapshot.bin_properties[i].f_accumulate / (double)snap.ds_snapshot.bin_properties[i].num_f_eval;
                //std::cout << estimated << " " << proba << std::endl;
                //error += boost::multiprecision::abs(estimated - proba)/proba;// + boost::multiprecision::abs(estimated - proba)/estimated;
                std::cout << i << " I boltz " << I_boltz[i] << std::endl;
            }

            //create the system matrix to go from blotzman to lebesgue
            Eigen::Matrix<boost::multiprecision::mpfr_float, Eigen::Dynamic, Eigen::Dynamic> A(snap.ds_snapshot.bin_properties.size(),snap.ds_snapshot.bin_properties.size());
            //Eigen::MatrixXd A(snap.ds_snapshot.bin_properties.size(),snap.ds_snapshot.bin_properties.size());
            //Eigen::VectorXd b(snap.ds_snapshot.bin_properties.size());
            //Eigen::Vector

            Eigen::Matrix<boost::multiprecision::mpfr_float, Eigen::Dynamic, 1> b(snap.ds_snapshot.bin_properties.size());
            for(int i = 0; i < snap.ds_snapshot.bin_properties.size(); i++){
                for(int j = 0; j < snap.ds_snapshot.bin_properties.size(); j++){
                    if( i == j){
                        //A(i,j) = (g_boltz[i] / I_boltz[j]).convert_to<double>();
                        A(i,j) = (g_boltz[i] / I_boltz[j]);
                    }
                    else{
//                        A(i,j) = (g_boltz[i] / I_boltz[j] + 1./I_boltz[i]).convert_to<double>();
                        A(i,j) = (g_boltz[i] / I_boltz[j] + 1./I_boltz[i]);
                    }
                }
                b(i) = 1./I_boltz[i];
            }

            //Eigen::VectorXd g_lambda = A.colPivHouseholderQr().solve(b);
            Eigen::Matrix<boost::multiprecision::mpfr_float, Eigen::Dynamic, 1> g_lambda = A.colPivHouseholderQr().solve(b);
            std::cout << g_lambda << std::endl;
            boost::multiprecision::mpfr_float error = 0;
            boost::multiprecision::mpfr_float sum = 0;
            for(int i = 0; i < snap.ds_snapshot.bin_properties.size(); i++){
                double bin_up = snap.ds_snapshot.bin_ranges[i].second;
                double bin_down = snap.ds_snapshot.bin_ranges[i].first;
                if(bin_down < 0) bin_down = 0;
                if(bin_up > 1*1) bin_up = 1*1;
                double true_val = (get_ball_volume(std::sqrt(bin_up),dimension) -get_ball_volume(std::sqrt(bin_down),dimension)) / get_ball_volume(1,dimension);
                //std::cout << true_val << " " << bin_down << " " << bin_up << "\n";
                error += boost::multiprecision::abs(g_lambda[i] - true_val) / true_val;
                sum += g_lambda[i];
                //std::cout <<  "["<<bin_down<<","<<bin_up<<"]  True " << true_val << " estimated " << g_lambda[i] << " boltz " << g_boltz[i].convert_to<double>() << "\n";
            }
            //std::cout << g_lambda << std::endl;
            //std::cout << "integral " << I_f <<  std::endl;
            error = error / snap.ds_snapshot.bin_properties.size();
            std::cout << "step " << snap.ds_snapshot.num_steps << " error " << error << "sum " << sum << std::endl;
            res_file << snap.ds_snapshot.num_steps << " " << error << std::endl;

        }

        res_file.close();

        std::string I_filename = params.output_prefix + "Ieps_" + filename;
        std::ofstream I_file;
        I_file.open (I_filename);

        std::string cond_filename = params.output_prefix + "cond_" + filename;
        std::ofstream cond_file;
        cond_file.open (cond_filename);

        //get last snapshot
        auto snap = WL_instance.get_snapshots()[WL_instance.get_snapshots().size()-1];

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


        std::vector<boost::multiprecision::mpfr_float> I_boltz( snap.ds_snapshot.bin_properties.size());
        std::vector<boost::multiprecision::mpfr_float> g_boltz( snap.ds_snapshot.bin_properties.size());
        for(int i = 0; i < snap.ds_snapshot.bin_properties.size();i++){

            g_boltz[i] = boost::multiprecision::exp(log_theta[i] - max) / tot;
            I_boltz[i] = snap.ds_snapshot.bin_properties[i].f_accumulate / (double)snap.ds_snapshot.bin_properties[i].num_f_eval;
            std::cout << "Iboltz " << I_boltz[i] << " " << snap.ds_snapshot.bin_properties[i].f_accumulate << " " << (double)snap.ds_snapshot.bin_properties[i].num_f_eval << std::endl;
            I_file << I_boltz[i] << std::endl;
        }

        //create the system matrix to go from blotzman to lebesgue
        Eigen::Matrix<boost::multiprecision::mpfr_float, Eigen::Dynamic, Eigen::Dynamic> A(snap.ds_snapshot.bin_properties.size(),snap.ds_snapshot.bin_properties.size());
        Eigen::Matrix<boost::multiprecision::mpfr_float, Eigen::Dynamic, 1> b(snap.ds_snapshot.bin_properties.size());
        for(int i = 0; i < snap.ds_snapshot.bin_properties.size(); i++){
            for(int j = 0; j < snap.ds_snapshot.bin_properties.size(); j++){
                if( i == j){
                    //A(i,j) = (g_boltz[i] / I_boltz[j]).convert_to<double>();
                    A(i,j) = (g_boltz[i] / I_boltz[j]);
                }
                else{
//                        A(i,j) = (g_boltz[i] / I_boltz[j] + 1./I_boltz[i]).convert_to<double>();
                    A(i,j) = (g_boltz[i] / I_boltz[j] + 1./I_boltz[i]);
                }
            }
            b(i) = 1./I_boltz[i].convert_to<double>();
        }

        using Matrix = Eigen::Matrix<boost::multiprecision::mpfr_float, Eigen::Dynamic, Eigen::Dynamic>;
        Eigen::JacobiSVD<Matrix> svd(A);
        boost::multiprecision::mpfr_float cond = svd.singularValues()(0)/ svd.singularValues()(svd.singularValues().size()-1);

        std::cout << "svd " << svd.singularValues()(0) << " " << svd.singularValues()(svd.singularValues().size()-1) << std::endl;

        if(std::isinf(cond.convert_to<double>())){
            std::cout << "nan cond" << std::endl;
            std::cout << svd.singularValues()(svd.singularValues().size()-1) << std::endl;
            std::cout << A;
        }
        std::cout << "cond " << cond << " " << cond.convert_to<double>() << std::endl;

        auto Ainv = A.inverse();

        //std::cout << A.norm() - (Ainv*Ainv).norm();
        //std::cout << A;
        //std::cout << Ainv;

        cond = A.norm() * (Ainv).norm();

        cond_file << cond << std::endl;

        I_file.close();
        cond_file.close();

    }

    double T;
    int dimension;
    double sigma;
};

int main(int argc, char* argv[]){

    namespace po = boost::program_options;


    WL_Simulation_Parameters params;

    double T;
    int dim;

    po::options_description desc("Allowed options");
    params.add_program_options(desc);
    desc.add_options()
        ("dim,d", po::value<int>(&dim)->default_value(2), "dimension of the system")
        ("T", po::value<double>(&T)->default_value(0.1), "temperature")
    ;

    po::variables_map vm;
    po::store(po::parse_command_line(argc, argv, desc), vm);
    po::notify(vm);


    params.reduced_dimension = dim;
    params.simulation_name = "boltzmann_singe_well_T" + std::to_string(T) + "_";

    if (vm.count("help")) {
        std::cout << desc << "\n";
        return 1;
    }

    WL_Simulation_Boltzman_Energy_Well sim(params,T,dim,std::sqrt(0.4));
    sim.run(params.num_steps);

    /*uint64_t num_steps;
    int num_repeats;
    int dim;
    int use_cone;
    int allow_split;
    double proba_cone = 0.5;
    double proba_gaussian = 0.1;
    double flat_hist = 0.1;
    double gaussian_sigma;*/
    /*Parameters params;


    po::options_description desc("Allowed options");
    desc.add_options()
            ("help,h", "produce help message")
            ("num_steps,n", po::value<uint64_t>(&params.num_steps)->default_value(1000000),  "number of steps")
            ("num_repeats,r", po::value<int>(&params.num_repeats)->default_value(1), "number of repeats for the computation of the average error")
            ("dim,d", po::value<int>(&params.dim)->default_value(2), "dimension of the system")
            ("cone", po::value<int>(&params.use_cone)->default_value(1), "use cone")
            ("splitting", po::value<int>(&params.allow_split)->default_value(0), "allow splitting bins")
            ("proba_cone", po::value<double>(&params.proba_cone)->default_value(0.5), "probability of using a cone when not using guassian move")
            ("proba_gaussian", po::value<double>(&params.proba_gaussian)->default_value(0), "probability to use a gaussian move")
            ("gaussian_sigma", po::value<double>(&params.gaussian_sigma)->default_value(0.1), "variance for gaussian move")
            ("flat_hist", po::value<double>(&params.flat_hist)->default_value(0.1), "flat histogram threshold")
            ("output_names", po::value<std::string>(&params.output_names)->default_value(""), "prefix to put in front of output files")
            ("T", po::value<double>(&params.T)->default_value(0.1), "temperature")
            ;

    po::variables_map vm;
    po::store(po::parse_command_line(argc, argv, desc), vm);
    po::notify(vm);

    if (vm.count("help")) {
        std::cout << desc << "\n";
        return 1;
    }

    Gaussian_Simulation sim(params);
    sim.run(params.num_steps);*/

    //return -1;

}
