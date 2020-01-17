#include <iostream>
#include <random>
#include <vector>
#include <list>
#include <chrono>
#include <fstream>
#include <string>
#include <sstream>


#include <SBL/CSB/Wang_Landau.hpp>
#include <SBL/CSB/No_overstep_move_set.hpp>
#include <SBL/CSB/Gaussian_move_set.hpp>
#include <SBL/CSB/No_overstep_cone_move_set.hpp>

#include "boost/program_options.hpp"
#include <boost/numeric/interval.hpp>
#include <boost/circular_buffer.hpp>

#include <omp.h>

#include <iostream>
#include <fstream>



struct Parameters{
    uint64_t num_steps;
    int num_repeats;
    int dim;
    int use_cone;
    int allow_split;
    double proba_cone;
    double proba_gaussian;
    double flat_hist;
    double gaussian_sigma;
    std::string output;

    std::string get_filename(){
        return "isotrop_single_well_potential_dim_" + std::to_string(dim) + "_use_cone_" + std::to_string(use_cone)
                + "_allow_split_" + std::to_string(allow_split) + "_proba_cone_" + std::to_string(proba_cone)
                + "_proba_gaussian_" + std::to_string(proba_gaussian) + "_sigma_" + std::to_string(gaussian_sigma)
                + "_flat_hist_" + std::to_string(flat_hist) + ".txt";
    }
};


class Energy_Well_Simulation_No_Overstep{
public:

    Energy_Well_Simulation_No_Overstep(Parameters params):
        dimension(params.dim),
        use_cone(params.use_cone),
        allow_splitting(params.allow_split),
        proba_cone(params.proba_cone),
        proba_exploration(params.proba_gaussian),
        gaussian_sigma(params.gaussian_sigma),
        adaptative(false),
        flat_hist(params.flat_hist),
        filename(params.get_filename()),
        output_prefix(params.output)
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
        };

    public:

        Physical_System(Initial_Parameters params):
            dim(params.dimension)
        {
        }

        void compute_energy(Conformation* conf){
            double r2 = 0;
            for(int i = 0 ; i < conf->data.size(); i++){
                r2+= std::pow(conf->data[i],2);
            }

            conf->energy = r2;

            for(int i = 0 ; i < conf->data.size(); i++){
                conf->grad[i] = 2*(conf->data[i]);
            }
        }

        virtual bool check_boundary_condition_fast(const Conformation* const pt) final{
            //TODO non symetric space
            //return pt->data[0] > 0 && pt->data[0] < 1;
            return (pt->energy < 1 && pt->energy > 0);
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
            conf->get_data()[0] = 0.99;
            compute_energy(conf);
        }

        unsigned int get_dimension(){
            return dim;
        }

        int dim;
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

    using Move_Set_Traits = No_Overstep_Move_Set_Traits;//Composition_Move_Set_Traits_WL<Move_Set_Selector,Gradient_Move_Set_Traits,Gradient_Move_Set_Traits>;


    class custom_DS: public T_WL_Data_Structure_MS<typename Physical_System::Conformation,
            typename Move_Set_Traits::template Controller<typename Physical_System::Conformation>>{

    public:
        using Base = T_WL_Data_Structure_MS<typename Physical_System::Conformation,
        typename Move_Set_Traits::template Controller<typename Physical_System::Conformation>>;

        using Base::DS_Interface;
        using Base::DS_snapshot;
        //using Base::DS_snapshot_ptr;

        /*class DS_snapshot : public Base::DS_snapshot{
        public:
            uint64_t num_steps_mixing = 0;
            uint64_t num_mixing = 0;
        };
        typedef std::unique_ptr<DS_snapshot> Snapshot_ptr;*/

        //use constructors from base class (thanks C++11)
        using Base::T_WL_Data_Structure_MS;

        void update_histogram(const Base::DS_conformation& newpt,const Base::DS_conformation& oldpt,const bool& accepted,const bool& boundary_check, auto& move_stats,
                              auto& controller){
            Base::update_histogram(newpt,oldpt,accepted,boundary_check,move_stats,controller);

            /*Base::bin_properties[oldpt.bin_index].rw_trials++;
            if(boundary_check){
                if(Base::bin_properties[oldpt.bin_index].rw_connectivity.find(newpt.bin_index) != Base::bin_properties[oldpt.bin_index].rw_connectivity.end()){
                    Base::bin_properties[oldpt.bin_index].rw_connectivity[newpt.bin_index].first++;
                    Base::bin_properties[oldpt.bin_index].rw_connectivity[newpt.bin_index].second += accepted;
                }
                else{
                    Base::bin_properties[oldpt.bin_index].rw_connectivity[newpt.bin_index] = {1,accepted};
                }
            }
            else{
                if(Base::bin_properties[oldpt.bin_index].rw_connectivity.find(-1) != Base::bin_properties[oldpt.bin_index].rw_connectivity.end()){
                    Base::bin_properties[oldpt.bin_index].rw_connectivity[-1].first++;
                    Base::bin_properties[oldpt.bin_index].rw_connectivity[-1].second += accepted;
                }
                else{
                    Base::bin_properties[oldpt.bin_index].rw_connectivity[-1] = {1,accepted};
                }
            }*/

            /*if(newpt.bin_index > oldpt.bin_index) Base::bin_properties[oldpt.bin_index].rw_trials[2]++;
            if(newpt.bin_index == oldpt.bin_index) Base::bin_properties[oldpt.bin_index].rw_trials[1]++;
            if(newpt.bin_index < oldpt.bin_index) Base::bin_properties[oldpt.bin_index].rw_trials[0]++;

            if(newpt.bin_index > oldpt.bin_index) Base::bin_properties[oldpt.bin_index].rw_success[2]+=accepted;
            if(newpt.bin_index == oldpt.bin_index) Base::bin_properties[oldpt.bin_index].rw_success[1]+=accepted;
            if(newpt.bin_index < oldpt.bin_index) Base::bin_properties[oldpt.bin_index].rw_success[0]+=accepted;*/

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
            //snap->points_history = points_history;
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

        /*Move_Set_Traits A;
        Move_Set_Traits::Move_Set<Physical_System::Conformation> B;
        std::get<0>(B.move_sets);*/

        WL_Radial::Parameters params_test_adaptative;
        WL_Radial::Physical_systems_parameters params_phy;
        WL_Radial::WL_DS_Parameters params_ds;
        WL_Radial::MS_controllers_parameters ms_controller_params;
        WL_Radial::Move_Set_Parameters ms_params;

        //params_phy[0].radius = 0.1;
        params_phy[0].dimension = dimension;
        //params_phy[0].proba_exploration = proba_exploration;
        //params_phy[0].adaptative = adaptative;
        //params_phy[0].proba_cone = proba_cone;

        double a = 0;
        double step = 0.1;
        double b = a + step;

        double epsilon = 0.00001;
        while(a<1 - epsilon){
            params_ds.base_ds_params.initial_bins.push_back({a,b});
            a = b;
            b = a +step;
        }


        params_ds.base_ds_params.gamma_0 = 1;
        params_ds.base_ds_params.learning_rate = -1;
        params_ds.base_ds_params.histo_check_frequency = 100;
        params_ds.base_ds_params.flat_histogram_threshold = flat_hist;
        params_ds.base_ds_params.density_updater_type = 2;
        params_ds.base_ds_params.accept_new_bins = true;
        params_ds.base_ds_params.energy_levels_continuous = true;
        params_ds.base_ds_params.new_bins_size = 0.1;

        //using ctrl_params_grad = decltype(std::get<0>(ms_params[0].params));

        No_Overstep_Move_Set_Controller<Physical_System::Conformation>::Parameters ms_controller_params_;

        ms_controller_params[0] = ms_controller_params_;

        ms_params[0].coords_to_remove = {};


        params_test_adaptative.save_type = DoS_save_frequency_type::Log_scale;
        params_ds.base_ds_params.save_events = false;
        params_test_adaptative.save_rate = 1.005;
        params_test_adaptative.debug_display_rate = 100000;

        params_test_adaptative.roll_back_check_frequency = 2000;
        //params_test.WL_DS_params
        WL_Radial WL_test_radial(params_test_adaptative,params_ds,params_phy,ms_controller_params,ms_params);
        WL_test_radial.run_WL(num_steps);

        std::string err_filename = output_prefix+ "error_" + filename;
        std::ofstream err_file;
        err_file.open (err_filename);

        std::string hist_filename = output_prefix+"history_" + filename;
        std::ofstream hist_file;
        hist_file.open (hist_filename);

        std::string climbs_filename = output_prefix+"climbs_" + filename;
        std::ofstream climbs_file;
        climbs_file.open (climbs_filename);

        std::string descents_filename = output_prefix+"descents_" + filename;
        std::ofstream descents_file;
        descents_file.open (descents_filename);

        std::string connectivity_filename = output_prefix+"connectivity_" + filename;
        std::ofstream connectivity_file;
        connectivity_file.open (connectivity_filename);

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

            boost::multiprecision::mpfr_float error = 0;
            for(int i = 0; i < snap.ds_snapshot.bin_properties.size();i++){
                double bin_up = snap.ds_snapshot.bin_ranges[i].second;
                double bin_down = snap.ds_snapshot.bin_ranges[i].first;
                boost::multiprecision::mpfr_float proba = std::pow(bin_up,dimension/2.) - std::pow(bin_down,dimension/2.);
                boost::multiprecision::mpfr_float estimated = boost::multiprecision::exp(log_theta[i] - max) / tot;
                //std::cout << estimated << " " << proba << std::endl;
                error += boost::multiprecision::abs(estimated - proba)/proba;// + boost::multiprecision::abs(estimated - proba)/estimated;
            }
            error = error / snap.ds_snapshot.bin_properties.size();
            //std::cout << "step " << snap.ds_snapshot.num_steps << " error " << error << std::endl;
            err_file << snap.ds_snapshot.num_steps << " " << error.convert_to<double>() << std::endl;


            hist_file << snap.ds_snapshot.num_steps << " ";
            /*for(int i = 0; i < snap.ds_snapshot.points_history.size();i++){
                hist_file << snap.ds_snapshot.points_history[i] << " ";
                //std::cout << snap.ds_snapshot.points_history[i] << " ";
            }*/
            hist_file << std::endl;

            double e = error.convert_to<double>();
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

        for(int i =0; i< snap.ds_snapshot.bin_properties.size();i++){
            connectivity_file << snap.ds_snapshot.bin_ranges[i].first << " " << snap.ds_snapshot.bin_ranges[i].second
                              << " " << snap.ds_snapshot.bin_properties[i].rw_trials << " ";
            for(auto& c : snap.ds_snapshot.bin_properties[i].rw_connectivity){
                connectivity_file << c.first << " " << c.second.first << " " << c.second.second << " ";
            }
            connectivity_file << std::endl;
        }


        err_file.close();
        hist_file.close();
        climbs_file.close();
        descents_file.close();
        connectivity_file.close();

    }

    int dimension;
    bool use_cone;
    bool allow_splitting;

    double proba_cone;
    double proba_exploration;
    double gaussian_sigma;
    bool adaptative;

    double flat_hist;

    std::string output_prefix;
    std::string filename;

    std::vector<std::pair<double,uint64_t>> error_res;
};








class Energy_Well_Simulation_No_Overstep_Cone{
public:

    Energy_Well_Simulation_No_Overstep_Cone(Parameters params):
        dimension(params.dim),
        use_cone(params.use_cone),
        allow_splitting(params.allow_split),
        proba_cone(params.proba_cone),
        proba_exploration(params.proba_gaussian),
        gaussian_sigma(params.gaussian_sigma),
        adaptative(false),
        flat_hist(params.flat_hist),
        filename(params.get_filename()),
        output_prefix(params.output)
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
        };

    public:

        Physical_System(Initial_Parameters params):
            dim(params.dimension)
        {
        }

        void compute_energy(Conformation* conf){
            double r2 = 0;
            for(int i = 0 ; i < conf->data.size(); i++){
                r2+= std::pow(conf->data[i],2);
            }

            conf->energy = r2;

            for(int i = 0 ; i < conf->data.size(); i++){
                conf->grad[i] = 2*(conf->data[i]);
            }
        }

        virtual bool check_boundary_condition_fast(const Conformation* const pt) final{
            //TODO non symetric space
            //return pt->data[0] > 0 && pt->data[0] < 1;
            return (pt->energy < 1 && pt->energy > 0);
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
            conf->get_data()[0] = 0.99;
            compute_energy(conf);
        }

        unsigned int get_dimension(){
            return dim;
        }

        int dim;
    };


    using Move_Set_Traits = No_Overstep_Cone_Move_Set_Traits;//Composition_Move_Set_Traits_WL<Move_Set_Selector,Gradient_Move_Set_Traits,Gradient_Move_Set_Traits>;


    class custom_DS: public T_WL_Data_Structure_MS<typename Physical_System::Conformation,
            typename Move_Set_Traits::template Controller<typename Physical_System::Conformation>>{

    public:
        using Base = T_WL_Data_Structure_MS<typename Physical_System::Conformation,
        typename Move_Set_Traits::template Controller<typename Physical_System::Conformation>>;

        using Base::DS_Interface;
        using Base::DS_snapshot;
        //using Base::DS_snapshot_ptr;

        /*class DS_snapshot : public Base::DS_snapshot{
        public:
            uint64_t num_steps_mixing = 0;
            uint64_t num_mixing = 0;
        };
        typedef std::unique_ptr<DS_snapshot> Snapshot_ptr;*/

        //use constructors from base class (thanks C++11)
        using Base::T_WL_Data_Structure_MS;

        void update_histogram(const Base::DS_conformation& newpt,const Base::DS_conformation& oldpt,const bool& accepted,const bool& boundary_check, auto& move_stats,
                              auto& controller){
            Base::update_histogram(newpt,oldpt,accepted,boundary_check,move_stats,controller);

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
            //snap->points_history = points_history;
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

        params_phy[0].dimension = dimension;


        double a = 0;
        double step = 0.1;
        double b = a + step;

        double epsilon = 0.00001;
        while(a<1 - epsilon){
            params_ds.base_ds_params.initial_bins.push_back({a,b});
            a = b;
            b = a +step;
        }


        params_ds.base_ds_params.gamma_0 = 1;
        params_ds.base_ds_params.learning_rate = -1;
        params_ds.base_ds_params.histo_check_frequency = 100;
        params_ds.base_ds_params.flat_histogram_threshold = flat_hist;
        params_ds.base_ds_params.density_updater_type = 2;
        params_ds.base_ds_params.accept_new_bins = true;
        params_ds.base_ds_params.energy_levels_continuous = true;
        params_ds.base_ds_params.new_bins_size = 0.1;

        //using ctrl_params_grad = decltype(std::get<0>(ms_params[0].params));

        No_Overstep_Cone_Move_Set_Controller<Physical_System::Conformation>::Parameters ms_controller_params_;

        ms_controller_params[0] = ms_controller_params_;
        ms_controller_params[0].proba_cone = 0.1;
        ms_controller_params[0].use_cone = true;
        ms_controller_params[0].reduced_dimension = dimension;

        ms_params[0].coords_to_remove = {};


        params_test_adaptative.save_type = DoS_save_frequency_type::Log_scale;
        params_ds.base_ds_params.save_events = false;
        params_test_adaptative.save_rate = 1.005;
        params_test_adaptative.debug_display_rate = 100000;

        params_test_adaptative.roll_back_check_frequency = 2000;
        //params_test.WL_DS_params
        WL_Radial WL_test_radial(params_test_adaptative,params_ds,params_phy,ms_controller_params,ms_params);
        WL_test_radial.run_WL(num_steps);

        std::string err_filename = output_prefix+ "error_" + filename;
        std::ofstream err_file;
        err_file.open (err_filename);

        std::string hist_filename = output_prefix+"history_" + filename;
        std::ofstream hist_file;
        hist_file.open (hist_filename);

        std::string climbs_filename = output_prefix+"climbs_" + filename;
        std::ofstream climbs_file;
        climbs_file.open (climbs_filename);

        std::string descents_filename = output_prefix+"descents_" + filename;
        std::ofstream descents_file;
        descents_file.open (descents_filename);

        std::string connectivity_filename = output_prefix+"connectivity_" + filename;
        std::ofstream connectivity_file;
        connectivity_file.open (connectivity_filename);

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

            boost::multiprecision::mpfr_float error = 0;
            for(int i = 0; i < snap.ds_snapshot.bin_properties.size();i++){
                double bin_up = snap.ds_snapshot.bin_ranges[i].second;
                double bin_down = snap.ds_snapshot.bin_ranges[i].first;
                boost::multiprecision::mpfr_float proba = std::pow(bin_up,dimension/2.) - std::pow(bin_down,dimension/2.);
                boost::multiprecision::mpfr_float estimated = boost::multiprecision::exp(log_theta[i] - max) / tot;
                //std::cout << estimated << " " << proba << std::endl;
                error += boost::multiprecision::abs(estimated - proba)/proba;// + boost::multiprecision::abs(estimated - proba)/estimated;
            }
            error = error / snap.ds_snapshot.bin_properties.size();
            //std::cout << "step " << snap.ds_snapshot.num_steps << " error " << error << std::endl;
            err_file << snap.ds_snapshot.num_steps << " " << error.convert_to<double>() << std::endl;


            hist_file << snap.ds_snapshot.num_steps << " ";
            /*for(int i = 0; i < snap.ds_snapshot.points_history.size();i++){
                hist_file << snap.ds_snapshot.points_history[i] << " ";
                //std::cout << snap.ds_snapshot.points_history[i] << " ";
            }*/
            hist_file << std::endl;

            double e = error.convert_to<double>();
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

        for(int i =0; i< snap.ds_snapshot.bin_properties.size();i++){
            connectivity_file << snap.ds_snapshot.bin_ranges[i].first << " " << snap.ds_snapshot.bin_ranges[i].second
                              << " " << snap.ds_snapshot.bin_properties[i].rw_trials << " ";
            for(auto& c : snap.ds_snapshot.bin_properties[i].rw_connectivity){
                connectivity_file << c.first << " " << c.second.first << " " << c.second.second << " ";
            }
            connectivity_file << std::endl;
        }


        err_file.close();
        hist_file.close();
        climbs_file.close();
        descents_file.close();
        connectivity_file.close();

    }

    int dimension;
    bool use_cone;
    bool allow_splitting;

    double proba_cone;
    double proba_exploration;
    double gaussian_sigma;
    bool adaptative;

    double flat_hist;

    std::string output_prefix;
    std::string filename;

    std::vector<std::pair<double,uint64_t>> error_res;
};











class Energy_Well_Simulation_Gaussian{
public:

    Energy_Well_Simulation_Gaussian(Parameters params):
        dimension(params.dim),
        use_cone(params.use_cone),
        allow_splitting(params.allow_split),
        proba_cone(params.proba_cone),
        proba_exploration(params.proba_gaussian),
        gaussian_sigma(params.gaussian_sigma),
        adaptative(false),
        flat_hist(params.flat_hist),
        filename(params.get_filename()),
        output_prefix(params.output)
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
        };

    public:

        Physical_System(Initial_Parameters params):
            dim(params.dimension)
        {
        }

        void compute_energy(Conformation* conf){
            double r2 = 0;
            for(int i = 0 ; i < conf->data.size(); i++){
                r2+= std::pow(conf->data[i],2);
            }

            conf->energy = r2;

            for(int i = 0 ; i < conf->data.size(); i++){
                conf->grad[i] = 2*(conf->data[i]);
            }
        }

        virtual bool check_boundary_condition_fast(const Conformation* const pt) final{
            //TODO non symetric space
            //return pt->data[0] > 0 && pt->data[0] < 1;
            return (pt->energy < 1 && pt->energy > 0);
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
            conf->get_data()[0] = 0.99;
            compute_energy(conf);
        }

        unsigned int get_dimension(){
            return dim;
        }

        int dim;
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

    using Move_Set_Traits = Gaussian_Move_Set_Traits;//Composition_Move_Set_Traits_WL<Move_Set_Selector,Gradient_Move_Set_Traits,Gradient_Move_Set_Traits>;

    /*template <class Move_Set_Controller_Data>
    class Bin_properties_Custom : public Bin_properties_MS<Move_Set_Controller_Data>{
    public:

        //std::unordered_map<int,std::pair<uint64_t,uint64_t>> rw_connectivity;
        //uint64_t rw_trials;
        //std::array<uint64_t,3> rw_trials = {0,0,0}; //down same up
        //std::array<uint64_t,3> rw_success = {0,0,0};
    };

    template<class Bin_properties>
    class DS_snapshot_custom : public T_DS_snapshot_default<Bin_properties>{
    public:
        uint64_t num_steps_mixing = 0;
        uint64_t num_mixing = 0;
        boost::circular_buffer<int> points_history;
        std::vector<std::pair<uint64_t,uint64_t>> climbs;
        std::vector<std::pair<uint64_t,uint64_t>> descents;
    };*/

    class custom_DS: public T_WL_Data_Structure_MS<typename Physical_System::Conformation,
            typename Move_Set_Traits::template Controller<typename Physical_System::Conformation>>{

    public:
        using Base = T_WL_Data_Structure_MS<typename Physical_System::Conformation,
        typename Move_Set_Traits::template Controller<typename Physical_System::Conformation>>;

        using Base::DS_Interface;
        using Base::DS_snapshot;
        //using Base::DS_snapshot_ptr;

        /*class DS_snapshot : public Base::DS_snapshot{
        public:
            uint64_t num_steps_mixing = 0;
            uint64_t num_mixing = 0;
        };
        typedef std::unique_ptr<DS_snapshot> Snapshot_ptr;*/

        //use constructors from base class (thanks C++11)
        using Base::T_WL_Data_Structure_MS;

        void update_histogram(const Base::DS_conformation& newpt,const Base::DS_conformation& oldpt,const bool& accepted,const bool& boundary_check, auto& move_stats,
                              auto& controller){
            Base::update_histogram(newpt,oldpt,accepted,boundary_check,move_stats,controller);

            /*Base::bin_properties[oldpt.bin_index].rw_trials++;
            if(boundary_check){
                if(Base::bin_properties[oldpt.bin_index].rw_connectivity.find(newpt.bin_index) != Base::bin_properties[oldpt.bin_index].rw_connectivity.end()){
                    Base::bin_properties[oldpt.bin_index].rw_connectivity[newpt.bin_index].first++;
                    Base::bin_properties[oldpt.bin_index].rw_connectivity[newpt.bin_index].second += accepted;
                }
                else{
                    Base::bin_properties[oldpt.bin_index].rw_connectivity[newpt.bin_index] = {1,accepted};
                }
            }
            else{
                if(Base::bin_properties[oldpt.bin_index].rw_connectivity.find(-1) != Base::bin_properties[oldpt.bin_index].rw_connectivity.end()){
                    Base::bin_properties[oldpt.bin_index].rw_connectivity[-1].first++;
                    Base::bin_properties[oldpt.bin_index].rw_connectivity[-1].second += accepted;
                }
                else{
                    Base::bin_properties[oldpt.bin_index].rw_connectivity[-1] = {1,accepted};
                }
            }*/

            /*if(newpt.bin_index > oldpt.bin_index) Base::bin_properties[oldpt.bin_index].rw_trials[2]++;
            if(newpt.bin_index == oldpt.bin_index) Base::bin_properties[oldpt.bin_index].rw_trials[1]++;
            if(newpt.bin_index < oldpt.bin_index) Base::bin_properties[oldpt.bin_index].rw_trials[0]++;

            if(newpt.bin_index > oldpt.bin_index) Base::bin_properties[oldpt.bin_index].rw_success[2]+=accepted;
            if(newpt.bin_index == oldpt.bin_index) Base::bin_properties[oldpt.bin_index].rw_success[1]+=accepted;
            if(newpt.bin_index < oldpt.bin_index) Base::bin_properties[oldpt.bin_index].rw_success[0]+=accepted;*/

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
            //snap->points_history = points_history;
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

        /*Move_Set_Traits A;
        Move_Set_Traits::Move_Set<Physical_System::Conformation> B;
        std::get<0>(B.move_sets);*/

        WL_Radial::Parameters params_test_adaptative;
        WL_Radial::Physical_systems_parameters params_phy;
        WL_Radial::WL_DS_Parameters params_ds;
        WL_Radial::MS_controllers_parameters ms_controller_params;
        WL_Radial::Move_Set_Parameters ms_params;

        //params_phy[0].radius = 0.1;
        params_phy[0].dimension = dimension;
        //params_phy[0].proba_exploration = proba_exploration;
        //params_phy[0].adaptative = adaptative;
        //params_phy[0].proba_cone = proba_cone;

        double a = 0;
        double step = 0.1;
        double b = a + step;

        double epsilon = 0.00001;
        while(a<1 - epsilon){
            params_ds.base_ds_params.initial_bins.push_back({a,b});
            a = b;
            b = a +step;
        }


        params_ds.base_ds_params.gamma_0 = 1;
        params_ds.base_ds_params.learning_rate = -1;
        params_ds.base_ds_params.histo_check_frequency = 100;
        params_ds.base_ds_params.flat_histogram_threshold = flat_hist;
        params_ds.base_ds_params.density_updater_type = 2;
        params_ds.base_ds_params.accept_new_bins = true;
        params_ds.base_ds_params.energy_levels_continuous = true;
        params_ds.base_ds_params.new_bins_size = 0.1;

        //using ctrl_params_grad = decltype(std::get<0>(ms_params[0].params));

        Gaussian_Move_Set_Controller<Physical_System::Conformation>::Parameters ms_controller_params_;

        ms_controller_params[0] = ms_controller_params_;

        ms_params[0].coords_to_remove = {};


        params_test_adaptative.save_type = DoS_save_frequency_type::Log_scale;
        params_ds.base_ds_params.save_events = false;
        params_test_adaptative.save_rate = 1.005;
        params_test_adaptative.debug_display_rate = 100000;

        params_test_adaptative.roll_back_check_frequency = 2000;
        //params_test.WL_DS_params
        WL_Radial WL_test_radial(params_test_adaptative,params_ds,params_phy,ms_controller_params,ms_params);
        WL_test_radial.run_WL(num_steps);

        std::string err_filename = output_prefix+ "error_" + filename;
        std::ofstream err_file;
        err_file.open (err_filename);

        std::string hist_filename = output_prefix+"history_" + filename;
        std::ofstream hist_file;
        hist_file.open (hist_filename);

        std::string climbs_filename = output_prefix+"climbs_" + filename;
        std::ofstream climbs_file;
        climbs_file.open (climbs_filename);

        std::string descents_filename = output_prefix+"descents_" + filename;
        std::ofstream descents_file;
        descents_file.open (descents_filename);

        std::string connectivity_filename = output_prefix+"connectivity_" + filename;
        std::ofstream connectivity_file;
        connectivity_file.open (connectivity_filename);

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

            boost::multiprecision::mpfr_float error = 0;
            for(int i = 0; i < snap.ds_snapshot.bin_properties.size();i++){
                double bin_up = snap.ds_snapshot.bin_ranges[i].second;
                double bin_down = snap.ds_snapshot.bin_ranges[i].first;
                boost::multiprecision::mpfr_float proba = std::pow(bin_up,dimension/2.) - std::pow(bin_down,dimension/2.);
                boost::multiprecision::mpfr_float estimated = boost::multiprecision::exp(log_theta[i] - max) / tot;
                //std::cout << estimated << " " << proba << std::endl;
                error += boost::multiprecision::abs(estimated - proba)/proba;// + boost::multiprecision::abs(estimated - proba)/estimated;
            }
            error = error / snap.ds_snapshot.bin_properties.size();
            //std::cout << "step " << snap.ds_snapshot.num_steps << " error " << error << std::endl;
            err_file << snap.ds_snapshot.num_steps << " " << error.convert_to<double>() << std::endl;


            hist_file << snap.ds_snapshot.num_steps << " ";
            /*for(int i = 0; i < snap.ds_snapshot.points_history.size();i++){
                hist_file << snap.ds_snapshot.points_history[i] << " ";
                //std::cout << snap.ds_snapshot.points_history[i] << " ";
            }*/
            hist_file << std::endl;

            double e = error.convert_to<double>();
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

        for(int i =0; i< snap.ds_snapshot.bin_properties.size();i++){
            connectivity_file << snap.ds_snapshot.bin_ranges[i].first << " " << snap.ds_snapshot.bin_ranges[i].second
                              << " " << snap.ds_snapshot.bin_properties[i].rw_trials << " ";
            for(auto& c : snap.ds_snapshot.bin_properties[i].rw_connectivity){
                connectivity_file << c.first << " " << c.second.first << " " << c.second.second << " ";
            }
            connectivity_file << std::endl;
        }


        err_file.close();
        hist_file.close();
        climbs_file.close();
        descents_file.close();
        connectivity_file.close();

    }

    int dimension;
    bool use_cone;
    bool allow_splitting;

    double proba_cone;
    double proba_exploration;
    double gaussian_sigma;
    bool adaptative;

    double flat_hist;

    std::string output_prefix;
    std::string filename;

    std::vector<std::pair<double,uint64_t>> error_res;
};



int main(int argc, char* argv[]){

    namespace po = boost::program_options;

    /*uint64_t num_steps;
    int num_repeats;
    int dim;
    int use_cone;
    int allow_split;
    double proba_cone = 0.5;
    double proba_gaussian = 0.1;
    double flat_hist = 0.1;
    double gaussian_sigma;*/
    Parameters params;


    po::options_description desc("Allowed options");
    desc.add_options()
            ("help,h", "produce help message")
            ("num_steps,n", po::value<uint64_t>(&params.num_steps)->default_value(1000000),  "number of steps")
            ("num_repeats,r", po::value<int>(&params.num_repeats)->default_value(1), "number of repeats for the computation of the average error")
            ("dim,d", po::value<int>(&params.dim)->default_value(20), "dimension of the system")
            ("cone", po::value<int>(&params.use_cone)->default_value(1), "use cone")
            ("splitting", po::value<int>(&params.allow_split)->default_value(0), "allow splitting bins")
            ("proba_cone", po::value<double>(&params.proba_cone)->default_value(0.5), "probability of using a cone when not using guassian move")
            ("proba_gaussian", po::value<double>(&params.proba_gaussian)->default_value(0), "probability to use a gaussian move")
            ("gaussian_sigma", po::value<double>(&params.gaussian_sigma)->default_value(0.1), "variance for gaussian move")
            ("flat_hist", po::value<double>(&params.flat_hist)->default_value(0.1), "flat histogram threshold")
            ("output_prefix",po::value<std::string>(&params.output)->default_value(""),"output prefix")
            ;

    po::variables_map vm;
    po::store(po::parse_command_line(argc, argv, desc), vm);
    po::notify(vm);

    if (vm.count("help")) {
        std::cout << desc << "\n";
        return 1;
    }

    Energy_Well_Simulation_No_Overstep sim(params);
    Energy_Well_Simulation_Gaussian sim2(params);
    Energy_Well_Simulation_No_Overstep_Cone sim3(params);
    sim3.run(params.num_steps);

    //return -1;

}
