#include <iostream>
#include <random>
#include <vector>
#include <list>
#include <chrono>
#include <fstream>
#include <string>
#include <sstream>


#include <SBL/CSB/Wang_Landau.hpp>
#include <SBL/CSB/Gaussian_move_set.hpp>
#include <SBL/CSB/No_overstep_cone_move_set.hpp>
#include <SBL/CSB/Combined_move_set.hpp>


#include "boost/program_options.hpp"
#include <boost/format.hpp>
#include <boost/archive/xml_iarchive.hpp>
#include <boost/archive/xml_oarchive.hpp>
#include <boost/serialization/vector.hpp>
#include <boost/numeric/interval.hpp>
#include <boost/circular_buffer.hpp>

#include <omp.h>



#include <iostream>
#include <fstream>

using namespace SBL::GT;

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
    std::string output_names;

    std::string get_filename(){
        return output_names + "gaussian_dim_" + std::to_string(dim) + "_use_cone_" + std::to_string(use_cone)
                + "_allow_split_" + std::to_string(allow_split) + "_proba_cone_" + std::to_string(proba_cone)
                + "_proba_gaussian_" + std::to_string(proba_gaussian) + "_sigma_" + std::to_string(gaussian_sigma)
                + "_flat_hist_" + std::to_string(flat_hist) + ".txt";
    }
};


class Gaussian_Integration_Simulation{
public:

    Gaussian_Integration_Simulation(Parameters params):
        dimension(params.dim),
        use_cone(params.use_cone),
        allow_splitting(params.allow_split),
        proba_cone(params.proba_cone),
        proba_exploration(params.proba_gaussian),
        gaussian_sigma(params.gaussian_sigma),
        adaptative(false),
        flat_hist(params.flat_hist),
        filename(params.get_filename())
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
            double sigma = std::sqrt(0.4);
        };

    public:

        Physical_System(Initial_Parameters params):
            dim(params.dimension),sigma(params.sigma)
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
        }

        virtual bool check_boundary_condition_fast(const Conformation* const pt) final{
            return std::sqrt(pt->energy) < 10;
            /*for(int i = 0; i < dim; i++){
                if(pt->get_data()[i] > 10 || pt->get_data()[i] < -10)
                    return false;
            }*/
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

        unsigned int get_dimension(){
            return dim;
        }

        int dim;
        double sigma;
    };


    //here, we choose to use the Gaussian move set with probability proba_gaussian, which is 0.5 by default
    class Move_Set_Selector_Local{
    public:
        std::array<double,2> operator()(auto* const startingConf, auto* const newConformation,
                                        auto& move_params, auto* physical_system,auto move_sets) const{
            std::array<double,2> selector;
            selector[0] = 1 -  proba_gaussian;
            selector[1] = proba_gaussian;
            return selector;
        }

        static double proba_gaussian;
    };

    //in the composition data structures, indice 0 zill be no_overstep, indice 1 for Gaussian
    using Move_Set_Traits = T_Combined_Move_Set_Traits_WL<Move_Set_Selector_Local,No_Overstep_Cone_Move_Set_Traits,Gaussian_Move_Set_Traits>;



    typedef T_Wang_Landau<Physical_System,Move_Set_Traits> WL_Gaussian_Integration;
    //typedef T_Wang_Landau<Physical_System,Move_Set_Traits> WL_Radial;

    void run(uint64_t num_steps){

        /*Move_Set_Traits A;
        Move_Set_Traits::Move_Set<Physical_System::Conformation> B;
        std::get<0>(B.move_sets);*/

        WL_Gaussian_Integration::Parameters params_test_adaptative;
        WL_Gaussian_Integration::Physical_systems_parameters params_phy;
        WL_Gaussian_Integration::WL_DS_Parameters params_ds;
        WL_Gaussian_Integration::MS_controllers_parameters ms_controller_params;
        WL_Gaussian_Integration::Move_Set_Parameters ms_params;

        //params_phy[0].radius = 0.1;
        params_phy[0].dimension = dimension;
        //params_phy[0].proba_exploration = proba_exploration;
        //params_phy[0].adaptative = adaptative;
        //params_phy[0].proba_cone = proba_cone;

        /*double a = 0;
        double step = 0.1;
        double b = a + step;

        double epsilon = 0.00001;
        while(a<1 - epsilon){
            params_ds.base_ds_params.initial_bins.push_back({a,b});
            a = b;
            b = a +step;
        }*/


        params_ds.base_ds_params.gamma_0 = 0.1;
        params_ds.base_ds_params.learning_rate = -1;
        params_ds.base_ds_params.histo_check_frequency = 100;
        params_ds.base_ds_params.flat_histogram_threshold = flat_hist;
        params_ds.base_ds_params.density_updater_type = 2;
        params_ds.base_ds_params.accept_new_bins = true;
        params_ds.base_ds_params.energy_levels_continuous = true;
        params_ds.base_ds_params.new_bins_size = 10;


        params_ds.integration_function = [](const auto& x){
            double sigma = 0.4;
            int dim = x.pt->data.size();
            return std::exp(-x.energy/2/sigma/sigma)/std::pow(2*M_PI*sigma*sigma,dim/2.);
        };
        params_ds.integrate_function = true;


        T_No_Overstep_Cone_Move_Set_Controller<Physical_System::Conformation>::Parameters ms_controller_params_;

        //ms_controller_params_.proba_exploration = proba_exploration;
        //ms_controller_params_.adaptative = adaptative;
        ms_controller_params_.proba_cone = proba_cone;
        //ms_controller_params_.radius = gaussian_sigma;
        ms_controller_params_.allow_splitting = allow_splitting;
        //std::cout << " allow_spl" << allow_split
        ms_controller_params_.update_stopping_time = 7;
        ms_controller_params_.update_parameters_frequency = 10000;
        ms_controller_params_.use_cone = use_cone;
        ms_controller_params_.reduced_dimension = dimension;

        std::get<0>(ms_controller_params[0].params) = ms_controller_params_;
        std::get<0>(ms_params[0].params).coords_to_remove = {};


        //Gaussian Move Set
        std::get<1>(ms_controller_params[0].params).sigma = gaussian_sigma;
        std::get<1>(ms_params[0].params).coords_to_remove = {};

        Move_Set_Selector_Local::proba_gaussian = proba_exploration;


        params_test_adaptative.save_type = DoS_save_frequency_type::Log_scale;
        params_ds.base_ds_params.save_events = false;
        params_test_adaptative.save_rate = 1.005;
        params_test_adaptative.debug_display_rate = 100000;

        params_test_adaptative.roll_back_check_frequency = 2000;
        //params_test.WL_DS_params
        WL_Gaussian_Integration WL_test_radial(params_test_adaptative,params_ds,params_phy,ms_controller_params,ms_params);
        WL_test_radial.run_WL(num_steps);

        std::string res_filename = "integral_" + filename;
        std::ofstream res_file;
        res_file.open (res_filename);

        /*std::string hist_filename = "history_" + filename;
        std::ofstream hist_file;
        hist_file.open (hist_filename);*/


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
            boost::multiprecision::mpfr_float I_f = 0;
            for(int i = 0; i < snap.ds_snapshot.bin_properties.size();i++){
                double bin_up = snap.ds_snapshot.bin_ranges[i].second;
                double bin_down = snap.ds_snapshot.bin_ranges[i].first;
                if(bin_down < 0) bin_down = 0;
                boost::multiprecision::mpfr_float proba = std::pow(bin_up,dimension/2.) - std::pow(bin_down,dimension/2.);
                boost::multiprecision::mpfr_float estimated = boost::multiprecision::exp(log_theta[i] - max) / tot;
                I_f += get_ball_volume(10,dimension) * estimated * snap.ds_snapshot.bin_properties[i].f_accumulate / snap.ds_snapshot.bin_properties[i].num_f_eval;
                std::cout << "["<<bin_down<<","<<bin_up<<"]  "
                          <<   get_ball_volume(10,dimension) * estimated * snap.ds_snapshot.bin_properties[i].f_accumulate / snap.ds_snapshot.bin_properties[i].num_f_eval
                          << "   " << (get_ball_volume(std::sqrt(bin_up),dimension) -get_ball_volume(std::sqrt(bin_down),dimension)) * snap.ds_snapshot.bin_properties[i].f_accumulate / (double)snap.ds_snapshot.bin_properties[i].num_f_eval
                          <<std::endl;
                //std::cout << estimated << " " << proba << std::endl;
                //error += boost::multiprecision::abs(estimated - proba)/proba;// + boost::multiprecision::abs(estimated - proba)/estimated;
            }
            std::cout << "integral " << I_f <<  std::endl;
            //error = error / snap.ds_snapshot.bin_properties.size();
            //std::cout << "step " << snap.ds_snapshot.num_steps << " error " << error << std::endl;
            res_file << snap.ds_snapshot.num_steps << " " << I_f.convert_to<double>() << std::endl;


            /*hist_file << snap.ds_snapshot.num_steps << " ";
            for(int i = 0; i < snap.ds_snapshot.points_history.size();i++){
                hist_file << snap.ds_snapshot.points_history[i] << " ";
                //std::cout << snap.ds_snapshot.points_history[i] << " ";
            }
            hist_file << std::endl;*/

            double e = error.convert_to<double>();
            error_res.push_back({e,snap.ds_snapshot.num_steps});
        }

        //last snapshot for climbs and stuff:
        auto last_snap = WL_test_radial.get_snapshots()[WL_test_radial.get_snapshots().size()-1];

        std::string climbs_filename = "climbs_" + filename;
        std::string descents_filename = "descents_" + filename;
        std::string connectivity_filename = "connectivity_" + filename;

        WL_stats_serializer serializer;
        serializer.save_connectivity(connectivity_filename,last_snap);
        serializer.save_climbs(climbs_filename,last_snap);
        serializer.save_descents(descents_filename,last_snap);
        /*for(auto c: snap.ds_snapshot.climbs){
            if(c.second > 0)
                climbs_file << c.first << " " << c.second << std::endl;
        }
        for(auto c: snap.ds_snapshot.descents){
            if(c.second > 0)
                descents_file << c.first << " " << c.second << std::endl;
        }

        for(int i =0; i< snap.ds_snapshot.bin_properties.size();i++){
            connectivity_file << snap.ds_snapshot.bin_ranges[i].first << " " << snap.ds_snapshot.bin_ranges[i].second << " ";
            for(int j = 0; j < 3; j++){
                connectivity_file << snap.ds_snapshot.bin_properties[i].rw_trials[j] << " " << snap.ds_snapshot.bin_properties[i].rw_success[j] << " ";
            }
            connectivity_file << std::endl;
        }*/

        res_file.close();
        //hist_file.close();
        //climbs_file.close();
        //descents_file.close();
        //connectivity_file.close();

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

    std::string filename;

    std::vector<std::pair<double,uint64_t>> error_res;
};

double Gaussian_Integration_Simulation::Move_Set_Selector_Local::proba_gaussian = 0.5;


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
            ("dim,d", po::value<int>(&params.dim)->default_value(2), "dimension of the system")
            ("cone", po::value<int>(&params.use_cone)->default_value(1), "use cone")
            ("splitting", po::value<int>(&params.allow_split)->default_value(0), "allow splitting bins")
            ("proba_cone", po::value<double>(&params.proba_cone)->default_value(0.5), "probability of using a cone when not using guassian move")
            ("proba_gaussian", po::value<double>(&params.proba_gaussian)->default_value(0), "probability to use a gaussian move")
            ("gaussian_sigma", po::value<double>(&params.gaussian_sigma)->default_value(0.1), "variance for gaussian move")
            ("flat_hist", po::value<double>(&params.flat_hist)->default_value(0.1), "flat histogram threshold")
            ("output_names", po::value<std::string>(&params.output_names)->default_value(""), "prefix to put in front of output files")
            ;

    po::variables_map vm;
    po::store(po::parse_command_line(argc, argv, desc), vm);
    po::notify(vm);

    if (vm.count("help")) {
        std::cout << desc << "\n";
        return 1;
    }

    Gaussian_Integration_Simulation sim(params);
    sim.run(params.num_steps);

    //return -1;

}
