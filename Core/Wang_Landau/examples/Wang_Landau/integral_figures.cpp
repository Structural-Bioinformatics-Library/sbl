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

#include <Eigen/Eigen>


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
    std::string output_prefix;
    double T;

    std::string get_filename(){
        return output_prefix + "I2D"+ "_use_cone_" + std::to_string(use_cone)
                + "_allow_split_" + std::to_string(allow_split) + "_proba_cone_" + std::to_string(proba_cone)
                + "_proba_gaussian_" + std::to_string(proba_gaussian) + "_sigma_" + std::to_string(gaussian_sigma)
                + "_flat_hist_" + std::to_string(flat_hist)
                + ".txt";
    }
};


class I2D_Simulation{
public:

    I2D_Simulation(Parameters params):
        dimension(2),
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
        };

    public:

        Physical_System(Initial_Parameters params):
            dim(2)
        {
        }

        void compute_energy(Conformation* conf){
            double x1 = conf->data[0];
            double x2 = conf->data[1];

            double x1_2 = x1 * x1;
            double x1_5 = std::pow(x1,5);
            double x1_6 = x1_5 * x1;


            double x2_2 = x2*x2;
            double x2_3 = x2_2*x2;

            double A = (x1_6 - x1*x2_3 + x1_2*x2 + 2*x1);
            double B = sin(4*x1 + 1) * cos(4*x2);


            double dAdx1 = 6*x1_5 - x2_3 + 2*x1*x2 + 2;
            double dAdx2 = -x1*3*x2_2 + x1_2;

            double dBdx1 = 4*cos(4*x1 + 1)*cos(4*x2);
            double dBdx2 = -4*sin(4*x1 + 1)*sin(4*x2);

            conf->energy = A*B;


            conf->grad[0] = A*dBdx1 + dAdx1*B;

            conf->grad[1] = A*dBdx2 + dAdx2*B;

        }

        virtual bool check_boundary_condition_fast(const Conformation* const pt) final{
            for(int i =0; i < 2; i++){
                if (pt->data[i] < -1 || pt->data[i]>1) return false;
            }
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



    typedef T_Wang_Landau<Physical_System,Move_Set_Traits> WL_2DIntegral;

    void run(uint64_t num_steps){

        /*Move_Set_Traits A;
        Move_Set_Traits::Move_Set<Physical_System::Conformation> B;
        std::get<0>(B.move_sets);*/

        WL_2DIntegral::Parameters params_test_adaptative;
        WL_2DIntegral::Physical_systems_parameters params_phy;
        WL_2DIntegral::WL_DS_Parameters params_ds;
        WL_2DIntegral::MS_controllers_parameters ms_controller_params;
        WL_2DIntegral::Move_Set_Parameters ms_params;


        /*double a = 0;
        double step = 0.1;
        double b = a + step;

        double epsilon = 0.00001;
        while(a<1 - epsilon){
            params_ds.base_ds_params.initial_bins.push_back({a,b});
            a = b;
            b = a +step;
        }*/


        params_ds.base_ds_params.gamma_0 = 1;
        params_ds.base_ds_params.learning_rate = -1;
        params_ds.base_ds_params.histo_check_frequency = 1000;
        params_ds.base_ds_params.flat_histogram_threshold = flat_hist;
        params_ds.base_ds_params.density_updater_type = 2;
        params_ds.base_ds_params.accept_new_bins = true;
        params_ds.base_ds_params.energy_levels_continuous = true;
        params_ds.base_ds_params.new_bins_size = 0.1;

        params_ds.integration_function = [](const auto& x){return x.pt->energy;};
        params_ds.integrate_function = true;

        //params_ds.base_ds_params.one_over_t_algo = WL_Radial::WL_DS_Parameters::One_Over_t_Policy::One_Over_t_Deterministic;

        //using ctrl_params_grad = decltype(std::get<0>(ms_params[0].params));

        T_No_Overstep_Cone_Move_Set_Controller<Physical_System::Conformation>::Parameters ms_controller_params_;

        //ms_controller_params_.proba_exploration = proba_exploration;
        ms_controller_params_.proba_cone = proba_cone;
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
        WL_2DIntegral WL_test_radial(params_test_adaptative,params_ds,params_phy,ms_controller_params,ms_params);
        WL_test_radial.run_WL(num_steps);

        std::string res_filename = "error_" + filename;
        std::ofstream res_file;
        res_file.open (res_filename);

        /*std::string hist_filename = "history_" + filename;
        std::ofstream hist_file;
        hist_file.open (hist_filename);

        std::string climbs_filename = "climbs_" + filename;
        std::ofstream climbs_file;
        climbs_file.open (climbs_filename);

        std::string descents_filename = "descents_" + filename;
        std::ofstream descents_file;
        descents_file.open (descents_filename);*/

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

            boost::multiprecision::mpfr_float I_estimated;

            for(int i = 0; i < snap.ds_snapshot.bin_properties.size();i++){
                double bin_up = snap.ds_snapshot.bin_ranges[i].second;
                double bin_down = snap.ds_snapshot.bin_ranges[i].first;
                boost::multiprecision::mpfr_float estimated = boost::multiprecision::exp(log_theta[i] - max) / tot;

                I_estimated += 4*estimated*snap.ds_snapshot.bin_properties[i].f_accumulate / (double)snap.ds_snapshot.bin_properties[i].num_f_eval;
                //std::cout << snap.ds_snapshot.bin_properties[i].f_accumulate << " "<< (double)snap.ds_snapshot.bin_properties[i].num_f_eval << std::endl;
                //std::cout << estimated << " " << proba << std::endl;
                //error += boost::multiprecision::abs(estimated - proba)/proba;// + boost::multiprecision::abs(estimated - proba)/estimated;
            }

            double I_true = -0.01797992646;
            std::cout << I_true << " " << I_estimated << "\n";
            double error = std::abs(I_true - I_estimated.convert_to<double>())/std::abs(I_true);
            std::cout << "step " << snap.ds_snapshot.num_steps << " error "  << error << "\n";
            res_file << snap.ds_snapshot.num_steps << " " << error << std::endl;


            /*hist_file << snap.ds_snapshot.num_steps << " ";
            for(int i = 0; i < snap.ds_snapshot.points_history.size();i++){
                hist_file << snap.ds_snapshot.points_history[i] << " ";
                //std::cout << snap.ds_snapshot.points_history[i] << " ";
            }
            hist_file << std::endl;*/

            double e = error;//.convert_to<double>();
            error_res.push_back({e,snap.ds_snapshot.num_steps});
        }

        //last snapshot for climbs and stuff:
        auto snap = WL_test_radial.get_snapshots()[WL_test_radial.get_snapshots().size()-1];
        /*for(auto c: snap.ds_snapshot.climbs){
            if(c.second > 0)
                climbs_file << c.first << " " << c.second << std::endl;
        }
        for(auto c: snap.ds_snapshot.descents){
            if(c.second > 0)
                descents_file << c.first << " " << c.second << std::endl;
        }*/

        res_file.close();
        //hist_file.close();
        //climbs_file.close();
        //descents_file.close();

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
};

double I2D_Simulation::Move_Set_Selector_Local::proba_gaussian = 0.5;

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
            ("proba_gaussian", po::value<double>(&params.proba_gaussian)->default_value(0.1), "probability to use a gaussian move")
            ("gaussian_sigma", po::value<double>(&params.gaussian_sigma)->default_value(0.1), "variance for gaussian move")
            ("flat_hist", po::value<double>(&params.flat_hist)->default_value(0.1), "flat histogram threshold")
            ("output_prefix", po::value<std::string>(&params.output_prefix)->default_value(""), "prefix to put in front of output files")
            ("T", po::value<double>(&params.T)->default_value(0.1), "temperature")
            ;

    po::variables_map vm;
    po::store(po::parse_command_line(argc, argv, desc), vm);
    po::notify(vm);

    if (vm.count("help")) {
        std::cout << desc << "\n";
        return 1;
    }

    I2D_Simulation sim(params);
    sim.run(params.num_steps);

    //return -1;

}
