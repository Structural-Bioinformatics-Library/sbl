#ifndef FLAT_HIST_TEST_H
#define FLAT_HIST_TEST_H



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


#include <SBL/CSB/Adaptative_Move_Set.hpp>
//#include <SBL/CSB/curvature_move_set.h>

#include "2Dexample.h"

//#include "WL_density_of_states_updater.hpp"

#include <SBL/CSB/WL_v2.hpp>
//#include <SBL/CSB/WL_XML_Serializer.hpp>

//#include "BLN69_example.hpp"

#include "boost/program_options.hpp"
#include <boost/format.hpp>
#include <boost/archive/xml_iarchive.hpp>
#include <boost/archive/xml_oarchive.hpp>
#include <boost/serialization/vector.hpp>
#include <boost/numeric/interval.hpp>

#include <omp.h>

//DEBUG
//#include "SFML/Graphics.hpp"
//#include <SFML/Window.hpp>

#include <iostream>
#include <fstream>


class Flat_Hist_Figure{
public:

    class Energy_Calculator_2D{
    public:
        static void compute_energy(const std::vector<double>& pt, std::vector<double>& grad, double& energy){

            /*double x1 = pt[0];
            double x2 = pt[1];

            double x1_2 = x1 * x1;
            double x1_5 = std::pow(x1,5);
            double x1_6 = x1_5 * x1;


            double x2_2 = x2 * x2;
            double x2_3 = x2_2 * x2;

            double A = (x1_6 - x1 * x2_3 + x1_2 * x2 + 2*x1);
            double B = sin(4*x1 + 1) * cos(4 * x2);

            energy = A
                    *B;


            grad[0] = A
                    *4 * cos(4*x1 + 1) * cos(4 * x2)
                    + (6*x1_5 - x2_3 + 2*x1 * x2 + 2)
                    *B;

            grad[1] = A
                    *sin(4*x1 + 1) * (-4)*sin(4 * x2)
                    + (- x1 * 3*x2_2 + x1_2)
                    *B;*/

            energy = pt[0] * pt[0];// + pt[1]*pt[1];
            grad[0] = 2* pt[0];
            grad[1] = 0;//2* pt[1];

        }
    };

    class Physical_System: public Default_Physical_System<Energy_Calculator_2D>{
    public:
        typedef Default_Physical_System<Energy_Calculator_2D> Base;
        typedef Base::Move_Set Move_Set;
        typedef Base::Conformation Conformation;
        typedef Base::Initial_Parameters Initial_Parameters;

    public:

        Physical_System(Initial_Parameters params):
            Base::Default_Physical_System(params),
            dim(params.dimension)
        {
            init_internal_conf();
        }

        virtual bool check_boundary_condition_fast(const Conformation* const pt) final{
            //TODO non symetric space
            //return pt->data[0] > 0 && pt->data[0] < 1;
            bool in_domain = true;
            for(int i = 0; i < 2; i++){
                if (pt->get_data()[i] > 1 || pt->get_data()[i] < -1)
                    in_domain = false;
            }
            return in_domain;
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
            conf->compute_energy();
        }

        void init_internal_conf(){

            Base::move_set_internal_conf.get_data().resize(dim);
            Base::move_set_internal_conf.get_grad().resize(dim);

        }

        unsigned int get_dimension(){
            return dim;
        }

        int dim;
    };

    typedef T_Wang_Landau_2_Adaptative_Hess<Physical_System> WL_Radial;

    void run(){

        int num_trials = 4;

        /*create_figure(WL_Radial::WL_DS_Initial_Parameters::Flat_Histogram_Policy::Fixed_Rate,
                              0,WL_Radial::WL_DS_Initial_Parameters::One_Over_t_Policy::One_Over_t_Switch,num_trials,"fixed_flat_hist");*/

        create_figure(WL_Radial::WL_DS_Initial_Parameters::Flat_Histogram_Policy::Fixed_Rate,
                      0,WL_Radial::WL_DS_Initial_Parameters::One_Over_t_Policy::One_Over_t_Switch,num_trials,"fixed_flat_hist_switch");

        create_figure(WL_Radial::WL_DS_Initial_Parameters::Flat_Histogram_Policy::Fixed_Rate,
                      0,WL_Radial::WL_DS_Initial_Parameters::One_Over_t_Policy::One_Over_t_Deterministic,num_trials,"fixed_flat_deterministic");


        /*double rate = 0.5;

        create_figure(WL_Radial::WL_DS_Initial_Parameters::Flat_Histogram_Policy::Exponential_Rate,
                      rate,WL_Radial::WL_DS_Initial_Parameters::One_Over_t_Policy::One_Over_t_Switch,num_trials,"exp_flat_hist_05");
        create_figure(WL_Radial::WL_DS_Initial_Parameters::Flat_Histogram_Policy::Polynomial_Rate,
                      rate,WL_Radial::WL_DS_Initial_Parameters::One_Over_t_Policy::One_Over_t_Switch,num_trials,"poly_flat_hist_05");

        rate = 0.2;

        create_figure(WL_Radial::WL_DS_Initial_Parameters::Flat_Histogram_Policy::Exponential_Rate,
                      rate,WL_Radial::WL_DS_Initial_Parameters::One_Over_t_Policy::One_Over_t_Switch,num_trials,"exp_flat_hist_02");
        create_figure(WL_Radial::WL_DS_Initial_Parameters::Flat_Histogram_Policy::Polynomial_Rate,
                      rate,WL_Radial::WL_DS_Initial_Parameters::One_Over_t_Policy::One_Over_t_Switch,num_trials,"poly_flat_hist_02");*/
        /*create_figure(WL_Radial::WL_DS_Initial_Parameters::Flat_Histogram_Policy::Custom,
                      1,WL_Radial::WL_DS_Initial_Parameters::One_Over_t_Policy::Original_WL,num_trials,"custom_flat_hist");*/
    }

    void create_figure(WL_Radial::WL_DS_Initial_Parameters::Flat_Histogram_Policy FHP, double FH_Rate,
                       WL_Radial::WL_DS_Initial_Parameters::One_Over_t_Policy OOtP,int num_trials,std::string name){

        std::vector<std::vector<std::pair<uint64_t,double>>> error_vectors(num_trials);

        #pragma omp parallel for
        for(int i = 0; i < num_trials; i++){
            error_vectors[i] = run_internal(FHP, FH_Rate,OOtP);
        }

        std::vector<std::pair<uint64_t,double>> error = error_vectors[0]; // we run it once to get the correct size for the vector


        for(int i = 1; i < num_trials; i++){
            for(int j = 0; j < error.size(); j++)
                error[j].second += error_vectors[i][j].second;
        }
        for(int j = 0; j < error.size(); j++)
            error[j].second = error[j].second/num_trials;

        std::string filename = name + ".txt";
        std::ofstream myfile;
        myfile.open (filename);

        for(int i = 0; i < error.size(); i++){
            myfile << error[i].first << " " << error[i].second << std::endl;
            std::cout << error[i].first << " " << error[i].second << std::endl;
        }

        myfile.close();

    }

    std::vector<std::pair<uint64_t,double>> run_internal(WL_Radial::WL_DS_Initial_Parameters::Flat_Histogram_Policy FHP, double FH_Rate,
                                                         WL_Radial::WL_DS_Initial_Parameters::One_Over_t_Policy OOtP){
        WL_Radial::Initial_Parameters params_test_adaptative;
        WL_Radial::Physical_systems_initial_parameters params_phy;
        WL_Radial::WL_DS_Initial_Parameters params_ds;

        params_phy[0].radius = 0.1;
        params_phy[0].dimension = 2;
        params_phy[0].proba_exploration = 0.1;
        params_phy[0].adaptative = false;

        /*double a = 0.01;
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
        params_ds.base_ds_params.flat_histogram_threshold = 0.2;
        params_ds.base_ds_params.flat_histogram_policy = FHP;//WL_Radial::WL_DS_Initial_Parameters::Flat_Histogram_Policy::Exponential_Rate;
        params_ds.base_ds_params.one_over_t_algo = OOtP;//WL_Radial::WL_DS_Initial_Parameters::One_Over_t_Policy::One_Over_t_Switch;
        params_ds.base_ds_params.histogram_rate = FH_Rate;//0.2;
        params_ds.base_ds_params.custom_threshold = [](int n,double increment,int num_bins){
            return 0.1*(double)1./std::pow(n+1,1);
            //return std::pow(0.5,n);
        };

        params_ds.base_ds_params.density_updater_type = 2;
        params_ds.base_ds_params.accept_new_bins = true;
        params_ds.base_ds_params.energy_levels_continuous = true;
        params_ds.base_ds_params.new_bins_size = 0.5;


        params_test_adaptative.allow_splitting = false;
        params_test_adaptative.bin_splits_stopping_time = 1;
        params_test_adaptative.bin_split_check_frequency = 10000;//10000;
        params_test_adaptative.start_radius = 0.05;
        params_test_adaptative.use_cone = false;

        params_test_adaptative.save_type = DoS_save_frequency_type::Normal_scale;
        params_ds.base_ds_params.save_events = false;
        params_test_adaptative.save_frequency = 10000;
        params_test_adaptative.debug_display_rate = 1000000;

        params_test_adaptative.roll_back_check_frequency = 200000;
        //params_test.WL_DS_params
        WL_Radial WL_test_radial(params_test_adaptative,params_phy,params_ds);
        WL_test_radial.run_WL(1000000000);


        std::vector<std::pair<uint64_t,double>> error;

        //compute integral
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

            boost::multiprecision::mpfr_float integral_res = 0;
            //boost::multiprecision::mpfr_float error = 0;
            for(int i = 0; i < snap.ds_snapshot.bin_properties.size();i++){
                double bin_up = snap.ds_snapshot.bin_ranges[i].second;
                double bin_down = snap.ds_snapshot.bin_ranges[i].first;
                boost::multiprecision::mpfr_float estimated = boost::multiprecision::exp(log_theta[i] - max) / tot;

                integral_res += estimated.convert_to<double>() * snap.ds_snapshot.bin_properties[i].energy_average;//(bin_up + bin_down)/2;
                //integral_res += estimated.convert_to<double>() * (bin_up + bin_down)/2;
                //std::cout << snap.ds_snapshot.bin_properties[i].energy_average << "    " << snap.ds_snapshot.bin_properties[i].energy_average_num_pts << std::endl;
                //integral_res += estimated * bin_up;
            }
            double interval_size = 4;
            integral_res = integral_res * interval_size;

            double true_val = 2*0.666666666;//-0.01797992646;
            double frac_err = std::abs(true_val - integral_res.convert_to<double>()) / std::abs(true_val);
            //std::cout << "step " << snap.ds_snapshot.num_steps << " error " << frac_err << "   integral " << integral_res << std::endl;

            error.push_back({snap.ds_snapshot.num_steps,frac_err});

        }

        return error;
    }
};


#endif // FLAT_HIST_TEST_H
