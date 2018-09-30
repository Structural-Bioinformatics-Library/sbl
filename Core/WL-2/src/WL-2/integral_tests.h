#ifndef INTEGRAL_TESTS_H
#define INTEGRAL_TESTS_H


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


enum class RW_Type{
    Uniform,
    Normal_Law,
    Improved,
    Improved_Cone
};



class I1D{
public:

    class Energy_Calculator_1D{
    public:
        static void compute_energy(const std::vector<double>& pt, std::vector<double>& grad, double& energy){

            double x = pt[0];
            energy = (x*x*x*x*x - 4*x*x*x + x*x - x) * sin(4*x);
            grad[0] = (5*x*x*x*x - 4*3*x*x + 2*x -1) * sin(4*x) + (x*x*x*x*x - 4*x*x*x + x*x - x) * 4*cos(4*x);

        }
    };

    class Physical_System: public Default_Physical_System<Energy_Calculator_1D>{
    public:
        typedef Default_Physical_System<Energy_Calculator_1D> Base;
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
            return (pt->get_data()[0] < 2 && pt->get_data()[0] > -2);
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

    std::vector<std::pair<uint64_t,double>> run(uint64_t num_steps){
        WL_Radial::Initial_Parameters params_test_adaptative;
        WL_Radial::Physical_systems_initial_parameters params_phy;
        WL_Radial::WL_DS_Initial_Parameters params_ds;

        params_phy[0].radius = 0.1;
        params_phy[0].dimension = 1;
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
        params_ds.base_ds_params.flat_histogram_threshold = 0.1;
        params_ds.base_ds_params.density_updater_type = 2;
        params_ds.base_ds_params.accept_new_bins = true;
        params_ds.base_ds_params.energy_levels_continuous = true;
        params_ds.base_ds_params.new_bins_size = 0.5;


        params_test_adaptative.allow_splitting = false;
        params_test_adaptative.bin_splits_stopping_time = 1;
        params_test_adaptative.bin_split_check_frequency = 10000;//10000;
        params_test_adaptative.start_radius = 0.05;
        params_test_adaptative.use_cone = false;

        params_test_adaptative.save_type = DoS_save_frequency_type::Log_scale;
        params_ds.base_ds_params.save_events = false;
        //params_test_adaptative.save_frequency = 2;
        params_test_adaptative.save_rate = 1.1;
        params_test_adaptative.debug_display_rate = 100000;

        params_test_adaptative.roll_back_check_frequency = 200000;
        //params_test.WL_DS_params
        WL_Radial WL_test_radial(params_test_adaptative,params_phy,params_ds);
        WL_test_radial.run_WL(num_steps);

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

                integral_res += estimated.convert_to<double>() * snap.ds_snapshot.bin_properties[i].energy_average;
                //integral_res += estimated * bin_up;
            }
            double interval_size = 4;
            integral_res = integral_res * interval_size;

            double true_val = 1.63564436296;
            double frac_err = std::abs(true_val - integral_res.convert_to<double>()) / std::abs(true_val);
            std::cout << "step " << snap.ds_snapshot.num_steps << " integral" << integral_res << std::endl;

            error.push_back({snap.ds_snapshot.num_steps,frac_err});

        }

        return error;
    }
};



class I2D{
public:

    class Energy_Calculator_2D{
    public:
        static void compute_energy(const std::vector<double>& pt, std::vector<double>& grad, double& energy){

            double x1 = pt[0];
            double x2 = pt[1];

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

            energy = A*B;


            grad[0] = A*dBdx1 + dAdx1*B;

            grad[1] = A*dBdx2 + dAdx2*B;

            //std::cout << "x1,x2: (" <<x1 << "," << x2 << ")  grad: (" << grad[0] << "," << grad[1] << ") \n";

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

    typedef T_Wang_Landau_2_Adaptative_Hess<Physical_System> WL;

    std::vector<std::pair<uint64_t,double>> run(uint64_t num_steps,RW_Type type){
        WL::Initial_Parameters params_test_adaptative;
        WL::Physical_systems_initial_parameters params_phy;
        WL::WL_DS_Initial_Parameters params_ds;

        params_phy[0].radius = 1;
        params_phy[0].dimension = 2;
        if(type == RW_Type::Improved || type == RW_Type::Improved_Cone)
            params_phy[0].proba_exploration = 1;
        if(type == RW_Type::Normal_Law)
            params_phy[0].proba_exploration = 1;
        if(type == RW_Type::Uniform)
            std::cout << "uniform not supproted yet!";
        params_phy[0].adaptative = false;

        params_ds.base_ds_params.gamma_0 = 1;
        params_ds.base_ds_params.learning_rate = -1;
        params_ds.base_ds_params.histo_check_frequency = 1000;
        params_ds.base_ds_params.flat_histogram_threshold = 0.1;
        params_ds.base_ds_params.flat_histogram_policy = WL::WL_DS_Initial_Parameters::Flat_Histogram_Policy::Fixed_Rate;
        params_ds.base_ds_params.one_over_t_algo = WL::WL_DS_Initial_Parameters::One_Over_t_Policy::One_Over_t_Switch;
        //params_ds.base_ds_params.histogram_rate = 0.2;
        params_ds.base_ds_params.density_updater_type = 2;
        params_ds.base_ds_params.accept_new_bins = true;
        params_ds.base_ds_params.energy_levels_continuous = true;
        params_ds.base_ds_params.new_bins_size = 0.1;


        params_test_adaptative.allow_splitting = false;
        params_test_adaptative.bin_splits_stopping_time = 1;
        params_test_adaptative.bin_split_check_frequency = 10000;//10000;
        params_test_adaptative.start_radius = 0.05;
        params_test_adaptative.use_cone = false;
        if(type == RW_Type::Improved_Cone)
            params_test_adaptative.use_cone = true;

        params_test_adaptative.save_type = DoS_save_frequency_type::Log_scale;
        params_ds.base_ds_params.save_events = false;
        params_test_adaptative.save_rate = 1.005;
        params_test_adaptative.debug_display_rate = 1000000;

        params_test_adaptative.roll_back_check_frequency = 200000;
        //params_test.WL_DS_params
        WL WL_test_radial(params_test_adaptative,params_phy,params_ds);
        WL_test_radial.run_WL(num_steps);//20000000);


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
                //std::cout << snap.ds_snapshot.bin_properties[i].energy_average << "    " << (bin_up + bin_down)/2 << std::endl;
                //integral_res += estimated * bin_up;
            }
            double interval_size = 4;
            integral_res = integral_res * interval_size;

            double true_val = -0.01797992646;
            double frac_err = std::abs(true_val - integral_res.convert_to<double>()) / std::abs(true_val);
            std::cout << "step " << snap.ds_snapshot.num_steps << " error " << frac_err << "   integral " << integral_res << std::endl;

            error.push_back({snap.ds_snapshot.num_steps,frac_err});
        }

        return error;
    }

};


class InD{
public:

    class Energy_Calculator_nD{
    public:
        static void compute_energy(const std::vector<double>& pt, std::vector<double>& grad, double& energy){

            double x1 = pt[0];
            double x2 = pt[1];

            energy = (std::pow(x1,6) - x1 * std::pow(x2,3) + std::pow(x1,2) * x2 + 2*x1)
                    *sin(4*x1 + 1) * cos(4 * x2);


            grad[0] = (std::pow(x1,6) - x1 * std::pow(x2,3) + std::pow(x1,2) * x2 + 2*x1)
                    *4 * cos(4*x1 + 1) * cos(4 * x2)
                    + (6*std::pow(x1,5) - std::pow(x2,3) + 2*x1 * x2 + 2)
                    *sin(4*x1 + 1) * cos(4 * x2);

            grad[1] = (std::pow(x1,6) - x1 * std::pow(x2,3) + std::pow(x1,2) * x2 + 2*x1)
                    *sin(4*x1 + 1) * (-4)*sin(4 * x2)
                    + (- x1 * 3*std::pow(x2,2) + std::pow(x1,2))
                    *sin(4*x1 + 1) * cos(4 * x2);

        }
    };

    class Physical_System: public Default_Physical_System<Energy_Calculator_nD>{
    public:
        typedef Default_Physical_System<Energy_Calculator_nD> Base;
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
            for(int i = 0; i < dim; i++){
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
        WL_Radial::Initial_Parameters params_test_adaptative;
        WL_Radial::Physical_systems_initial_parameters params_phy;
        WL_Radial::WL_DS_Initial_Parameters params_ds;

        params_phy[0].radius = 0.1;
        params_phy[0].dimension = 2;
        params_phy[0].proba_exploration = 1;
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


        params_ds.base_ds_params.gamma_0 = std::exp(1);
        params_ds.base_ds_params.learning_rate = -1;
        params_ds.base_ds_params.histo_check_frequency = 1000;
        params_ds.base_ds_params.flat_histogram_threshold = 0.1;
        params_ds.base_ds_params.density_updater_type = 2;
        params_ds.base_ds_params.accept_new_bins = true;
        params_ds.base_ds_params.energy_levels_continuous = true;
        params_ds.base_ds_params.new_bins_size = 0.005;


        params_test_adaptative.allow_splitting = false;
        params_test_adaptative.bin_splits_stopping_time = 1;
        params_test_adaptative.bin_split_check_frequency = 10000;//10000;
        params_test_adaptative.start_radius = 0.05;
        params_test_adaptative.use_cone = false;

        params_test_adaptative.save_type = DoS_save_frequency_type::Normal_scale;
        params_ds.base_ds_params.save_events = false;
        params_test_adaptative.save_frequency = 1000000;
        params_test_adaptative.debug_display_rate = 100000;

        params_test_adaptative.roll_back_check_frequency = 200000;
        //params_test.WL_DS_params
        WL_Radial WL_test_radial(params_test_adaptative,params_phy,params_ds);
        WL_test_radial.run_WL(1000000000);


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

                integral_res += estimated.convert_to<double>() * (bin_up + bin_down)/2;
                //integral_res += estimated * bin_up;
            }
            double interval_size = 4;
            integral_res = integral_res * interval_size;
            std::cout << "step " << snap.ds_snapshot.num_steps << " integral" << integral_res << std::endl;

        }
    }
};


#endif // INTEGRAL_TESTS_H
