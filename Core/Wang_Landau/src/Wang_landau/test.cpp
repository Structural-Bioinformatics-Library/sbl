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
//#include <SBL/CSB/surface_move_set.hpp>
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

#include "integral_tests.h"
#include "flat_hist_test.h"



//TODO: ising convergence/flat_hist
//TODO: example 2D convergence/bin splitting

//TODO list: save errors every 10000000 steps 



/*typedef T_Wang_Landau<generator_darting, Bin_builder_default, Default_density_updater_2,1> WL_Darting;
typedef T_Wang_Landau<generator_darting_ref, Bin_builder_default, Default_density_updater_2,1> WL_Darting_ref;// ie no darting

typedef T_Wang_Landau<generator_10D, Bin_builder_default, Default_density_updater_2,1> WL_10D;
typedef T_Wang_Landau<generator_2D_1, Bin_builder_default, Default_density_updater_2,1> WL_2D;

typedef T_Wang_Landau<Spin_conformation_generator<16>, Bin_builder_default, Default_density_updater_2,1> WL_Ising;*/

//typedef T_Wang_Landau_Default_2<Spin_conformation_generator<16>,Snapshot_Saver_XML_Default<Spin_conformation_generator<16> > > WL_Ising_2;
//typedef T_Wang_Landau_2<Physical_System_2D_1> WL_2D_2;
//typedef T_Wang_Landau_2_Adaptative<Physical_System_2D_1> WL_2D_2_adaptative;
//typedef T_Wang_Landau_2_Adaptative_Grad<Physical_System_2D> WL_2D_2_adaptative;

//typedef T_Wang_Landau_2_Adaptative_Hess<Physical_System_2D_Hess> WL_2D_2_adaptative;

typedef T_Wang_Landau_2_Adaptative_Hess<Physical_System_2D_Hess_Fast> WL_2D_2_adaptative;



class test_1D_1{
public:

    class Energy_Calculator_1D{
    public:
        static void compute_energy(const std::vector<double>& pt, std::vector<double>& grad, double& energy){
            //energy = pt[0]*pt[0];
            //grad[0] = 2*pt[0];
            //grad[1] = 0;
            /*double r2 = 0;
            for(int i = 0 ; i < pt.size(); i++){
                r2+=std::pow(pt[i] - 0.5,2);
            }
            //energy = std::pow(r2,10);
            energy = r2;

            for(int i = 0 ; i < pt.size(); i++){
                //grad[i] = 10*std::pow(r2,9)*2*(pt[i] - 0.5);
                grad[i] = 2*(pt[i] - 0.5);
            }*/

            energy = 1./(pt[0] +1);
            grad[0] = -1./std::pow(pt[0] +1,2);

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
            //1/(x+1) = 0.01
            //1/0.01 = x+1
            //x = 101
            return pt->get_data()[0] > 0 && pt->get_data()[0] < 99;
            //return (pt->energy < 1 && pt->energy > 0.01);
        }

        virtual bool check_boundary_condition_slow(const Conformation* const pt) final{
            return true;
        }

        virtual void get_starting_sample(Conformation* conf) final{

            conf->get_data().resize(dim);
            conf->get_grad().resize(dim);
            for(int i =0;i<dim;i++){
                conf->get_data()[i] = 0.5;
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
        params_phy[0].dimension = 1;
        params_phy[0].proba_exploration = 0.1;
        params_phy[0].adaptative = false;

        double a = 0.01;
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
        params_ds.base_ds_params.histo_check_frequency = 10000;
        params_ds.base_ds_params.flat_histogram_threshold = 0.05;
        params_ds.base_ds_params.density_updater_type = 2;
        params_ds.base_ds_params.accept_new_bins = true;
        params_ds.base_ds_params.energy_levels_continuous = true;
        params_ds.base_ds_params.new_bins_size = 0.01;


        params_test_adaptative.allow_splitting = true;
        params_test_adaptative.bin_splits_stopping_time = 1;
        params_test_adaptative.bin_split_check_frequency = 10000;//10000;
        params_test_adaptative.start_radius = 0.05;

        params_test_adaptative.save_type = DoS_save_frequency_type::Normal_scale;
        params_ds.base_ds_params.save_events = false;
        params_test_adaptative.save_frequency = 1000000;
        params_test_adaptative.debug_display_rate = 100000;

        params_test_adaptative.roll_back_check_frequency = 2;
        //params_test.WL_DS_params
        WL_Radial WL_test_radial(params_test_adaptative,params_phy,params_ds);
        WL_test_radial.run_WL(5000000000);

    }
};


class test_1D_2{
public:

    class Energy_Calculator_1D{
    public:
        static void compute_energy(const std::vector<double>& pt, std::vector<double>& grad, double& energy){
            //energy = pt[0]*pt[0];
            //grad[0] = 2*pt[0];
            //grad[1] = 0;
            /*double r2 = 0;
            for(int i = 0 ; i < pt.size(); i++){
                r2+=std::pow(pt[i] - 0.5,2);
            }
            //energy = std::pow(r2,10);
            energy = r2;

            for(int i = 0 ; i < pt.size(); i++){
                //grad[i] = 10*std::pow(r2,9)*2*(pt[i] - 0.5);
                grad[i] = 2*(pt[i] - 0.5);
            }*/

            energy = pt[0]*pt[0];
            grad[0] = 2*pt[0];

            //energy = 1./(pt[0] +1);
            //grad[0] = -1./std::pow(pt[0] +1,2);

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
            return (pt->energy < 1);// && pt->energy > 0.01);
        }

        virtual bool check_boundary_condition_slow(const Conformation* const pt) final{
            return true;
        }

        virtual void get_starting_sample(Conformation* conf) final{

            conf->get_data().resize(dim);
            conf->get_grad().resize(dim);
            for(int i =0;i<dim;i++){
                conf->get_data()[i] = 0.5;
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
        params_phy[0].dimension = 1;
        params_phy[0].proba_exploration = 0.01;
        params_phy[0].adaptative = true;

        double a = 0;
        double step = 0.2;
        double b = a + step;

        double epsilon = 0.00001;
        while(a<1 - epsilon){
            params_ds.base_ds_params.initial_bins.push_back({a,b});
            a = b;
            b = a +step;
        }


        params_ds.base_ds_params.gamma_0 = 1;
        params_ds.base_ds_params.learning_rate = -1;
        params_ds.base_ds_params.histo_check_frequency = 10000;
        params_ds.base_ds_params.flat_histogram_threshold = 0.001;
        params_ds.base_ds_params.density_updater_type = 2;
        params_ds.base_ds_params.accept_new_bins = true;
        params_ds.base_ds_params.energy_levels_continuous = true;
        params_ds.base_ds_params.new_bins_size = 0.01;


        params_test_adaptative.allow_splitting = true;
        params_test_adaptative.bin_splits_stopping_time = 1;
        params_test_adaptative.bin_split_check_frequency = 10000;//10000;
        params_test_adaptative.start_radius = 0.05;

        params_test_adaptative.save_type = DoS_save_frequency_type::Normal_scale;
        params_ds.base_ds_params.save_events = false;
        params_test_adaptative.save_frequency = 1000000;
        params_test_adaptative.debug_display_rate = 100000;

        params_test_adaptative.roll_back_check_frequency = 2;
        //params_test.WL_DS_params
        WL_Radial WL_test_radial(params_test_adaptative,params_phy,params_ds);
        WL_test_radial.run_WL(5000000000);

    }
};


class test_1D_3{
public:

    class Energy_Calculator_1D{
    public:
        static double f(double x){
            return exp(-1./(5.*std::pow(x-1,2)))/(1.+0.05*x);
        }

        static double df(double x){
            return (2./5.) * exp(-1/(5*std::pow(x-1,2))) / (std::pow(x-1,3)*(1+0.5e-1*x))
                    -0.5e-1 * exp( -1./( 5.*std::pow(x-1,2) ) ) / std::pow(1.+0.5e-1*x,2);
        }

        static double g(double x,double y){
            return .1 * exp(-.1/( std::pow(x-1,2) + std::pow(y,2) ) ) - .1;
        }

        static double dgx(double x,double y){
            double a = (x-1)*(x-1) + y*y;
            return 0.01 * (2*x - 2) * exp(-0.1/a) / std::pow(a,2);
        }

        static double dgy(double x,double y){
            double a = (x-1)*(x-1) + y*y;
            return 0.02 * y * exp(-0.1/a) / std::pow(a,2);
        }


        static void compute_energy(const std::vector<double>& pt, std::vector<double>& grad, double& energy){

            double r2 = 0;
            for(int i = 0 ; i < pt.size(); i++){
                r2+=std::pow(pt[i],2);
            }
            energy = f(r2);// + g(pt[0],pt[1]);

            grad[0] = df(r2) * 2 * pt[0];// + dgx(pt[0],pt[1]);
            grad[1] = df(r2) * 2 * pt[1];// + dgy(pt[0],pt[1]);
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
            //bool b = pt->data[0] < 5 && std::abs(pt->data[1]) < 2;
            //bool c = pt->data[0] > 5 && std::abs(pt->data[1]) < 1;
            //bool d = b || c;
            double r = sqrt(pt->get_data()[0]*pt->get_data()[0] + pt->get_data()[1]*pt->get_data()[1]);
            std::cout << " R " << r;
            return  r < 7;
            //return (pt->energy < 1);// && pt->energy > 0.01);
        }

        virtual bool check_boundary_condition_slow(const Conformation* const pt) final{
            return true;
        }

        virtual void get_starting_sample(Conformation* conf) final{

            conf->get_data().resize(dim);
            conf->get_grad().resize(dim);
            //for(int i =0;i<dim;i++){
            conf->get_data()[0] = 1.1;
            conf->get_data()[1] = 0;
            //}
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
        params_phy[0].proba_exploration = 0.000;
        params_phy[0].adaptative = true;

        double a = -0.;
        double step = 0.1;
        double b = a + step;

        double epsilon = 0.00001;
        while(a<0.8 - epsilon){
            params_ds.base_ds_params.initial_bins.push_back({a,b});
            a = b;
            b = a +step;
        }


        params_ds.base_ds_params.gamma_0 = 1;
        params_ds.base_ds_params.learning_rate = -1;
        params_ds.base_ds_params.histo_check_frequency = 10000;
        params_ds.base_ds_params.flat_histogram_threshold = 0.1;
        params_ds.base_ds_params.density_updater_type = 2;
        params_ds.base_ds_params.accept_new_bins = true;
        params_ds.base_ds_params.energy_levels_continuous = true;
        params_ds.base_ds_params.new_bins_size = 0.1;


        params_test_adaptative.allow_splitting = true;
        params_test_adaptative.bin_splits_stopping_time = 1;
        params_test_adaptative.bin_split_check_frequency = 10000;//10000;
        params_test_adaptative.start_radius = 0.05;

        params_test_adaptative.save_type = DoS_save_frequency_type::Normal_scale;
        params_ds.base_ds_params.save_events = false;
        params_test_adaptative.save_frequency = 1000000;
        params_test_adaptative.debug_display_rate = 100000;

        params_test_adaptative.roll_back_check_frequency = 2;
        //params_test.WL_DS_params
        WL_Radial WL_test_radial(params_test_adaptative,params_phy,params_ds);
        WL_test_radial.run_WL(5000000000);

    }
};

class Dual_Well_Simulation{
public:

    Dual_Well_Simulation(int dim,bool use_cone_,bool allow_split,double proba_cone_ = 0.5,double proba_exploration_ = 0.1,bool adaptative_ = false,double flat_hist_ = 0.1):
        dimension(dim),
        use_cone(use_cone_),
        allow_splitting(allow_split),
        proba_cone(proba_cone_),
        proba_exploration(proba_exploration_),
        adaptative(adaptative_),
        flat_hist(flat_hist_)
    {}

    class Energy_Calculator_ND{
    public:
        static void compute_energy(const std::vector<double>& pt, std::vector<double>& grad, double& energy){
            //energy = pt[0]*pt[0];
            //grad[0] = 2*pt[0];
            //grad[1] = 0;
            double r2 = 0;
            for(int i = 0 ; i < pt.size(); i++){
                r2+=std::pow(pt[i],2);
            }
            //energy = std::pow(r2,10);
            energy = r2;

            for(int i = 0 ; i < pt.size(); i++){
                //grad[i] = 10*std::pow(r2,9)*2*(pt[i] - 0.5);
                grad[i] = 2*(pt[i]);
            }

            /*energy = pt[0];
            grad[0] = 1;
            grad[1] = 0;*/

            /*energy = 1./(pt[0] +1);
            grad[0] = -1./std::pow(pt[0] +1,2);*/

        }
    };

    class Dual_Well_Physical_System: public Default_Physical_System<Energy_Calculator_ND>{
    public:
        typedef Default_Physical_System<Energy_Calculator_ND> Base;
        typedef Base::Move_Set Move_Set;
        typedef Base::Conformation Conformation;
        typedef Base::Initial_Parameters Initial_Parameters;

    public:

        Dual_Well_Physical_System(Initial_Parameters params):
            Base::Default_Physical_System(params),
            dim(params.dimension)
        {
            init_internal_conf();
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

    typedef T_Wang_Landau_2_Adaptative_Hess<Dual_Well_Physical_System> WL_Radial;

    void run(uint64_t num_steps){
        WL_Radial::Initial_Parameters params_test_adaptative;
        WL_Radial::Physical_systems_initial_parameters params_phy;
        WL_Radial::WL_DS_Initial_Parameters params_ds;

        params_phy[0].radius = 0.1;
        params_phy[0].dimension = dimension;
        params_phy[0].proba_exploration = proba_exploration;
        params_phy[0].adaptative = adaptative;
        params_phy[0].proba_cone = proba_cone;

        double a = 0;
        double step = 0.2;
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


        params_test_adaptative.use_cone = use_cone;

        params_test_adaptative.allow_splitting = allow_splitting;
        params_test_adaptative.bin_splits_stopping_time = 7;
        params_test_adaptative.bin_split_check_frequency = 10000;//10000;
        params_test_adaptative.start_radius = 0.05;

        params_test_adaptative.save_type = DoS_save_frequency_type::Normal_scale;
        params_ds.base_ds_params.save_events = false;
        params_test_adaptative.save_frequency = 10000;
        params_test_adaptative.debug_display_rate = 100000;

        params_test_adaptative.roll_back_check_frequency = 2;
        //params_test.WL_DS_params
        WL_Radial WL_test_radial(params_test_adaptative,params_phy,params_ds);
        WL_test_radial.run_WL(num_steps);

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
                error += boost::multiprecision::abs(estimated - proba)/proba + boost::multiprecision::abs(estimated - proba)/estimated;
            }
            error = error / snap.ds_snapshot.bin_properties.size();
            std::cout << "step " << snap.ds_snapshot.num_steps << " error " << error << std::endl;


            double e = error.convert_to<double>();
            error_res.push_back({e,snap.ds_snapshot.num_steps});
        }

        //Result_Serializer_XML<WL_Radial> serializer;
        //serializer.serialize("test",WL_test_radial);

    }

    int dimension;
    bool use_cone;
    bool allow_splitting;

    double proba_cone;
    double proba_exploration;
    bool adaptative;

    double flat_hist;

    std::vector<std::pair<double,uint64_t>> error_res;
};


void create_figure_cone(){

    int num_repeats = 24;
    uint64_t num_steps = 100000000;//50000000;

    int dim = 15;

    std::vector<std::pair<double,uint64_t>> errors_cone_split;
    std::vector<std::pair<double,uint64_t>> errors_cone;
    std::vector<std::pair<double,uint64_t>> errors_no_cone;

    /*test_ND_Cone cone_split_0(dim,true,true,0.5,0.1,false);
    test_ND_Cone cone_0(dim,true,false,0.5,0.1,false);
    test_ND_Cone no_cone_0(dim,false,false,0.5,0.1,false);*/
    Dual_Well_Simulation cone_split_0(dim,false,false,0.5,0.1,false,0.5);
    Dual_Well_Simulation cone_0(dim,false,false,0.5,0.1,false,0.05);
    Dual_Well_Simulation no_cone_0(dim,false,false,0.5,0.1,false,0.005);
    cone_0.run(num_steps);

    //char a;
    //std::cin >> a;
    no_cone_0.run(num_steps);
    cone_split_0.run(num_steps);

    errors_cone = cone_0.error_res;
    errors_cone_split = cone_split_0.error_res;
    errors_no_cone = no_cone_0.error_res;

    //omp_set_num_threads(2);

    #pragma omp parallel for
    for(int i = 1; i < num_repeats; i++){
        Dual_Well_Simulation cone(dim,true,false,0.5,0.1,false);
        Dual_Well_Simulation no_cone(dim,false,false,0.5,0.1,false);
        Dual_Well_Simulation cone_split(dim,true,true,0.5,0.1,false);
        cone.run(num_steps);
        no_cone.run(num_steps);
        cone_split.run(num_steps);

        #pragma omp critical
        {
            for(int i = 0; i < errors_cone.size(); i++){
                errors_cone[i].first += cone.error_res[i].first;
                errors_no_cone[i].first += no_cone.error_res[i].first;
                errors_cone_split[i].first += cone_split.error_res[i].first;
            }
        }
    }


    std::string filename = "figure_cone_dim_" + std::to_string(dim) + ".txt";
    std::ofstream myfile;
    myfile.open (filename);

    for(int i = 0; i < errors_cone.size(); i++){
        errors_cone[i].first = errors_cone[i].first / (double)num_repeats;
        errors_no_cone[i].first = errors_no_cone[i].first / (double)num_repeats;

        myfile << errors_cone[i].second << " " << errors_cone[i].first << " " << errors_no_cone[i].first << " " << errors_cone_split[i].first << std::endl;
        //myfile2 << errors_no_cone[i].first  << std::endl;
        std::cout << errors_cone[i].first << " " << errors_no_cone[i].first << std::endl;
    }

    myfile.close();

}




/*class test_ND_surface{
public:

    class Energy_Calculator_ND{
    public:

        static void compute_energy(const Eigen::VectorXd& pt, double& energy, Eigen::VectorXd& grad, Eigen::MatrixXd& Hess){

            double r2 = 0;
            for(int i = 0 ; i < pt.size(); i++){
                r2+= lambdas[i] * std::pow(pt[i],2);
            }
            //energy = std::pow(r2,10);
            energy = r2;

            Hess = 0 * Hess;

            for(int i = 0 ; i < pt.size(); i++){
                //grad[i] = 10*std::pow(r2,9)*2*(pt[i] - 0.5);
                grad[i] = 2*lambdas[i] *(pt[i]);
                Hess(i,i) = 2 * lambdas[i];
            }

            /*energy = pt[0];
            grad[0] = 1;
            grad[1] = 0;*/

            /*energy = 1./(pt[0] +1);
            grad[0] = -1./std::pow(pt[0] +1,2);*/

        /*}

        static std::vector<double> lambdas;
    };

    class Physical_System: public Default_Physical_System_Surface<Energy_Calculator_ND>{
    public:
        typedef Default_Physical_System_Surface<Energy_Calculator_ND> Base;
        typedef Base::Move_Set Move_Set;
        typedef Base::Conformation Conformation;
        typedef Base::Initial_Parameters Initial_Parameters;

    public:

        Physical_System(Initial_Parameters params):
            Base::Default_Physical_System_Surface(params),
            dim(params.dimension)
        {
            init_internal_conf();
        }

        virtual bool check_boundary_condition_fast(const Conformation* const pt) final{
            //TODO non symetric space
            //return pt->data[0] > 0 && pt->data[0] < 1;
            bool c = (pt->energy < 1 && pt->energy > 0);
            if(!c){
                std::cout << "bug";
            }
            return (pt->energy < 1 && pt->energy > 0);
        }

        virtual bool check_boundary_condition_slow(const Conformation* const pt) final{
            return true;
        }

        virtual void get_starting_sample(Conformation* conf) final{

            conf->get_data().resize(dim);
            conf->get_grad().resize(dim);
            conf->get_hessian().resize(dim,dim);
            for(int i =0;i<dim;i++){
                conf->get_data()[i] = 0;
            }
            conf->get_data()[0] = 0.99;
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

    void run(){

        int dimension = 100;

        Energy_Calculator_ND::lambdas.resize(dimension);
        for(int i = 0; i < dimension; i++){
            Energy_Calculator_ND::lambdas[i] = 10;
        }
        for(int i = 0; i < 5; i++){
            Energy_Calculator_ND::lambdas[i] = 1;
        }

        WL::Initial_Parameters params_test_adaptative;
        WL::Physical_systems_initial_parameters params_phy;
        WL::WL_DS_Initial_Parameters params_ds;

        params_phy[0].radius = 1;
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
        params_ds.base_ds_params.histo_check_frequency = 500;
        params_ds.base_ds_params.flat_histogram_threshold = 0.05;
        params_ds.base_ds_params.density_updater_type = 2;
        params_ds.base_ds_params.accept_new_bins = true;
        params_ds.base_ds_params.energy_levels_continuous = true;
        params_ds.base_ds_params.new_bins_size = 0.1;


        params_test_adaptative.use_cone = false;

        params_test_adaptative.allow_splitting = true;
        params_test_adaptative.bin_splits_stopping_time = 7;
        params_test_adaptative.bin_split_check_frequency = 10000;//10000;
        params_test_adaptative.start_radius = 0.05;

        params_test_adaptative.save_type = DoS_save_frequency_type::Normal_scale;
        params_ds.base_ds_params.save_events = false;
        params_test_adaptative.save_frequency = 100000;
        params_test_adaptative.debug_display_rate = 1000;

        params_test_adaptative.roll_back_check_frequency = 2;
        //params_test.WL_DS_params
        WL WL_test(params_test_adaptative,params_phy,params_ds);
        WL_test.run_WL(1000000);

    }

};

std::vector<double> test_ND_surface::Energy_Calculator_ND::lambdas;*/

/*double compute_free_energy(std::vector<bin_bounds_density> res,double KbT){
* 
*    double tot = 0;
*    for(int i = 0;i<res.size();i++){
*        tot += res[i].density * exp(res[i].e_min/KbT);
*    }
*    return tot;
* }*/

/*void save_result(std::vector<Bin_bounds_and_density> res,std::string filename){

        std::ofstream file;
        file.open(filename);
        for(auto bin : res){
                file << bin.e_min << std::endl << bin.e_max << std::endl << bin.density << std::endl;
        }
}*/



int main(int argc, char* argv[]){

    Flat_Hist_Figure FHF;
    FHF.run();
    return -1;

    //I2D test_I2D;
    //test_I2D.run();

    //I1D test_I1D;
    //test_I1D.run();

    return -1;

    //test_ND_surface test_surface;
    //test_surface.run();
//return -1;
    create_figure_cone();
    return -1;


    /*std::cout.precision(10);

    typedef float FT;
    double angle = 1;
    int dim = 50;
    uint64_t iterations = 10000000;
    FT L = cos(angle);
    //std::cout << " L " << L << " " << angle << std::endl;

    FT V_cone = std::pow(L,dim)/dim*std::pow(tan(angle),dim-1);


    FT V_cap = 0;

    FT h = (1-L)/(FT)iterations;
    std::cout << " H " << h << " first val " << h*std::pow(1-L*L,(dim-1.)/2.) <<std::endl;

    for(int i = 0; i < iterations; i++){
        FT x = L +i*h;
        V_cap += h*std::pow(1-x*x,(dim-1.)/2.);
        //std::cout << V_cap << " " << x << " " << std::pow(1-x*x,(dim-1.)/2.) <<  "       ";
    }

    std::cout << V_cap << " " << V_cone << std::endl;
    return 1;
    char cc;
    std::cin >> cc;*/

    /*sf::RenderWindow window(sf::VideoMode(1600, 1000), "My window");
    window.clear();

    Distribution_Ball_Uniform<std::vector<double>> ball(50);
    std::mt19937 rng(std::random_device{}());

    double dim = 2;
    std::vector<double> vec(dim);
    std::vector<double> dir(dim);
    dir[0] = 0.2;
    dir[1] = 0.8;

    double tAngle = M_PI/4.;
    Cone_Distribution<std::vector<double>> cone(tAngle,dim);

    std::cout << "proportion " << cone.get_cone_proportion();
    return -1;
    std::array<double,50> histo;
    for(int i = 0; i < 50; i++){
        histo[i] = 0;
    }

    std::vector<float> img(1600*1000);
    for(int i = 0; i < 1600; i++){
        for(int j = 0; j < 1000; j++){
            img[i + 1600*j] = 0;
        }
    }

    int numTest = 10000000;
    int numInCone = 0;
    for(int k = 0; k < numTest; k++){
        cone(rng,vec,dir);
        double norm = 0;
        for(int j = 0 ; j < dim; j++){
            norm += vec[j]*vec[j];
        }

        int i = 800+300*vec[0];
        int j = 100+300*vec[1];
        img[ i + 1600*j ]++;

        norm = sqrt(norm);
        double dot = vec[1]/norm;
        double angle = acos(dot);
        //std::cout << angle << " " << dot;
        //if(angle < tAngle) numInCone ++;
        int l = angle*20;
        //std::cout << "i " << i << std::endl;
        histo[l]++;
    }

    double max = 0;
    for(int i = 0; i < 1600; i++){
        for(int j = 0; j < 1000; j++){
            if(img[i + 1600*j]>max) max = img[i + 1600*j];
        }
    }

    for(int i = 0; i < 1600; i++){
        for(int j = 0; j < 1000; j++){
            if(img[i + 1600*j]>0){
                double intensity = img[i + 1600*j] / max;
                intensity = exp(-1/intensity+1);
                sf::Color color(255*intensity,0,255*(1-intensity));
                sf::CircleShape circle;
                        circle.setRadius(1);
                        circle.setFillColor(color);
                        //circle.setOutlineThickness(1);
                        circle.setPosition(i, j);
                        window.draw(circle);
            }
        }
    }


    for(int i = 0; i < 50; i++){
        std::cout<< " num " << histo[i] / numTest << std::endl;
    }

    window.display();
    std::cout << "estimated: " << (double)numInCone/(double)numTest << std::endl;
    std::cout << "cone " << cone.get_cone_proportion() << std::endl;

    while (window.isOpen())
     {
         // check all the window's events that were triggered since the last iteration of the loop
         sf::Event event;
         while (window.pollEvent(event))
         {
             // "close requested" event: we close the window
             if (event.type == sf::Event::Closed)
                 window.close();
         }
     }

    return 1;*/
    //char cc;
    //std::cin >> cc;

    /*std::uniform_real_distribution<double> unif(-1,1);
    for(int k = 0; k < 100; k++){
        double norm = 0;
        for(int i = 0; i < 50;i++){
            dir[i] = unif(rng);
            norm += dir[i]*dir[i];
        }
        norm = sqrt(norm);
        for(int i = 0; i < 50;i++){
            dir[i] = dir[i]/norm;
        }
        Cone_Distribution<std::vector<double>> distrib(0.1,50);
        distrib(rng,vec,dir);

        double dot = 0;
        for(int i = 0 ; i < 50; i++){
            dot += dir[i]*vec[i];
        }
        std::cout << "dot " << dot << std::endl;
    }

    std::cin >> cc;*/



    //test_ND_Cone test;
    Dual_Well_Simulation test(1000,true,0.5,0.1,false);
    test.run(5000000);


    /*WL_Ising_2::T_WL_Parameters params_test;
    params_test.WL_DS_params.initial_bins.push_back({ -512, -511 });
    for (int i = -504; i <= 504; i = i+4){
        params_test.WL_DS_params.initial_bins.push_back({ i, i + 1 });
    }
    params_test.WL_DS_params.initial_bins.push_back({ 512, 513 });
    params_test.WL_DS_params.gamma_0 = 1;
    params_test.WL_DS_params.learning_rate = -1;
    params_test.WL_DS_params.histo_check_frequency = 1000000;
    params_test.WL_DS_params.flat_histogram_thresold = 0.2;
    params_test.WL_DS_params.density_updater_type = 2;
    params_test.WL_DS_params.save_type = DoS_save_frequency_type::Normal_scale;
    params_test.WL_DS_params.save_events = false;
    params_test.WL_DS_params.save_frequency = 3000000;
    //params_test.WL_DS_params
    WL_Ising_2 WL_test_compile(params_test);
    WL_test_compile.run_WL(5000000);
    auto ds = WL_test_compile.get_data_structure();
    auto saver = ds.get_snapshot_saver();
    saver.serialize("test");

    return -1;*/

    //WL_2d_2::WL_DS_Params sdfsdf;



    /*WL_2D_2_adaptative::Initial_Parameters params_test_adaptative;
    WL_2D_2_adaptative::Physical_systems_initial_parameters params_phy;
    WL_2D_2_adaptative::WL_DS_Initial_Parameters params_ds;

    params_phy[0].radius = 0.1;


    params_ds.base_ds_params.gamma_0 = 1;
    params_ds.base_ds_params.learning_rate = -1;
    params_ds.base_ds_params.histo_check_frequency = 10000;
    params_ds.base_ds_params.flat_histogram_threshold = 0.2;
    params_ds.base_ds_params.density_updater_type = 2;
    params_ds.base_ds_params.accept_new_bins = true;
    params_ds.base_ds_params.energy_levels_continuous = true;
    params_ds.base_ds_params.new_bins_size = 0.05;


    params_test_adaptative.allow_splitting = true;
    params_test_adaptative.bin_splits_stopping_time = 1;
    params_test_adaptative.bin_split_check_frequency = 10000;//10000;
    params_test_adaptative.start_radius = 0.01;

    params_test_adaptative.save_type = DoS_save_frequency_type::Normal_scale;
    params_ds.base_ds_params.save_events = false;
    params_test_adaptative.save_frequency = 1000000;
    params_test_adaptative.debug_display_rate = 100000;

    params_test_adaptative.roll_back_check_frequency = 2;
    //params_test.WL_DS_params
    WL_2D_2_adaptative WL_test_compile_adaptative(params_test_adaptative,params_phy,params_ds);
    WL_test_compile_adaptative.run_WL(5000000000);
    Result_Serializer_XML<WL_2D_2_adaptative> serializer;
    serializer.serialize("test",WL_test_compile_adaptative);
    //WL_test_compile_adaptative.get_saver().serialize("test");
    //WL_test_compile_adaptative.get_data_structure().get_snapshot_saver().serialize("adaptative_test");*/


    //return -1;

    /*WL_2D_2::Initial_Parameters params_test;
    params_test.WL_DS_params.gamma_0 = 1;
    params_test.WL_DS_params.learning_rate = -1;
    params_test.WL_DS_params.histo_check_frequency = 1000000;
    params_test.WL_DS_params.flat_histogram_threshold = 0.2;
    params_test.WL_DS_params.density_updater_type = 2;
    params_test.WL_DS_params.accept_new_bins = true;
    params_test.WL_DS_params.energy_levels_continuous = true;
    params_test.WL_DS_params.new_bins_size = 0.001;
    params_test.save_type = DoS_save_frequency_type::Normal_scale;
    params_test.WL_DS_params.save_events = false;
    params_test.save_frequency = 100000;
    //params_test.WL_DS_params
    WL_2D_2 WL_test_compile(params_test);
    WL_test_compile.run_WL(500000);*/

    //WL ref;
    //ref.run_WL();

    namespace po = boost::program_options;

    /*double emin, emax, bin_size;
    unsigned int num_slices,num_repeats, function_number;
    uint64_t num_steps;
    unsigned int flat_hist_check_frequency;
    double flat_hist_param,ref_energy;
    std::string filename;
    double learning_rate;
    int updater_type;
    unsigned int save_frequency;
    int save_frequency_type_;
    int save_events;
    DoS_save_type save_frequency_type;
    unsigned int bin_split_frequency;
    unsigned int bin_split_tot;


    po::options_description desc("Allowed options");
    desc.add_options()
            ("help,h", "produce help message")
            ("bin_size,bs", po::value<double>(&bin_size)->default_value(0.1),  "bin size")
            ("emin,m", po::value<double>(&emin)->default_value(0),  "min energy DEPRECIATED")
            ("emax,M", po::value<double>(&emax)->default_value(10), "max energy DEPRECIATED")
            ("num_slices,n", po::value<unsigned int>(&num_slices)->default_value(10), "num slides DEPRECIATED")
            ("num_repeats,n", po::value<unsigned int>(&num_repeats)->default_value(10), "num of repetitions")
            ("num_steps,nstep", po::value<uint64_t>(&num_steps)->default_value(10), "num steps")
            ("flat_hist,FH", po::value<double>(&flat_hist_param)->default_value(0.2), "if this option is used, use the flat histogram with the passed value.")
            ("output,o", po::value<std::string>(&filename)->default_value(std::string("WL")), "output file name")
            ("function_number,fn", po::value<unsigned int>(&function_number)->default_value(1), "function number (1,2,3 for spin system)")
            ("flat_hist_frequency,fhf", po::value<unsigned int>(&flat_hist_check_frequency)->default_value(10000), "frquency of the flqt histogrqm check")
            ("learning_rate,lr", po::value<double>(&learning_rate)->default_value(-1), "learning rate")
            ("updater_type,ut", po::value<int>(&updater_type)->default_value(1), "updater type: 1 is log(1+gamma), 2 is gamma")
            ("save_frequency,sf", po::value<unsigned int>(&save_frequency)->default_value(-1), "how often results are saved.")
            ("save_frequency_type,sft", po::value<int>(&save_frequency_type_)->default_value(0), "0: normal, 1: log")
            ("save_events,sevt", po::value<int>(&save_events)->default_value(0), "0: no, 1: yes")
            ("bin_split_frequency,bsf", po::value<unsigned int>(&bin_split_frequency)->default_value(100000), "bin are checked for splitting every bin_split_frequency steps")
            ("bin_split_number,bsn", po::value<unsigned int>(&bin_split_tot)->default_value(3), "the algorithm stops splitting bins the flat histogram is reached after bin_split_number times ")
            ;

    po::variables_map vm;
    po::store(po::parse_command_line(argc, argv, desc), vm);
    po::notify(vm);

    if (vm.count("help")) {
        std::cout << desc << "\n";
        return 1;
    }

    std::vector<float> results;
    results.resize(num_repeats);
    std::vector<float> params;
    params.resize(num_repeats);*/


    /*if(save_frequency_type_ == 0) save_frequency_type = Normal_scale;
    if(save_frequency_type_ == 1) save_frequency_type = Log_scale;

    //auto start = std::chrono::steady_clock::now();

    //todo xfc: move into Energy_bin_partition_base (as is or as template); parameterize  to have the
    // correct init depending on the function type
    std::list<std::pair<double, double> > bin_ranges;

    if(function_number == 1){
        //d nothing
    }
    if(function_number == 2){
        std::cerr << "adding bin";
        bin_ranges.push_back({ -512, -511 });
        for (int i = -504; i <= 504; i = i+4){
            bin_ranges.push_back({ i, i + 1 });
        }
        bin_ranges.push_back({ 512, 513 });
    }
    if(function_number == 3 || function_number == 4){
        double a = 0;
        while(a < 0.1 + 0.8*0.1){
            bin_ranges.push_back({a,a+bin_size});
            a = a + bin_size;
        }

    }

    auto start = std::chrono::high_resolution_clock::now();
    // todo xfc: move into WL
    double KbT = 300;//temperature to compute free energy is 300K


#pragma omp parallel for
    for(unsigned int i = 0;i<num_repeats;i++){

        std::stringstream fileName;
        fileName << "res" << i;
        if(function_number == 1){

            WL_2D::T_WL_Parameters params;
            params.flat_histogram_thresold = flat_hist_param;
            params.flat_hist_check_frequency = flat_hist_check_frequency;
            params.save_frequency = save_frequency;
            params.save_type = save_frequency_type;
            params.save_events = save_events;
            params.bin_split_check_frequency = bin_split_frequency;
            params.bin_splits_upper_bound = bin_split_tot;

            params.builder_params.continuous_levels = true;
            params.builder_params.bin_size = bin_size;
            params.builder_params.allow_splitting = true;

            params.updater_params.gamma0 = 1;
            params.updater_params.learning_rate = learning_rate;
            params.updater_params.type = updater_type;


            WL_2D WL(params, bin_ranges);
            //WL.set_progress_bar(&bar);
            WL.run_WL(num_steps);
            WL.save_results(fileName.str());
            //save_result(WL.compute_final_density_estimate(), fileName.str());
            //results[i] = compute_free_energy(WL.compute_final_density_estimate(),KbT);
            //WL.display_res();

        }
        else if(function_number == 2){

            WL_Ising::T_WL_Parameters params;
            params.flat_histogram_thresold = flat_hist_param;
            params.flat_hist_check_frequency = flat_hist_check_frequency;
            params.save_frequency = save_frequency;
            params.save_type = save_frequency_type;
            params.save_events = save_events;
            params.bin_split_check_frequency = bin_split_frequency;
            params.bin_splits_upper_bound = bin_split_tot;

            params.builder_params.continuous_levels = false;
            params.builder_params.bin_size = bin_size;
            params.builder_params.allow_splitting = false;

            params.updater_params.gamma0 = 1;
            params.updater_params.learning_rate = learning_rate;
            params.updater_params.type = updater_type;

            WL_Ising WL(params, bin_ranges);
            //std::cerr << "starting WL" << std::endl;

            WL.run_WL(num_steps);
            //std::cerr << "starting save" << std::endl;
            WL.save_results(fileName.str());
            //std::cerr << "saved" << std::endl;
            //WL.display_res();
            //save_result(WL.compute_final_density_estimate(),fileName.str());
            //results[i] = compute_free_energy(WL.compute_final_density_estimate(),KbT);

        }
        else if(function_number == 3){

            WL_10D::T_WL_Parameters params;
            params.flat_histogram_thresold = flat_hist_param;
            params.flat_hist_check_frequency = flat_hist_check_frequency;
            params.save_frequency = save_frequency;
            params.save_type = save_frequency_type;
            params.save_events = save_events;
            params.bin_split_check_frequency = bin_split_frequency;
            params.bin_splits_upper_bound = bin_split_tot;

            params.builder_params.continuous_levels = true;
            params.builder_params.bin_size = bin_size;
            params.builder_params.allow_splitting = true;

            params.updater_params.gamma0 = 1;
            params.updater_params.learning_rate = learning_rate;
            params.updater_params.type = updater_type;

            WL_10D WL(params, bin_ranges);

            WL.run_WL(num_steps);
            WL.save_results(fileName.str());
            //WL.display_res();
            //save_result(WL.compute_final_density_estimate(),fileName.str());
            //results[i] = compute_free_energy(WL.compute_final_density_estimate(),KbT);

        }
        else if(function_number == 4){

            WL_10D::T_WL_Parameters params;
            params.flat_histogram_thresold = flat_hist_param;
            params.flat_hist_check_frequency = flat_hist_check_frequency;
            params.save_frequency = save_frequency;
            params.save_type = save_frequency_type;
            params.save_events = save_events;
            params.bin_split_check_frequency = bin_split_frequency;
            params.bin_splits_upper_bound = bin_split_tot;

            params.builder_params.continuous_levels = true;
            params.builder_params.bin_size = bin_size;
            params.builder_params.allow_splitting = false;

            params.updater_params.gamma0 = 1;
            params.updater_params.learning_rate = learning_rate;
            params.updater_params.type = updater_type;

            WL_10D WL(params, bin_ranges);
            //WL.set_progress_bar(&bar);

            WL.run_WL(num_steps);
            WL.save_results(fileName.str());
            //WL.display_res();
            //save_result(WL.compute_final_density_estimate(),fileName.str());
            //results[i] = compute_free_energy(WL.compute_final_density_estimate(),KbT);
        }
        else if(function_number == 5){

            WL_Darting::T_WL_Parameters params;
            params.flat_histogram_thresold = flat_hist_param;
            params.flat_hist_check_frequency = flat_hist_check_frequency;
            params.save_frequency = save_frequency;
            params.save_type = save_frequency_type;
            params.save_events = save_events;
            params.bin_split_check_frequency = bin_split_frequency;
            params.bin_splits_upper_bound = bin_split_tot;

            params.builder_params.continuous_levels = true;
            params.builder_params.bin_size = bin_size;
            params.builder_params.allow_splitting = true;

            params.updater_params.gamma0 = 1;
            params.updater_params.learning_rate = learning_rate;
            params.updater_params.type = updater_type;

            WL_Darting WL(params, bin_ranges);

            WL.run_WL(num_steps);
            WL.save_results(fileName.str());
            //WL.display_res();
            //save_result(WL.compute_final_density_estimate(),fileName.str());
            //results[i] = compute_free_energy(WL.compute_final_density_estimate(),KbT);
        }
        else if(function_number == 6){

            WL_Darting_ref::T_WL_Parameters params;
            params.flat_histogram_thresold = flat_hist_param;
            params.flat_hist_check_frequency = flat_hist_check_frequency;
            params.save_frequency = save_frequency;
            params.save_type = save_frequency_type;
            params.save_events = save_events;
            params.bin_split_check_frequency = bin_split_frequency;
            params.bin_splits_upper_bound = bin_split_tot;

            params.builder_params.continuous_levels = true;
            params.builder_params.bin_size = bin_size;
            params.builder_params.allow_splitting = true;

            params.updater_params.gamma0 = 1;
            params.updater_params.learning_rate = learning_rate;
            params.updater_params.type = updater_type;

            WL_Darting_ref WL(params, bin_ranges);

            WL.run_WL(num_steps);
            WL.save_results(fileName.str());
            WL.display_res();
            //save_result(WL.compute_final_density_estimate(),fileName.str());
            //results[i] = compute_free_energy(WL.compute_final_density_estimate(),KbT);
        }
    }
    //bar.close_window();
    auto end = std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::high_resolution_clock::now() - start);

    std::cerr << "\nTime = " << end.count() << "ms\n";*/
    // time to save the values of the num_repeats for these WL params
    //store results in file
    /*std::ofstream file_data;
        *	boost::format fm("output-function%s-samples%d-fh%.5f-slices%d-repeats%d.xml");//todo: add num_slices and num_repeats
        *	std::string ofname_string = "res.xml";//fm.str();
        *	file_data.open(ofname_string);
        *
        *	boost::archive::xml_oarchive oa(file_data);
        *	oa << BOOST_SERIALIZATION_NVP(results);*/
    /*for(int i = 0; i < results.size(); i++){
        *
        *	    file_data << results[i] << std::endl;
}*/

    // timing stats
    //auto end = std::chrono::steady_clock::now();
    //auto timediff = end-start;
    //std::cerr << "time elapsed:" << std::chrono::duration_cast<std::chrono::milliseconds>(timediff).count()/1000.<<  std::endl;
    return 1;







    //char a;
    //std::cin >> a;
}
