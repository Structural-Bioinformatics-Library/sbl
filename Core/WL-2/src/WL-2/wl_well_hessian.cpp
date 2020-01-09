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
#include <SBL/CSB/Ellipse_Sampler.hpp>
//#include <SBL/CSB/Hessian_Move_Set.hpp>
#include <SBL/CSB/Hessian_Move_Set_Local.hpp>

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




class test_ND_Cone{
public:

    test_ND_Cone(int dim,bool use_cone_,bool allow_split,double proba_cone_ = 0.5,double proba_exploration_ = 0.1,bool adaptative_ = false,double flat_hist_ = 0.1):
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
        static void compute_energy(const std::vector<double>& pt, std::vector<double>& grad, double& energy, Eigen::MatrixXd& Hess){

            std::vector<double> center(pt.size());
            for(int i = 0; i < center.size(); i++){
                center[i] = 0;
            }

            double f = 2;
            double r2 = 0;
            for(int i = 0 ; i < pt.size(); i++){
                if(i < pt.size()/2)
                    r2+=std::pow(pt[i]-center[i],2);
                else
                    r2+= f * std::pow(pt[i]-center[i],2);
            }

            energy = r2 + 1;

            for(int i = 0 ; i < pt.size(); i++){
                //if(i < 10)
                  //  grad[i] = 0;
                if(i < pt.size()/2)
                    grad[i] = 2*(pt[i]-center[i]);
                else
                    grad[i] = f * 2*(pt[i]-center[i]);
            }

            for(int i = 0 ; i < pt.size(); i++){
                for(int j = 0; j < pt.size(); j++){
                    if( i == j){
                        //if( i < 10)
                          //  Hess(i,i) = 0;
                        if(i < pt.size()/2)
                            Hess(i,j) = 2*1;
                        else
                            Hess(i,j) = 2*f;
                    }
                    else
                        Hess(i,j) = 0;
                }
            }

        }

        static void compute_energy(const std::vector<double>& pt, std::vector<double>& grad, double& energy){

            double f = 1;
            double r2 = 0;
            for(int i = 0 ; i < pt.size(); i++){
                if(i < pt.size()/2)
                    r2+=std::pow(pt[i],2);
                else
                    r2+= f * std::pow(pt[i],2);
            }

            energy = r2;

            for(int i = 0 ; i < pt.size(); i++){
                //if(i < 10)
                  //  grad[i] = 0;
                if(i < pt.size()/2)
                    grad[i] = 2*(pt[i]);
                else
                    grad[i] = f * 2*(pt[i]);
            }

        }
    };


    /*template <class Physical_Conformation>
    class MoveSet{
    public:
        struct Move_params{

            double radius;

            bool use_cone;
            Cone_Distribution<double*> cone_distribution;

            std::pair<double,double> current_bin;
            double current_bin_density;

            bool up;
            std::pair<double,double> bin_up;
            double up_bin_density;
            Cone_Distribution<double*> cone_distribution_up;

            bool down;
            std::pair<double,double> bin_down;
            double down_bin_density;
            Cone_Distribution<double*> cone_distribution_down;

            //==============================================================================
            //this is for stats
            //if no sucess -> hessian approximation wrong -> bin too large
            bool sucess;

            bool interval_up;
            bool interval_down;

            bool try_up;
            bool sucess_up;
            bool try_same;
            bool sucess_same;
            bool try_down;
            bool sucess_down;

            int num_interval;

            double cone_down_metropolis = 0;
            bool cone_down = false;
        };

        class Conformation : public Physical_Conformation{
        public:
            Move_params current_move_params; //required
            Move_params parent_move_params; //required
            double metropolis_correction;
        };

    public:

        MoveSet() = default;

        MoveSet(int dim):
            rng(std::random_device{}())
        {
            //Ellipse_Sampler(std::vector<double> local_min,Eigen::MatrixXd Hess_at_loc_min,std::vector<int> coordinates_to_remove):
            std::vector<double> loc_min(dim);
            for(int i = 0 ; i < dim; i++){
                loc_min[i] = 0;
            }
            Eigen::MatrixXd Hess(dim,dim);
            for(int i = 0 ; i < dim; i++){
                for(int j = 0; j < dim; j++){
                    if( i == j){
                        if( i < 10)
                            Hess(i,i) = 0;
                        if(i >=10 && i < dim/2)
                            Hess(i,j) = 2*1;
                        else
                            Hess(i,j) = 2*0.01;
                    }
                    else
                        Hess(i,j) = 0;
                }
            }
            std::vector<int> coord_to_remove = {0,1};
            ellipse = Ellipse_Sampler(loc_min,Hess,coord_to_remove);
        }

        void compute_metropolis_correction(Conformation* const startingConformation, Conformation* const newConformation){
            newConformation->metropolis_correction  = get_proba_move(newConformation,startingConformation) / get_proba_move(startingConformation,newConformation);
        }

        double get_proba_move(Conformation* const startingConf, Conformation* const newConformation){

            double tot_bins = 1;
            if(startingConf->current_move_params.down){
                tot_bins++;
            }
            if(startingConf->current_move_params.up){
                tot_bins++;
            }

            double proba_move = 0;
            if(startingConf->current_move_params.down && ellipse.is_in_ellipsoid(newConformation->get_data(),startingConf->current_move_params.bin_down.second)){
                proba_move += 1./ellipse.get_vol_ellispoide(startingConf->current_move_params.bin_down.second)/tot_bins;
            }
            if(ellipse.is_in_ellipsoid(newConformation->get_data(),startingConf->current_move_params.current_bin.second)){
                proba_move += 1./ellipse.get_vol_ellispoide(startingConf->current_move_params.current_bin.second)/tot_bins;
            }
            if(startingConf->current_move_params.up && ellipse.is_in_ellipsoid(newConformation->get_data(),startingConf->current_move_params.bin_up.second)){
                proba_move += 1./ellipse.get_vol_ellispoide(startingConf->current_move_params.bin_up.second)/tot_bins;
            }
            return proba_move;
        }

        void generate_conformation(Conformation* const startingConf, Conformation* const newConformation){
            std::array<int,3> choice_vec = {0,1,0};
            double tot_bins = 1;
            if(startingConf->current_move_params.down){
                choice_vec[0] = 1;
                tot_bins++;
            }
            if(startingConf->current_move_params.up){
                choice_vec[2] = 1;
                tot_bins++;
            }

            std::discrete_distribution<int> distribution{choice_vec.begin(),choice_vec.end()};
            int choice = distribution(rng);
            double energy_level = 0;
            if(choice == 0) energy_level = startingConf->current_move_params.bin_down.second;
            if(choice == 1) energy_level = startingConf->current_move_params.current_bin.second;
            if(choice == 2) energy_level = startingConf->current_move_params.bin_up.second;

            ellipse.sample_points(newConformation->get_data(),energy_level,rng);
            newConformation->compute_energy();
        }

        double get_proba_cone(){return 0;}

        Ellipse_Sampler ellipse;
        std::mt19937 rng;

    };

    template<class Energy_Calculator = Energy_Calculator_ND>
    class Physical_System{
    public:

        class Physical_Conformation{
        public:
            typedef std::vector<double> Data_Type;
            typedef double Float_Type;

        private:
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

            void compute_energy(){
                Energy_Calculator::compute_energy(data,grad,energy);
            }
        };

        //typedef typename MoveSet<Physical_Conformation>::Conformation Conformation;
        //typedef MoveSet<Physical_Conformation> Move_Set;
        typedef Hessian_Move_Set<Physical_Conformation> Move_Set;
        typedef typename Move_Set::Conformation Conformation;

        class Initial_Parameters{
        public:
            unsigned int dimension;
            double radius; //used for exploration maybe? TODO check this!
            double proba_exploration = 0.1;
            double proba_cone = 0.1;
            bool adaptative = false;
        };

    public:

        Physical_System(Initial_Parameters params):
            dim(params.dimension),
            move_set(dim)
        {
        }

        bool check_boundary_condition_fast(const Conformation* const pt){
            return (pt->energy < 1 && pt->energy > 0);
        }

        bool check_boundary_condition_slow(const Conformation* const pt){
            return true;
        }

        void get_starting_sample(Conformation* conf){

            conf->get_data().resize(dim);
            conf->get_grad().resize(dim);
            for(int i =0;i<dim;i++){
                conf->get_data()[i] = 0;
            }
            conf->get_data()[0] = 0.99;
            conf->compute_energy();
        }

        unsigned int get_dimension(){
            return dim;
        }

        Move_Set& get_move_set(){
            return move_set;
        }

        //used to restore intrnal states of move sets to get thparameters.radiuse same sequence of points generated
        void set_move_set(const Move_Set& move_set_){
            move_set = move_set_;
        }

    public:
        int dim;
        Move_Set move_set;
    };*/


    class Physical_System: public Hessian_Physical_System_Local<Energy_Calculator_ND>{
    public:
        typedef Hessian_Physical_System_Local<Energy_Calculator_ND> Base;
        typedef Base::Move_Set Move_Set;
        typedef Base::Conformation Conformation;
        typedef Base::Initial_Parameters Initial_Parameters;

    public:

        Physical_System(Initial_Parameters params):
            Base::Hessian_Physical_System_Local(params),
            dim(params.dimension)
        {
            init_internal_conf();
        }

        virtual bool check_boundary_condition_fast(const Conformation* const pt) final{
            //TODO non symetric space
            //return pt->data[0] > 0 && pt->data[0] < 1;
            return (pt->energy < 2 && pt->energy > 1);
        }

        virtual bool check_boundary_condition_slow(const Conformation* const pt) final{
            return true;
        }

        virtual void get_starting_sample(Conformation* conf) final{

            conf->get_data().resize(dim);
            conf->get_grad().resize(dim);
            conf->get_hessian() = Eigen::MatrixXd(dim,dim);
            for(int i =0;i<dim;i++){
                conf->get_data()[i] = 0;
            }
            conf->get_data()[0] = 0.1;
            conf->compute_energy();
        }

        void init_internal_conf(){

            Base::move_set_internal_conf.get_data().resize(dim);
            Base::move_set_internal_conf.get_grad().resize(dim);
            Base::move_set_internal_conf.get_hessian() = Eigen::MatrixXd(dim,dim);

        }

        unsigned int get_dimension(){
            return dim;
        }

        int dim;
    };
    //typedef T_Wang_Landau_2_Adaptative_Hess<Hessian_Physical_System<Energy_Calculator_ND>> WL_Radial;
    typedef T_Wang_Landau_2_Adaptative_Hess<Physical_System> WL_Radial;

    void run(uint64_t num_steps){
        WL_Radial::Initial_Parameters params_test_adaptative;
        WL_Radial::Physical_systems_initial_parameters params_phy;
        WL_Radial::WL_DS_Initial_Parameters params_ds;


        std::vector<double> loc_min(dimension);
        for(int i = 0 ; i < dimension; i++){
            loc_min[i] = 0;
        }
        params_phy[0].local_minimum = loc_min;
        Eigen::MatrixXd Hess(dimension,dimension);
        for(int i = 0 ; i < dimension; i++){
            for(int j = 0; j < dimension; j++){
                if( i == j){
                    //if( i < 10)
                      //  Hess(i,i) = 0;
                    if(i < dimension/2)
                        Hess(i,j) = 2*1;
                    else
                        Hess(i,j) = 2*2;
                }
                else
                    Hess(i,j) = 0;
            }
        }
        params_phy[0].Hessian = Hess;
        std::vector<int> coord_to_remove;
        params_phy[0].coord_to_remove = coord_to_remove;
        params_phy[0].local_minimum_energy = 0;

        params_phy[0].radius = 0.1;
        params_phy[0].dimension = dimension;
        params_phy[0].proba_exploration = proba_exploration;
        params_phy[0].adaptative = adaptative;
        params_phy[0].proba_cone = proba_cone;

        params_phy[0].proba_exploration = 0;
        params_phy[0].proba_ellipse = 1;
        params_phy[0].proba_intervals = 0;

        //create dummy physical system for testing purpose!
        /*Physical_System phy_test(params_phy[0]);
        Physical_System::Conformation confA;
        Physical_System::Conformation confB;
        phy_test.get_starting_sample(&confA);
        phy_test.get_starting_sample(&confB);
        confA.compute_energy();
        std::cout << "energy " << confA.get_energy() << std::endl;
        confA.current_move_params.use_cone = false;
        confA.current_move_params.current_bin = {confA.get_energy() - 0.1,confA.get_energy()+0.1};
        confA.current_move_params.up = false;
        confA.current_move_params.down = true;
        confA.current_move_params.bin_down = {confA.get_energy() - 0.2,confA.get_energy() - 0.1};
        confA.current_move_params.radius = 0.5;


        std::string filename = "test.txt";
        std::ofstream myfile;
        myfile.open (filename);
        std::mt19937 rng;

        for(int i = 0; i < 1000000; i++){
            //Ellipse_Sampler_Local ellipse(confA.get_data(),Hess,confA.get_grad(),confA.get_energy(),coord_to_remove);
            double sigmaE = 0.01;
            double sigma = 0.1;
            //ellipse.sample_point<std::mt19937>(confB.get_data(),sigma,sigmaE,rng);
            //double proba = ellipse.get_proba_move(confB.get_data(),sigma,sigmaE);
            //Eigen::VectorXd x = rvMF(mu,kappa,rng);
            //std::uniform_real_distribution unif(0.5,0.7);
            //double proba = proba_fvm(mu,kappa,x);
            //double r= unif(rng);
            //x = r * x;
            //proba = proba / (r) / 0.2;
            phy_test.get_move_set().generate_conformation(&confA,&confB);
            double proba = phy_test.get_move_set().proba_last_move;
            std::cout << proba << std::endl;
            //std::cout << confB.get_data()[0]<< " ";
            //myfile << x[0]<< " " << x[1]<< " " << x[2] << " " << proba << std::endl;
            //myfile << x[0]<< " " << x[1] << " " << proba << std::endl;
            //if(std::abs(confB.get_data()[2]) < 0.01)
                myfile << confB.get_data()[0]<< " " << confB.get_data()[1]<< " " << proba << std::endl;
        }
        myfile.close();
        return;*/

        double a = 1;
        double step = 0.2;
        double b = a + step;

        double epsilon = 0.00001;
        while(a<2 - epsilon){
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
        params_test_adaptative.start_radius = 0.5;

        params_test_adaptative.save_type = DoS_save_frequency_type::Log_scale;
        params_ds.base_ds_params.save_events = false;
        params_test_adaptative.save_rate = 1.01;
        params_test_adaptative.debug_display_rate = 10000;

        params_test_adaptative.roll_back_check_frequency = 20000;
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
                boost::multiprecision::mpfr_float proba = std::pow(bin_up,(dimension)/2.) - std::pow(bin_down,(dimension)/2.);
                boost::multiprecision::mpfr_float estimated = boost::multiprecision::exp(log_theta[i] - max) / tot;
                //std::cout << estimated << " " << proba << std::endl;
                error += boost::multiprecision::abs(estimated - proba)/proba;// + boost::multiprecision::abs(estimated - proba)/estimated;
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


void create_figure_cone(uint64_t num_steps,int num_repeats,int dim){

    //int num_repeats = 24;
    //uint64_t num_steps = 100000000;//50000000;

    //int dim = 15;

    std::vector<std::vector<std::pair<double,uint64_t>>> errors_cone_split_(num_repeats);
    std::vector<std::vector<std::pair<double,uint64_t>>> errors_cone_(num_repeats);
    std::vector<std::vector<std::pair<double,uint64_t>>> errors_no_cone_(num_repeats);

    /*test_ND_Cone cone_split_0(dim,true,true,0.5,0.1,false);
    test_ND_Cone cone_0(dim,true,false,0.5,0.1,false);
    test_ND_Cone no_cone_0(dim,false,false,0.5,0.1,false);*/
    test_ND_Cone cone_split_0(dim,false,false,0.5,0.1,false,0.5);
    test_ND_Cone cone_0(dim,false,false,0.5,0.1,false,0.05);
    test_ND_Cone no_cone_0(dim,false,false,0.5,0.1,false,0.005);


    /*errors_cone = cone_0.error_res;
    errors_cone_split = cone_split_0.error_res;
    errors_no_cone = no_cone_0.error_res;*/

    //omp_set_num_threads(2);

    //#pragma omp parallel for
    for(int i = 0; i < num_repeats; i++){
        test_ND_Cone cone(dim,false,false,0.5,0.1,false);
        test_ND_Cone no_cone(dim,false,false,0.5,0.1,false);
        test_ND_Cone cone_split(dim,false,false,0.5,0.1,false);
        cone.run(num_steps);
        no_cone.run(num_steps);
        cone_split.run(num_steps);

        errors_cone_[i] = cone.error_res;
        errors_no_cone_[i] = no_cone.error_res;
        errors_cone_split_[i] = cone_split.error_res;

        /*#pragma omp critical
        {
            for(int i = 0; i < errors_cone.size(); i++){
                errors_cone[i].first += cone.error_res[i].first;
                errors_no_cone[i].first += no_cone.error_res[i].first;
                errors_cone_split[i].first += cone_split.error_res[i].first;
            }
        }*/
    }

    std::vector<std::pair<double,uint64_t>> errors_cone_split = errors_cone_split_[0];
    std::vector<std::pair<double,uint64_t>> errors_cone = errors_cone_[0];
    std::vector<std::pair<double,uint64_t>> errors_no_cone = errors_no_cone_[0];

    for(int i = 1; i < num_repeats; i++){
        for(int j = 0; j < errors_cone_split.size(); j++){
            errors_cone_split[j].first += errors_cone_split_[i][j].first;
            errors_cone[j].first += errors_cone_[i][j].first;
            errors_no_cone[j].first += errors_no_cone_[i][j].first;
        }
    }


    std::string filename = "figure_energy_well_HESS" + std::to_string(dim) + ".txt";
    std::ofstream myfile;
    myfile.open (filename);

    for(int i = 0; i < errors_cone.size(); i++){
        errors_cone[i].first = errors_cone[i].first / (double)num_repeats;
        errors_no_cone[i].first = errors_no_cone[i].first / (double)num_repeats;
        errors_cone_split[i].first = errors_cone_split[i].first / (double)num_repeats;

        myfile << errors_cone[i].second << " " << errors_cone[i].first << " " << errors_no_cone[i].first << " " << errors_cone_split[i].first << std::endl;
        //myfile2 << errors_no_cone[i].first  << std::endl;
        std::cout << errors_cone[i].first << " " << errors_no_cone[i].first << std::endl;
    }

    myfile.close();

}



int main(int argc, char* argv[]){

    namespace po = boost::program_options;

    uint64_t num_steps;
    int num_repeats;
    int dim;


    po::options_description desc("Allowed options");
    desc.add_options()
            ("help,h", "produce help message")
            ("num_steps,n", po::value<uint64_t>(&num_steps)->default_value(100000),  "number of steps")
            ("num_repeats,r", po::value<int>(&num_repeats)->default_value(4), "number of repeats for the computation of the average error")
            ("dim,d", po::value<int>(&dim)->default_value(5), "dimension of the system")
            ;

    po::variables_map vm;
    po::store(po::parse_command_line(argc, argv, desc), vm);
    po::notify(vm);

    if (vm.count("help")) {
        std::cout << desc << "\n";
        return 1;
    }

    create_figure_cone(num_steps,num_repeats,dim);
    return -1;

}
