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

#include "2Dexample.h"

//#include "WL_density_of_states_updater.hpp"

//#include <SBL/CSB/WL_v2.hpp>
#include <SBL/CSB/WL_MS.hpp>
#include <SBL/CSB/Gradient_Move_Set.hpp>
#include <SBL/CSB/Composition_Move_Set.hpp>
#include <SBL/CSB/Darting_Move_Set.hpp>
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

//typedef T_Wang_Landau_2_Adaptative_Hess<Physical_System_2D_Hess_Fast> WL_2D_2_adaptative;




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


    class Physical_System{
    public:

        class Conformation{
        public:
            typedef std::vector<double> Data_Type;
            typedef double Float_Type;

        public:
            std::vector<double> data;
            std::vector<double> grad;
            Eigen::MatrixXd hessian;

        public:
            double energy;

        public:
            double get_energy() const {return energy;}
            std::vector<double>& get_data(){return data;}
            const std::vector<double>& get_data()const{return data;}

            std::vector<double>& get_grad(){return grad;}
            const std::vector<double>& get_grad()const {return grad;}

            Eigen::MatrixXd& get_hessian(){return hessian;}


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

            if(conf->data[0] < 0){

                double r2 = 0;
                r2 += std::pow(conf->data[0] - (-dist_center) ,2);
                for(int i = 1 ; i < conf->data.size(); i++){
                    r2+=std::pow(conf->data[i],2);
                }

                conf->energy = r2;

                conf->grad[0] = 2*(conf->data[0] - (-dist_center));
                for(int i = 1 ; i < conf->data.size(); i++){
                    conf->grad[i] = 2*(conf->data[i]);
                }
            }

            if(conf->data[0] > 0){

                double r2 = 0.2;
                r2 += std::pow(conf->data[0] - (dist_center) ,2);
                for(int i = 1 ; i < conf->data.size(); i++){
                    r2+=std::pow(conf->data[i],2);
                }

                conf->energy = r2;

                conf->grad[0] = 2*(conf->data[0] - (dist_center));
                for(int i = 1 ; i < conf->data.size(); i++){
                    conf->grad[i] = 2*(conf->data[i]);
                }
            }
        }

        void compute_hessian(Conformation* conf){
            for(int i = 0; i < conf->get_data().size(); i++){
                for(int j = 0; j < conf->get_data().size(); j++){
                    if(i == j)
                        conf->hessian(i,j) = 2;
                    else
                        conf->hessian(i,j) = 0;
                }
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
            conf->get_data()[0] = -dist_center + 0.1;
            conf->hessian = Eigen::MatrixXd(dim,dim);
            compute_energy(conf);
        }

        unsigned int get_dimension(){
            return dim;
        }

        int dim;
        double dist_center = 10;

    };


    class Move_Set_Selector{
    public:
        std::array<double,2> operator()(auto* const startingConf, auto* const newConformation,
                        auto& move_params, auto* physical_system, auto& move_sets) const{
            std::array<double,2> selector;
            selector[0] = 0.5;
            selector[1] = 0.5;
            return selector;
        }
    };

    using Move_Set_Traits = Composition_Move_Set_Traits_WL<Move_Set_Selector,Darting_Move_Set_Traits,Gradient_Move_Set_Traits>;

    typedef T_Wang_Landau<Physical_System,Move_Set_Traits> WL_Radial;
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

        //using ctrl_params_grad = decltype(std::get<0>(ms_params[0].params));

        Gradient_Move_Set_Controller<Physical_System::Conformation>::Parameters ms_controller_params_;

        ms_controller_params_.proba_exploration = proba_exploration;
        ms_controller_params_.adaptative = adaptative;
        ms_controller_params_.proba_cone = proba_cone;
        ms_controller_params_.allow_splitting = allow_splitting;
        //std::cout << " allow_spl" << allow_split
        ms_controller_params_.update_stopping_time = 7;
        ms_controller_params_.update_parameters_frequency = 10000;
        ms_controller_params_.use_cone = use_cone;
        ms_controller_params_.reduced_dimension = dimension;

        //std::get<0>(ms_params[0].params) = ms_params_;
        std::get<1>(ms_controller_params[0].params) = ms_controller_params_;

        Darting_Move_Set<Physical_System::Conformation>::Parameters ms_darting_params;
        ms_darting_params.coord_to_remove = {};
        ms_darting_params.threshold = 1;

        std::vector<double> min0(dimension);
        std::vector<double> min1(dimension);
        min0[0] = -10;
        min1[0] = 10;
        for(int i = 1; i < dimension; i++){
            min0[i] = 0;
            min1[i] = 0;
        }

        std::vector<std::vector<double>> minimas = {min0,min1};

        ms_darting_params.minimas = minimas;
        std::get<0>(ms_params[0].params) = ms_darting_params;

        //ms_controller_params[0] = ms_controller_params_;

        std::get<1>(ms_params[0].params).coords_to_remove = {};

        /*params_test_adaptative.use_cone = use_cone;

        params_test_adaptative.allow_splitting = allow_splitting;
        params_test_adaptative.bin_splits_stopping_time = 7;
        params_test_adaptative.bin_split_check_frequency = 10000;//10000;
        params_test_adaptative.start_radius = 0.05;*/

        params_test_adaptative.save_type = DoS_save_frequency_type::Log_scale;
        params_ds.base_ds_params.save_events = false;
        params_test_adaptative.save_rate = 1.005;
        params_test_adaptative.debug_display_rate = 100000;

        params_test_adaptative.roll_back_check_frequency = 2000;
        //params_test.WL_DS_params
        WL_Radial WL_test_radial(params_test_adaptative,params_ds,params_phy,ms_controller_params,ms_params);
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

            double vol_tot = 0;
            for(int i = 0; i < snap.ds_snapshot.bin_properties.size();i++){
                double bin_up = snap.ds_snapshot.bin_ranges[i].second;
                double bin_down = snap.ds_snapshot.bin_ranges[i].first;
                double vol_bin = std::pow(bin_up,dimension/2.) - std::pow(bin_down,dimension/2.);
                vol_bin += std::pow(std::max(0.2,bin_up) - 0.2,dimension/2.) - std::pow(std::max(0.2,bin_down) - 0.2,dimension/2.);
                //if(bin_up > 0.2) vol_bin_ += std::pow(bin_up - 0.2,dimension/2.) - std::pow(max(0.2,bin_down),dimension/2.);
                vol_tot += vol_bin;
            }

            boost::multiprecision::mpfr_float error = 0;
            for(int i = 0; i < snap.ds_snapshot.bin_properties.size();i++){
                double bin_up = snap.ds_snapshot.bin_ranges[i].second;
                double bin_down = snap.ds_snapshot.bin_ranges[i].first;
                double vol_bin = std::pow(bin_up,dimension/2.) - std::pow(bin_down,dimension/2.);
                vol_bin += std::pow(std::max(0.2,bin_up) - 0.2,dimension/2.) - std::pow(std::max(0.2,bin_down) -  0.2,dimension/2.);
                boost::multiprecision::mpfr_float proba = vol_bin / vol_tot;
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

    #pragma omp parallel for
    for(int i = 0; i < num_repeats; i++){
        test_ND_Cone cone(dim,true,false,0.5,0.1,false);
        test_ND_Cone no_cone(dim,false,false,0.5,0.1,false);
        test_ND_Cone cone_split(dim,true,true,0.5,0.1,false);
        cone.run(num_steps);
        //no_cone.run(num_steps);
        //cone_split.run(num_steps);

        errors_cone_[i] = cone.error_res;
        //errors_no_cone_[i] = no_cone.error_res;
        //errors_cone_split_[i] = cone_split.error_res;

        /*#pragma omp critical
        {
            for(int i = 0; i < errors_cone.size(); i++){
                errors_cone[i].first += cone.error_res[i].first;
                errors_no_cone[i].first += no_cone.error_res[i].first;
                errors_cone_split[i].first += cone_split.error_res[i].first;
            }
        }*/
    }

    //std::vector<std::pair<double,uint64_t>> errors_cone_split = errors_cone_split_[0];
    //std::vector<std::pair<double,uint64_t>> errors_cone = errors_cone_[0];
    //std::vector<std::pair<double,uint64_t>> errors_no_cone = errors_no_cone_[0];

    /*for(int i = 1; i < num_repeats; i++){
        for(int j = 0; j < errors_cone_split.size(); j++){
            //errors_cone_split[j].first += errors_cone_split_[i][j].first;
            //errors_cone[j].first += errors_cone_[i][j].first;
            //errors_no_cone[j].first += errors_no_cone_[i][j].first;
        }
    }*/


    std::string filename = "figure_energy_well_" + std::to_string(dim) + ".txt";
    std::ofstream myfile;
    myfile.open (filename);

    /*for(int i = 0; i < errors_cone.size(); i++){
        errors_cone[i].first = errors_cone[i].first / (double)num_repeats;
        errors_no_cone[i].first = errors_no_cone[i].first / (double)num_repeats;
        errors_cone_split[i].first = errors_cone_split[i].first / (double)num_repeats;

        myfile << errors_cone[i].second << " " << errors_cone[i].first << " " << errors_no_cone[i].first << " " << errors_cone_split[i].first << std::endl;
        //myfile2 << errors_no_cone[i].first  << std::endl;
        std::cout << "cone: " << errors_cone[i].first << " no cone: " << errors_no_cone[i].first << std::endl;
    }*/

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
            ("num_steps,n", po::value<uint64_t>(&num_steps)->default_value(1000000),  "number of steps")
            ("num_repeats,r", po::value<int>(&num_repeats)->default_value(1), "number of repeats for the computation of the average error")
            ("dim,d", po::value<int>(&dim)->default_value(2), "dimension of the system")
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
