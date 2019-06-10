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
#include <SBL/CSB/Darting_Move_Set2.hpp>
//#include <SBL/CSB/WL_XML_Serializer.hpp>

//#include "BLN69_example.hpp"

#include "boost/program_options.hpp"
#include <boost/format.hpp>
#include <boost/archive/xml_iarchive.hpp>
#include <boost/archive/xml_oarchive.hpp>
#include <boost/serialization/vector.hpp>
#include <boost/numeric/interval.hpp>
#include <boost/circular_buffer.hpp>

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

            double e = 0;
            e += std::pow(conf->get_data()[0],4)- std::pow(conf->get_data()[0],2);
            conf->get_grad()[0] = 4*std::pow(conf->get_data()[0],3) - 2*conf->get_data()[0];
            for(int i = 1; i < conf->get_data().size(); i++){
                e+= std::pow(conf->get_data()[i],2);
                conf->get_grad()[i] = 2*conf->get_data()[i];
            }
            conf->energy = e;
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

            conf->hessian(0,0) = 4*3*std::pow(conf->get_data()[0],2) - 2;
        }

        virtual bool check_boundary_condition_fast(const Conformation* const pt) final{
            //TODO non symetric space
            //return pt->data[0] > 0 && pt->data[0] < 1;
            return (pt->energy < 1 && pt->data[0] > -1 && pt->data[0] < 1);
        }

        virtual bool check_boundary_condition_slow(const Conformation* const pt) final{
            return true;
        }

        virtual void get_starting_sample(Conformation* conf) final{

            conf->get_data().resize(dim);
            conf->get_grad().resize(dim);
            for(int i =0;i<dim;i++){
                conf->get_data()[i] = 0.1;
            }
            conf->get_data()[0] = 0.5;
            conf->hessian = Eigen::MatrixXd(dim,dim);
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
                        auto& move_params, auto* physical_system, auto& move_sets) const{
            std::array<double,2> selector;
            selector[0] = 0.5;
            selector[1] = 0.5;
            return selector;
        }
    };

    using Move_Set_Traits = Composition_Move_Set_Traits_WL<Move_Set_Selector,Darting_Move_Set_Traits,Gradient_Move_Set_Traits>;

    template <class Move_Set_Controller_Data>
    class Bin_properties_custom : public Bin_properties_MS<Move_Set_Controller_Data>{
    public:
        double proportion = 0;
        double tot_steps_prop = 0;
    };

    template<class Bin_properties>
    class DS_snapshot_custom : public DS_snapshot_default<Bin_properties>{
    public:
        uint64_t num_steps_mixing = 0;
        uint64_t num_mixing = 0;
        boost::circular_buffer<int> points_history;
    };

    class custom_DS: public T_WL_Data_Structure_MS<typename Physical_System::Conformation,
            typename Move_Set_Traits::template Controller<typename Physical_System::Conformation>,Bin_properties_custom,DS_snapshot_custom>{

    public:
        using Base = T_WL_Data_Structure_MS<typename Physical_System::Conformation,
        typename Move_Set_Traits::template Controller<typename Physical_System::Conformation>,Bin_properties_custom,DS_snapshot_custom>;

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
            if(oldpt.pt->data[0] > 0){
                Base::bin_properties[oldpt.bin_index].proportion++;
            }
            Base::bin_properties[oldpt.bin_index].tot_steps_prop++;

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
            points_history.push_back(oldpt.bin_index);
        }

        virtual Snapshot_ptr create_snapshot(){

            Snapshot_ptr snap = Base::create_snapshot();
            snap->num_mixing = num_mixing;
            snap->num_steps_mixing = num_steps_mixing;
            snap->points_history = points_history;
            return snap;
        }

        uint64_t num_steps_mixing = 0;
        uint64_t num_mixing = 0;
        bool is_mixing = false;
        boost::circular_buffer<int> points_history = boost::circular_buffer<int>(10000);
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
        double step = 0.2;
        double b = a + step;

        double epsilon = 0.00001;
        params_ds.base_ds_params.initial_bins.push_back({-0.25,0});
        params_ds.base_ds_params.initial_bins.push_back({0,0.2});
        params_ds.base_ds_params.initial_bins.push_back({0.2,0.4});
        params_ds.base_ds_params.initial_bins.push_back({0.4,0.6});
        params_ds.base_ds_params.initial_bins.push_back({0.6,0.8});
        params_ds.base_ds_params.initial_bins.push_back({0.8,1});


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
        min0[0] = -1./std::sqrt(2);
        min1[0] = 1./std::sqrt(2);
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
        params_test_adaptative.debug_display_rate = 10000;

        params_test_adaptative.roll_back_check_frequency = 2000;
        //params_test.WL_DS_params
        WL_Radial WL_test_radial(params_test_adaptative,params_ds,params_phy,ms_controller_params,ms_params);
        WL_test_radial.run_WL(num_steps);

        std::string filename = "figure_dual_energy_well_history_" + std::to_string(dimension) + ".txt";
        std::ofstream myfile;
        myfile.open (filename);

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

            std::vector<double> probas = {3.046502156357044e-11, 2.07884098333424e-07, 5.220317712950873e-05, 0.0029269022049055356, 0.06911119515495724, 0.9279094915484444};

            boost::multiprecision::mpfr_float error = 0;
            double prop = 0;
            for(int i = 0; i < snap.ds_snapshot.bin_properties.size();i++){
                double bin_up = snap.ds_snapshot.bin_ranges[i].second;
                double bin_down = snap.ds_snapshot.bin_ranges[i].first;
                double vol_bin = std::pow(bin_up,dimension/2.) - std::pow(bin_down,dimension/2.);
                vol_bin += std::pow(std::max(0.2,bin_up) - 0.2,dimension/2.) - std::pow(std::max(0.2,bin_down) -  0.2,dimension/2.);
                boost::multiprecision::mpfr_float proba = probas[i];// = vol_bin / vol_tot;
                boost::multiprecision::mpfr_float estimated = boost::multiprecision::exp(log_theta[i] - max) / tot;
                //std::cout << estimated << " " << proba << std::endl;
                error += boost::multiprecision::abs(estimated - proba)/proba;// + boost::multiprecision::abs(estimated - proba)/estimated;
                std::cout << "[ " << bin_down << "," << bin_up << "] " << estimated <<  " " << proba <<
                             " proportion " << snap.ds_snapshot.bin_properties[i].proportion/snap.ds_snapshot.bin_properties[i].tot_steps_prop << std::endl;
                prop += snap.ds_snapshot.bin_properties[i].proportion;
            }
            error = error / snap.ds_snapshot.bin_properties.size();
            prop /= snap.ds_snapshot.num_steps;
            std::cout << "step " << snap.ds_snapshot.num_steps << " error " << error << std::endl;
            if(snap.ds_snapshot.num_mixing) std::cout << "mixing " << snap.ds_snapshot.num_steps_mixing / snap.ds_snapshot.num_mixing << std::endl;

            myfile << snap.ds_snapshot.num_steps << " ";
            for(int i = 0; i < snap.ds_snapshot.points_history.size();i++){
                myfile << snap.ds_snapshot.points_history[i] << " ";
                //std::cout << snap.ds_snapshot.points_history[i] << " ";
            }
            myfile << std::endl;

            double e = error.convert_to<double>();
            res.push_back({e,snap.ds_snapshot.num_steps,prop});
        }

        myfile.close();

    }

    int dimension;
    bool use_cone;
    bool allow_splitting;

    double proba_cone;
    double proba_exploration;
    bool adaptative;

    double flat_hist;

    std::vector<std::tuple<double,uint64_t,double>> res;
};


void create_figure_cone(uint64_t num_steps,int num_repeats,int dim){

    //int num_repeats = 24;
    //uint64_t num_steps = 100000000;//50000000;

    //int dim = 15;

    std::vector<std::vector<std::pair<double,uint64_t>>> errors_cone_split_(num_repeats);
    std::vector<std::vector<std::tuple<double,uint64_t,double>>> errors_cone_(num_repeats);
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
        //test_ND_Cone no_cone(dim,false,false,0.5,0.1,false);
        //test_ND_Cone cone_split(dim,true,true,0.5,0.1,false);
        cone.run(num_steps);


        errors_cone_[i] = cone.res;
    }

    //std::vector<std::pair<double,uint64_t>> errors_cone_split = errors_cone_split_[0];
    std::vector<std::tuple<double,uint64_t,double>> errors_cone = errors_cone_[0];
    //std::vector<std::pair<double,uint64_t>> errors_no_cone = errors_no_cone_[0];

    for(int i = 1; i < num_repeats; i++){
        for(int j = 0; j < errors_cone.size(); j++){
            //errors_cone_split[j].first += errors_cone_split_[i][j].first;
            std::get<0>(errors_cone[j]) += std::get<0>(errors_cone_[i][j]);
            std::get<2>(errors_cone[j]) = std::get<2>(errors_cone_[i][j]);
            //errors_no_cone[j].first += errors_no_cone_[i][j].first;
        }
    }


    std::string filename = "figure_dual_energy_well_" + std::to_string(dim) + ".txt";
    std::ofstream myfile;
    myfile.open (filename);

    for(int i = 0; i < errors_cone.size(); i++){
        std::get<0>(errors_cone[i]) = std::get<0>(errors_cone[i]) / (double)num_repeats;

        myfile << std::get<1>(errors_cone[i]) << " " << std::get<0>(errors_cone[i]) << " " << std::get<2>(errors_cone[i]) << std::endl;
        //myfile2 << errors_no_cone[i].first  << std::endl;
        //std::cout << "cone: " << errors_cone[i].first << " no cone: " << errors_no_cone[i].first << std::endl;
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
