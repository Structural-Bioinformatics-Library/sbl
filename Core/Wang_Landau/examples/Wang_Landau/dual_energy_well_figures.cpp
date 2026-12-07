#include <iostream>
#include <random>
#include <vector>
#include <list>
#include <chrono>
#include <SBL/CSB/Wang_Landau.hpp>
#include <SBL/CSB/Gaussian_move_set.hpp>
#include <SBL/CSB/No_overstep_cone_move_set.hpp>
#include <SBL/CSB/Combined_move_set.hpp>
#include <SBL/CSB/Darting_move_set.hpp>



#include "boost/program_options.hpp"
#include <boost/format.hpp>
#include <boost/numeric/interval.hpp>
#include <boost/circular_buffer.hpp>



#include <iostream>
#include <fstream>

using namespace SBL::GT;

class Dual_Well_Physical_System{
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

    Dual_Well_Physical_System(Initial_Parameters params):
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


//=============================================================================================================================
//=============================================================================================================================
//=============================================================================================================================
//==-========================== Move Set Definition ===========================================================================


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

double Move_Set_Selector_Local::proba_gaussian = 0.5;

//in the composition data structures, indice 0 zill be no_overstep, indice 1 for Gaussian
using Local_MS_Traits = T_Combined_Move_Set_Traits_WL<Move_Set_Selector_Local,No_Overstep_Cone_Move_Set_Traits,Gaussian_Move_Set_Traits>;


//Finally, we combine the previous move set with the darting move set, with a tree structure
class Move_Set_Selector_Darting{
public:
    std::array<double,2> operator()(auto* const startingConf, auto* const newConformation,
                                    auto& move_params, auto* physical_system, auto& move_sets) const{
        std::array<double,2> selector;
        selector[0] = 1-proba_darting;
        selector[1] = proba_darting;
        return selector;
    }

    static double proba_darting;
};

double Move_Set_Selector_Darting::proba_darting = 0.5;

using Move_Set_Traits = T_Combined_Move_Set_Traits_WL<Move_Set_Selector_Darting,Local_MS_Traits,Darting_Move_Set_Traits>;


//=============================================================================================================================
//=============================================================================================================================
//=============================================================================================================================
//========================== Custom Wang-Landau Data structure ================================================================

//For this figure, we want to save how much time we spent in each well of the dual energy well.
//To that end, we have to create a custom Data Structure to hold this additional information.
//Note that this custom DS only works with the Dual_Well_Physical_System & our Move Set Traits since
//it does not take a Physical System or a Move Set Traits as a template parameter.


template <class Move_Set_Controller_Data>
class Bin_properties_custom : public T_Bin_properties<Move_Set_Controller_Data>{
public:
    double proportion = 0;
    double tot_steps_prop = 0;
};


class custom_DS: public T_WL_Data_Structure_MS<typename Dual_Well_Physical_System::Conformation,
        typename Move_Set_Traits::template Controller<typename Dual_Well_Physical_System::Conformation>,Bin_properties_custom>{

public:
    using Base = T_WL_Data_Structure_MS<typename Dual_Well_Physical_System::Conformation,
    typename Move_Set_Traits::template Controller<typename Dual_Well_Physical_System::Conformation>,Bin_properties_custom>;

    using Base::DS_Interface;
    using Base::DS_snapshot;

    //use constructors from base class (thanks C++11)
    using Base::T_WL_Data_Structure_MS;

    void update_histogram(const Base::DS_conformation& newpt,const Base::DS_conformation& oldpt,const bool& accepted,const bool& boundary_check, auto& move_stats,
                          auto& controller){
        Base::update_histogram(newpt,oldpt,accepted,boundary_check,move_stats,controller);
        if(oldpt.pt->data[0] > 0){
            Base::bin_properties[oldpt.bin_index].proportion++;
        }
        Base::bin_properties[oldpt.bin_index].tot_steps_prop++;

    }

};




//=============================================================================================================================
//=============================================================================================================================
//=============================================================================================================================


class Dual_Well_Parameters{
public:
    int dimension;
    double proba_darting;
    bool use_cone;
    double proba_cone;
    double proba_exploration;
    double sigma_exploration = 1;
    double flat_hist;
};


//Note that we do not derive from the WL_Simulation class here. Indeed, this usefull helper class does not allow for
//custom data structures.
class Dual_Well_Simulation{
public:

    typedef T_Wang_Landau<Dual_Well_Physical_System,Move_Set_Traits,custom_DS> WL_Dual_Well;


    //Dual_Well_Simulation(int dim,bool use_cone_,bool allow_split,double proba_cone_ = 0.5,double proba_exploration_ = 0.1,bool adaptative_ = false,double flat_hist_ = 0.1):
    Dual_Well_Simulation(Dual_Well_Parameters params_):
        params(params_)
    {}


    void run(uint64_t num_steps){

        WL_Dual_Well::Parameters params_test_adaptative;
        WL_Dual_Well::Physical_systems_parameters params_phy;
        WL_Dual_Well::WL_DS_Parameters params_ds;
        WL_Dual_Well::MS_controllers_parameters ms_controller_params;
        WL_Dual_Well::Move_Set_Parameters ms_params;

        //params_phy[0].radius = 0.1;
        params_phy[0].dimension = params.dimension;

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
        params_ds.base_ds_params.flat_histogram_threshold = params.flat_hist;
        params_ds.base_ds_params.density_updater_type = 2;
        params_ds.base_ds_params.accept_new_bins = true;
        params_ds.base_ds_params.energy_levels_continuous = true;
        params_ds.base_ds_params.new_bins_size = 0.1;

        //Move Set Parameters: see tree structure

        Move_Set_Selector_Darting::proba_darting = params.proba_darting;

        //No_Overstep_Cone_Move_Set
        T_No_Overstep_Cone_Move_Set_Controller<Dual_Well_Physical_System::Conformation>::Parameters ms_controller_params_;

        ms_controller_params_.proba_cone = params.proba_cone;
        ms_controller_params_.allow_splitting = false;//params.allow_splitting;
        ms_controller_params_.update_stopping_time = 7;
        ms_controller_params_.update_parameters_frequency = 10000;
        ms_controller_params_.use_cone = params.use_cone;
        ms_controller_params_.reduced_dimension = params.dimension;

        //std::get<0>(ms_params[0].params) = ms_params_;
        std::get<0>(std::get<0>(ms_controller_params[0].params).params) = ms_controller_params_;
        std::get<0>(std::get<0>(ms_params[0].params).params).coords_to_remove = {};
        //std::get<0>(ms_controller_params[0].params);


        //Gaussian Move Set
        std::get<1>(std::get<0>(ms_controller_params[0].params).params).sigma = params.sigma_exploration;
        std::get<1>(std::get<0>(ms_params[0].params).params).coords_to_remove = {};
        //TemplatePrint(std::get<0>(ms_params[0].params).params);

        Move_Set_Selector_Local::proba_gaussian = params.proba_exploration;

        //Darting move set
        T_Darting_Move_Set<Dual_Well_Physical_System::Conformation>::Parameters ms_darting_params;
        ms_darting_params.coord_to_remove = {};
        ms_darting_params.threshold = 1;

        std::vector<double> min0(params.dimension);
        std::vector<double> min1(params.dimension);
        min0[0] = -1./std::sqrt(2);
        min1[0] = 1./std::sqrt(2);
        for(int i = 1; i < params.dimension; i++){
            min0[i] = 0;
            min1[i] = 0;
        }

        std::vector<std::vector<double>> minimas = {min0,min1};

        ms_darting_params.minimas = minimas;
        std::get<1>(ms_params[0].params) = ms_darting_params;

        params_test_adaptative.save_type = DoS_save_frequency_type::Log_scale;
        params_ds.base_ds_params.save_events = false;
        params_test_adaptative.save_rate = 1.005;
        params_test_adaptative.debug_display_rate = 10000;

        params_test_adaptative.roll_back_check_frequency = 2000;

        //launch simulation
        WL_Dual_Well WL_instance(params_test_adaptative,params_ds,params_phy,ms_controller_params,ms_params);
        WL_instance.run_WL(num_steps);

        //save result
        save_results(WL_instance);

    }

    void save_results(WL_Dual_Well& WL_instance){
        std::string filename = "figure_dual_energy_well_history_" + std::to_string(params.dimension) +
                "_proba_darting_" + std::to_string(params.proba_darting) + ".txt";
        std::ofstream myfile;
        myfile.open (filename);

        std::string filename_prop = "figure_dual_energy_well_" + std::to_string(params.dimension) +
                "_proba_darting_" + std::to_string(params.proba_darting) + ".txt";
        std::ofstream myfile_prop;
        myfile_prop.open (filename_prop);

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

            double vol_tot = 0;
            for(int i = 0; i < snap.ds_snapshot.bin_properties.size();i++){
                double bin_up = snap.ds_snapshot.bin_ranges[i].second;
                double bin_down = snap.ds_snapshot.bin_ranges[i].first;
                double vol_bin = std::pow(bin_up,params.dimension/2.) - std::pow(bin_down,params.dimension/2.);
                vol_bin += std::pow(std::max(0.2,bin_up) - 0.2,params.dimension/2.) - std::pow(std::max(0.2,bin_down) - 0.2,params.dimension/2.);
                //if(bin_up > 0.2) vol_bin_ += std::pow(bin_up - 0.2,dimension/2.) - std::pow(max(0.2,bin_down),dimension/2.);
                vol_tot += vol_bin;
            }

            std::vector<double> probas = {3.046502156357044e-11, 2.07884098333424e-07, 5.220317712950873e-05, 0.0029269022049055356, 0.06911119515495724, 0.9279094915484444};

            boost::multiprecision::mpfr_float error = 0;
            double prop = 0;
            for(int i = 0; i < snap.ds_snapshot.bin_properties.size();i++){
                double bin_up = snap.ds_snapshot.bin_ranges[i].second;
                double bin_down = snap.ds_snapshot.bin_ranges[i].first;
                double vol_bin = std::pow(bin_up,params.dimension/2.) - std::pow(bin_down,params.dimension/2.);
                vol_bin += std::pow(std::max(0.2,bin_up) - 0.2,params.dimension/2.) - std::pow(std::max(0.2,bin_down) -  0.2,params.dimension/2.);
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

            double e = error.convert_to<double>();
            //res.push_back({e,snap.ds_snapshot.num_steps,prop});

            //std::get<0>(errors_cone[i]) = std::get<0>(errors_cone[i]) / (double)num_repeats;
            myfile_prop << snap.ds_snapshot.num_steps << " " << e << " " << prop << std::endl;
        }

        myfile.close();


        /*for(int i = 0; i < errors_cone.size(); i++){
            std::get<0>(errors_cone[i]) = std::get<0>(errors_cone[i]) / (double)num_repeats;
            myfile_prop << std::get<1>(errors_cone[i]) << " " << std::get<0>(errors_cone[i]) << " " << std::get<2>(errors_cone[i]) << std::endl;
        }*/

        myfile_prop.close();
    }

    /*int dimension;
    bool use_cone;
    bool allow_splitting;

    double proba_cone;
    double proba_exploration;
    double flat_hist;*/
    Dual_Well_Parameters params;

    std::vector<std::tuple<double,uint64_t,double>> res;
};


/*void create_figure_cone(uint64_t num_steps,int num_repeats,int dim){

    for(int i = 0; i < num_repeats; i++){
        //int dim,bool use_cone_,bool allow_split,double proba_cone_ = 0.5,double proba_exploration_ = 0.1,bool adaptative_ = false,double flat_hist_ = 0.1
        Dual_Well_Parameters params;
        params.dimension = dim;
        params.use_cone = true;
        params.proba_cone = 0.5;
        params.proba_exploration = 0.1;
        params.flat_hist = 0.1;
        Dual_Well_Simulation sim(params);
        sim.run(num_steps);
    }


}*/



int main(int argc, char* argv[]){

    namespace po = boost::program_options;

    uint64_t num_steps;
    double proba_darting;
    int dim;


    po::options_description desc("Allowed options");
    desc.add_options()
            ("help,h", "produce help message")
            ("num_steps,n", po::value<uint64_t>(&num_steps)->default_value(1000000),  "number of steps")
            ("proba_darting", po::value<double>(&proba_darting)->default_value(0.5),  "probability of attempting a darting move")
            ("dim,d", po::value<int>(&dim)->default_value(2), "dimension of the system")
            ;

    po::variables_map vm;
    po::store(po::parse_command_line(argc, argv, desc), vm);
    po::notify(vm);

    if (vm.count("help")) {
        std::cout << desc << "\n";
        return 1;
    }

    Dual_Well_Parameters params;
    params.dimension = dim;
    params.proba_darting = proba_darting;
    params.use_cone = true;
    params.proba_cone = 0.5;
    params.proba_exploration = 0.1;
    params.flat_hist = 0.1;

    Dual_Well_Simulation sim(params);
    sim.run(num_steps);


    return -1;

}
