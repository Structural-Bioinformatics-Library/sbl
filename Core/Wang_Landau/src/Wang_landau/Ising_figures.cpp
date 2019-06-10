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
#include <boost/circular_buffer.hpp>

#include <Eigen/Eigen>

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
    double T;

    std::string get_filename(){
        return output_names + "Ising"
                + "_flat_hist_" + std::to_string(flat_hist)
                + ".txt";
    }
};


class Gaussian_Simulation{
public:

    Gaussian_Simulation(Parameters params):
        dimension(params.dim),
        use_cone(params.use_cone),
        allow_splitting(params.allow_split),
        proba_cone(params.proba_cone),
        proba_exploration(params.proba_gaussian),
        gaussian_sigma(params.gaussian_sigma),
        adaptative(false),
        flat_hist(params.flat_hist),
        filename(params.get_filename()),
        T(params.T)
    {}


    template <int L>
    class Spin_Physical_System{
    public:
        class Conformation{
        public:
            std::array<int,L*L> spins;
            double energy;
            double get_energy() const {return energy;}
            std::array<int,L*L>& get_data(){return spins;}
            const std::array<int,L*L>& get_data()const{return spins;}
        };

    private:
        std::random_device rd;     // only used once to initialise (seed) engine
        std::mt19937 rng;    // random-number engine used (Mersenne-Twister in this case)
        std::uniform_int_distribution<int> uni; // guaranteed unbiased
    public:

        struct Initial_Parameters{

        };


        Spin_Physical_System(Initial_Parameters params):rng(0),uni(0,L-1){//rng(rd()),uni(0,L-1){
        }


        void get_starting_sample(Conformation* conf){
            set_to_one(conf);
            compute_energy(conf);
            //return system;
        }

        void flip(Conformation* c,unsigned i,unsigned j) {

            if(i < L-1) c->energy += c->spins[i+j*L]*c->spins[i+1+j*L];
            else      c->energy += c->spins[i+j*L]*c->spins[j*L];
            if(i > 0) c->energy += c->spins[i+j*L]*c->spins[i-1+j*L];
            else      c->energy += c->spins[i+j*L]*c->spins[L -1 + j*L];
            if(j < L-1) c->energy += c->spins[i+j*L]*c->spins[i+(j+1)*L];
            else      c->energy += c->spins[i+j*L]*c->spins[i];
            if(j > 0) c->energy += c->spins[i+j*L]*c->spins[i+(j-1)*L];
            else      c->energy += c->spins[i+j*L]*c->spins[i+(L-1)*L];


            c->spins[i+j*L] = -c->spins[i+j*L];

            if(i < L-1) c->energy -= c->spins[i+j*L]*c->spins[i+1+j*L];
            else      c->energy -= c->spins[i+j*L]*c->spins[j*L];
            if(i > 0) c->energy -= c->spins[i+j*L]*c->spins[i-1+j*L];
            else      c->energy -= c->spins[i+j*L]*c->spins[L -1 + j*L];
            if(j < L-1) c->energy -= c->spins[i+j*L]*c->spins[i+(j+1)*L];
            else      c->energy -= c->spins[i+j*L]*c->spins[i];
            if(j > 0) c->energy -= c->spins[i+j*L]*c->spins[i+(j-1)*L];
            else      c->energy -= c->spins[i+j*L]*c->spins[i+(L-1)*L];

        }

        void compute_energy(Conformation* c){
            int energy =0;
            for(unsigned i = 0;i<L;i++)
            {
                for(unsigned j = 0;j<L;j++)
                {
                    if(i < L-1) energy += c->spins[i+j*L]*c->spins[i+1+j*L];
                    else      energy += c->spins[i+j*L]*c->spins[j*L];
                    if(i > 0) energy += c->spins[i+j*L]*c->spins[i-1+j*L];
                    else      energy += c->spins[i+j*L]*c->spins[L -1 + j*L];
                    if(j < L-1) energy += c->spins[i+j*L]*c->spins[i+(j+1)*L];
                    else      energy += c->spins[i+j*L]*c->spins[i];
                    if(j > 0) energy += c->spins[i+j*L]*c->spins[i+(j-1)*L];
                    else      energy += c->spins[i+j*L]*c->spins[i+(L-1)*L];
                }
                /*int n1 = i+1;
                 *      int n2 = i-1;
                 *      int n3 = i+L;
                 *      int n4 = i-L;
                 *      if(n1<L*L) energy+= spins[i]==spins[n1];
                 *      if(n2>=0) energy+= spins[i]==spins[n2];
                 *      if(n3<L*L) energy+= spins[i]==spins[n3];
                 *      if(n4>=0) energy+= spins[i]==spins[n4];*/
            }
            c->energy = -energy/2;

        }

        void set_to_one(Conformation* c){
            for(unsigned i = 0;i<L*L;i++)
            {
                c->spins[i] = 1;
            }
        }

        bool check_boundary_condition_fast(const Conformation* const pt){
            return true;
        }

        bool check_boundary_condition_slow(const Conformation* const pt){
            return true;
        }

        /*std::pair<Spin_system<L>,double> get_sample(const Spin_system<L>& system){
            Spin_system<L> newsys = system;

            int i = uni(rng);
            int j = uni(rng);
            newsys.flip(i,j);
            return {newsys,1};// the markov chain is reversible, thus no need for correction in the Metropolis part
        }*/
        static constexpr int grid_size = L;
    };



    struct Spin_Move_Params{
    };

    struct Spin_Move_Stats{};

    template <class Conformation>
    class Spin_Move_Set{//: public Move_Set_Base<Conformation,Gaussian_Move_Params>{
    public:
        typedef Spin_Move_Params Move_Params;

        using Move_Stats = Spin_Move_Stats;

        struct Parameters{};

        Spin_Move_Set() = default;

        Spin_Move_Set(auto* physical_system,Parameters params):rng(std::random_device{}()),uni(0,physical_system->grid_size - 1)
        {}

        std::pair<double,Move_Stats> generate_conformation(Conformation* start, Conformation* end, Move_Params& params,auto* physical_system){

            int i = uni(rng);
            int j = uni(rng);
            end->spins = start->spins;
            end->energy = start->energy;
            physical_system->flip(end,i,j);
            //physical_system->compute_energy(end);

            std::pair<double,Move_Stats> res;
            res.first = 1;
            return res;
        }

        double get_move_probability(Conformation* start, Conformation* end, Move_Params params,auto* physical_system){
            return 1;
        }

    private:

        std::mt19937 rng;
        std::uniform_int_distribution<int> uni; // guaranteed unbiased

    };


    template<class Conformation>
    class Spin_Move_Set_Controller{
    public:

        struct Parameters{};
        class Move_Set_Controller_Data{};

        Spin_Move_Set_Controller() = default;

        Spin_Move_Set_Controller(Parameters params){}

        void update_info(const auto& newpt,const auto& oldpt,
                         const bool& accepted,const bool& boundary_check, Spin_Move_Stats& move_stats,
                         auto& data_interface){}

        void reset_bin_info(Move_Set_Controller_Data& move_set_data){}

        Spin_Move_Params get_move_params(auto& x,auto& WL_DS_Interface){
            Spin_Move_Params params;
            return params;
        }

        void update_parameters_before_move(auto& current_ds_conformation,auto& next_ds_conformation,auto& WL_DS_Interface,auto& move_set,auto* physical_system){}

        std::vector<int> update_parameters(auto& WL_DS_Interface){
            std::vector<int> a;
            return a;
        }
    };


    class Spin_Move_Set_Traits{
    public:
        template<class Conformation>
        using Move_Set = Spin_Move_Set<Conformation>;
        template<class Conformation>
        using Controller = Spin_Move_Set_Controller<Conformation>;
    };



    using Move_Set_Traits = Spin_Move_Set_Traits;//Composition_Move_Set_Traits_WL<Move_Set_Selector,Gradient_Move_Set_Traits,Gradient_Move_Set_Traits>;


    using Physical_System = Spin_Physical_System<16>;

    template <class Move_Set_Controller_Data>
    class Bin_properties_Integration : public Bin_properties_MS<Move_Set_Controller_Data>{
    public:
        double f_accumulate = 0;
        uint64_t num_f_eval = 0;
    };


    template<class Bin_properties>
    class DS_snapshot_custom : public DS_snapshot_default<Bin_properties>{
    public:
        uint64_t num_steps_mixing = 0;
        uint64_t num_mixing = 0;
        boost::circular_buffer<int> points_history;
        std::vector<std::pair<uint64_t,uint64_t>> climbs;
        std::vector<std::pair<uint64_t,uint64_t>> descents;
    };

    class custom_DS: public T_WL_Data_Structure_MS<typename Physical_System::Conformation,
            typename Move_Set_Traits::template Controller<typename Physical_System::Conformation>,Bin_properties_Integration,DS_snapshot_custom>{

    public:
        using Base = T_WL_Data_Structure_MS<typename Physical_System::Conformation,
        typename Move_Set_Traits::template Controller<typename Physical_System::Conformation>,Bin_properties_Integration,DS_snapshot_custom>;

        using Base::DS_Interface;
        using Base::DS_snapshot;

        using Base::T_WL_Data_Structure_MS;

        double f(const Base::DS_conformation& x){
            return 1;
        }

        void update_histogram(const Base::DS_conformation& newpt,const Base::DS_conformation& oldpt,const bool& accepted,const bool& boundary_check, auto& move_stats,
                              auto& controller){
            Base::update_histogram(newpt,oldpt,accepted,boundary_check,move_stats,controller);

            if(accepted){
                Base::bin_properties[newpt.bin_index].f_accumulate += f(newpt);
                Base::bin_properties[newpt.bin_index].num_f_eval++;
            }
            else{
                Base::bin_properties[oldpt.bin_index].f_accumulate += f(oldpt);
                Base::bin_properties[oldpt.bin_index].num_f_eval++;
            }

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
            snap->points_history = points_history;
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
        //params_phy[0].dimension = dimension;
        //params_phy[0].T = T;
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
        params_ds.base_ds_params.energy_levels_continuous = false;
        params_ds.base_ds_params.new_bins_size = 0.1;

        //params_ds.base_ds_params.one_over_t_algo = WL_Radial::WL_DS_Parameters::One_Over_t_Policy::One_Over_t_Deterministic;

        //using ctrl_params_grad = decltype(std::get<0>(ms_params[0].params));

        Gradient_Move_Set_Controller<Physical_System::Conformation>::Parameters ms_controller_params_;

        ms_controller_params_.proba_exploration = proba_exploration;
        ms_controller_params_.adaptative = adaptative;
        ms_controller_params_.proba_cone = proba_cone;
        ms_controller_params_.radius = gaussian_sigma;
        ms_controller_params_.allow_splitting = allow_splitting;
        //std::cout << " allow_spl" << allow_split
        ms_controller_params_.update_stopping_time = 7;
        ms_controller_params_.update_parameters_frequency = 10000;
        ms_controller_params_.use_cone = use_cone;
        ms_controller_params_.reduced_dimension = dimension;

        //std::get<0>(ms_params[0].params) = ms_params_;
        //std::get<1>(ms_params[0].params) = ms_params_;
        //ms_controller_params[0] = ms_controller_params_;
        //ms_controller_params[1] = ms_controller_params_;

        //ms_params[0].coords_to_remove = {};
        //ms_params[1].coords_to_remove = {};


        params_test_adaptative.save_type = DoS_save_frequency_type::Log_scale;
        params_ds.base_ds_params.save_events = false;
        params_test_adaptative.save_rate = 1.01;
        params_test_adaptative.debug_display_rate = 1000000;

        params_test_adaptative.roll_back_check_frequency = 2000;
        //params_test.WL_DS_params
        WL_Radial WL_test_radial(params_test_adaptative,params_ds,params_phy,ms_controller_params,ms_params);
        WL_test_radial.run_WL(num_steps);



        //=====================================================================================================
        //save results + compute error
        //=====================================================================================================

        std::vector<boost::multiprecision::mpfr_float> number_of_states;
        std::ifstream inputFile("isingcoeffs");
        boost::multiprecision::mpfr_float current_number = 0;
        while (inputFile >> current_number){
            if(current_number > 0)
                number_of_states.push_back(current_number);
        }

        // Close the file.
        inputFile.close();
        std::cout << "The numbers are: ";
        boost::multiprecision::mpfr_float tot_coefs = 0;
        for (int count = 0; count < number_of_states.size(); count++){
            tot_coefs += number_of_states[count];
            //std::cout << number_of_states[count] << " ";
        }
        for (int count = 0; count < number_of_states.size(); count++){
            number_of_states[count] = number_of_states[count] / tot_coefs;
            //std::cout << number_of_states[count] << " ";
        }

        std::string res_filename = "integral_" + filename;
        std::ofstream res_file;
        res_file.open (res_filename);

        std::string hist_filename = "history_" + filename;
        std::ofstream hist_file;
        hist_file.open (hist_filename);

        std::string climbs_filename = "climbs_" + filename;
        std::ofstream climbs_file;
        climbs_file.open (climbs_filename);

        std::string descents_filename = "descents_" + filename;
        std::ofstream descents_file;
        descents_file.open (descents_filename);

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

            std::vector<boost::multiprecision::mpfr_float> g( snap.ds_snapshot.bin_properties.size());
            boost::multiprecision::mpfr_float error = 0;

            for(int i = 0; i < snap.ds_snapshot.bin_properties.size();i++){
                double bin_up = snap.ds_snapshot.bin_ranges[i].second;
                double bin_down = snap.ds_snapshot.bin_ranges[i].first;
                if(bin_down < 0) bin_down = 0;
                boost::multiprecision::mpfr_float proba = std::pow(bin_up,dimension/2.) - std::pow(bin_down,dimension/2.);
                boost::multiprecision::mpfr_float estimated = boost::multiprecision::exp(log_theta[i] - max) / tot;
                /*std::cout << "["<<bin_down<<","<<bin_up<<"]  "
                          << estimated
                          <<std::endl;*/

                g[i] = boost::multiprecision::exp(log_theta[i] - max) / tot;
                error += boost::multiprecision::abs(g[i] - number_of_states[i])/number_of_states[i];
                //std::cout << number_of_states[i].convert_to<double>() << " " ;
                //std::cout << estimated << " " << proba << std::endl;
                //error += boost::multiprecision::abs(estimated - proba)/proba;// + boost::multiprecision::abs(estimated - proba)/estimated;
            }


            error = error / snap.ds_snapshot.bin_properties.size();
            std::cout << "step " << snap.ds_snapshot.num_steps << " error " << error.convert_to<double>() << std::endl;
            res_file << snap.ds_snapshot.num_steps << " " << error << std::endl;


            hist_file << snap.ds_snapshot.num_steps << " ";
            for(int i = 0; i < snap.ds_snapshot.points_history.size();i++){
                hist_file << snap.ds_snapshot.points_history[i] << " ";
                //std::cout << snap.ds_snapshot.points_history[i] << " ";
            }
            hist_file << std::endl;

            //double e = error;//.convert_to<double>();
            //error_res.push_back({e,snap.ds_snapshot.num_steps});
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

        res_file.close();
        hist_file.close();
        climbs_file.close();
        descents_file.close();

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

    Gaussian_Simulation sim(params);
    sim.run(params.num_steps);

    //return -1;

}
