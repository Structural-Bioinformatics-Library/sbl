#include <iostream>
#include <random>
#include <vector>
#include <list>
#include <fstream>
#include <string>
#include <sstream>

#include <SBL/CSB/Wang_Landau.hpp>
#include <SBL/CSB/No_overstep_move_set.hpp>
#include <SBL/CSB/Gaussian_move_set.hpp>
#include <SBL/CSB/No_overstep_cone_move_set.hpp>
#include <SBL/CSB/Combined_move_set.hpp>

#include "boost/program_options.hpp"
#include <boost/format.hpp>
#include <boost/numeric/interval.hpp>



struct Parameters{
    uint64_t num_steps;
    double flat_hist;
    std::string output_prefix;

    std::string get_filename(){
        return "Ising_flat_hist_" + std::to_string(flat_hist)
                + ".txt";
    }
};


class Ising_Simulation{
public:

    Ising_Simulation(Parameters params_):
        params(params_)
    {}

    //! [Ising Physical System]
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
    //! [Ising Physical System]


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



    using Move_Set_Traits = Spin_Move_Set_Traits;

    using Physical_System = Spin_Physical_System<16>;

    using WL_Ising = T_Wang_Landau<Physical_System,Move_Set_Traits>;

    void run(uint64_t num_steps){


        WL_Ising::Parameters params_test_adaptative;
        WL_Ising::Physical_systems_parameters params_phy;
        WL_Ising::WL_DS_Parameters params_ds;
        WL_Ising::MS_controllers_parameters ms_controller_params; //nothing to set here
        WL_Ising::Move_Set_Parameters ms_params; //nothing to set here either


        params_ds.base_ds_params.gamma_0 = 0.1;
        params_ds.base_ds_params.learning_rate = -1;
        params_ds.base_ds_params.histo_check_frequency = 100;
        params_ds.base_ds_params.flat_histogram_threshold = params.flat_hist;
        params_ds.base_ds_params.density_updater_type = 2;
        params_ds.base_ds_params.accept_new_bins = true;
        params_ds.base_ds_params.energy_levels_continuous = false;
        params_ds.base_ds_params.new_bins_size = 0.1;


        params_test_adaptative.save_type = DoS_save_frequency_type::Log_scale;
        params_ds.base_ds_params.save_events = false;
        params_test_adaptative.save_rate = 1.01;
        params_test_adaptative.debug_display_rate = 1000000;

        params_test_adaptative.roll_back_check_frequency = 2000;
        WL_Ising WL_instance(params_test_adaptative,params_ds,params_phy,ms_controller_params,ms_params);
        WL_instance.run_WL(num_steps);



        //=====================================================================================================
        //save results + compute error
        //=====================================================================================================

        //first load actual ising coefs from file for L = 16
        std::vector<boost::multiprecision::mpfr_float> number_of_states;
        std::ifstream inputFile("isingcoeffs");
        boost::multiprecision::mpfr_float current_number = 0;
        while (inputFile >> current_number){
            if(current_number > 0)
                number_of_states.push_back(current_number);
        }
        inputFile.close();
        std::cout << "The numbers are: ";
        boost::multiprecision::mpfr_float tot_coefs = 0;
        for (int count = 0; count < number_of_states.size(); count++){
            tot_coefs += number_of_states[count];
        }
        for (int count = 0; count < number_of_states.size(); count++){
            number_of_states[count] = number_of_states[count] / tot_coefs;
        }

        std::string filename = params.get_filename();
        std::string res_filename = params.output_prefix + "error_" + filename;
        std::ofstream res_file;
        res_file.open (res_filename);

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

            std::vector<boost::multiprecision::mpfr_float> g( snap.ds_snapshot.bin_properties.size());
            boost::multiprecision::mpfr_float error = 0;

            for(int i = 0; i < snap.ds_snapshot.bin_properties.size();i++){
                double bin_up = snap.ds_snapshot.bin_ranges[i].second;
                double bin_down = snap.ds_snapshot.bin_ranges[i].first;
                if(bin_down < 0) bin_down = 0;

                g[i] = boost::multiprecision::exp(log_theta[i] - max) / tot;
                error += boost::multiprecision::abs(g[i] - number_of_states[i])/number_of_states[i];
            }


            error = error / snap.ds_snapshot.bin_properties.size();
            std::cout << "step " << snap.ds_snapshot.num_steps << " error " << error.convert_to<double>() << std::endl;
            res_file << snap.ds_snapshot.num_steps << " " << error << std::endl;


            /*hist_file << snap.ds_snapshot.num_steps << " ";
            for(int i = 0; i < snap.ds_snapshot.points_history.size();i++){
                hist_file << snap.ds_snapshot.points_history[i] << " ";
                //std::cout << snap.ds_snapshot.points_history[i] << " ";
            }
            hist_file << std::endl;*/
        }

        res_file.close();
        //hist_file.close();

        //last snapshot for climbs and stuff:
        auto last_snap = WL_instance.get_snapshots()[WL_instance.get_snapshots().size()-1];

        //utility class to serialze results
        WL_stats_serializer serializer;

        //save the final histogram
        std::string histogram_filename = params.output_prefix+"histogram_" + filename;
        serializer.save_histogram(histogram_filename,last_snap);

        //save the connetivity graph
        std::string connectivity_filename = params.output_prefix+"connectivity_" + filename;
        serializer.save_connectivity(connectivity_filename,last_snap);

        //save climbs and descents
        std::string climbs_filename = params.output_prefix+"climbs_" + filename;
        std::string descents_filename = params.output_prefix+"descents_" + filename;
        serializer.save_climbs(climbs_filename,last_snap);
        serializer.save_climbs(descents_filename,last_snap);


    }

    //double flat_hist;

    //std::string filename;
    Parameters params;
};



int main(int argc, char* argv[]){

    namespace po = boost::program_options;

    Parameters params;


    po::options_description desc("Allowed options");
    desc.add_options()
            ("help,h", "produce help message")
            ("num_steps,n", po::value<uint64_t>(&params.num_steps)->default_value(1000000),  "number of steps")
            ("flat_hist", po::value<double>(&params.flat_hist)->default_value(0.1), "flat histogram threshold")
            ("output_prefix", po::value<std::string>(&params.output_prefix)->default_value(""), "prefix to put in front of output files")
            ;

    po::variables_map vm;
    po::store(po::parse_command_line(argc, argv, desc), vm);
    po::notify(vm);

    if (vm.count("help")) {
        std::cout << desc << "\n";
        return 1;
    }

    Ising_Simulation sim(params);
    sim.run(params.num_steps);

    //return -1;

}
