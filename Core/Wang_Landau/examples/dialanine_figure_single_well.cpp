
#include <iostream>
#include <random>
#include <vector>
#include <list>
#include <chrono>
#include <fstream>
#include <string>
#include <sstream>



#include "amber_physical_system.h"

//#include <SBL/CSB/Gradient_Move_Set.hpp>
//#include <SBL/CSB/Darting_Move_Set2.hpp>
//#include <SBL/CSB/Composition_Move_Set.hpp>

//#include <SBL/CSB/No_overstep_cone_move_set.hpp>
//#include <SBL/CSB/Combined_move_set.hpp>
#include <SBL/CSB/WL_simulation.hpp>

#include "Force_field_atomic_amber_gradient.hpp"
//#include "Force_field_atomic_amber_hess.hpp"

//#include "2Dexample.h"

//#include "WL_density_of_states_updater.hpp"

#include <SBL/CSB/Wang_Landau.hpp>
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

#include <SBL/CSB/Molecular_primitive_internal_coordinates.hpp>

#include <SBL/CSB/Molecular_covalent_structure_constraints_for_proteins.hpp>

#include <SBL/CSB/Real_value_function_minimizer_LBFGS.hpp>


using namespace SBL::GT;



class Amber_WL_Simulation: public T_WL_Simulation_Combined<Physical_System_Amber>{
public:

    class Amber_Simulation_Parameters{
    public:
        //std::string config_file = "diala_single_well_config.txt";
        //std::string darting_file;
        std::string constraints_file;
        //std::string min_file;
        std::string energy_levels_file;
        double max_energy;

        SBL::Covalent_structure S;
        std::vector<double> initial_pos; // OLD: taken as min_pos

        void add_program_options(boost::program_options::options_description& desc){

            namespace po = boost::program_options;

            desc.add_options()
                    //("starting_pt_file", po::value<std::string>(&min_file)->default_value("diala_wl_starting_pt"), "file with starting point coordinates")
                    ("constraints_file", po::value<std::string>(&constraints_file)->default_value("constraints.txt"), "constraints file")
                    //("darting_file", po::value<std::string>(&darting_file)->default_value("darting_diala.txt"), "darting file")
                    ("energy_levels_file", po::value<std::string>(&energy_levels_file)->default_value(""), "file containing energy starting energy levels list. Can be empty")
                    ("max_energy", po::value<double>(&max_energy)->default_value(10), "max energy sampled")
                    ;
        }

    };


    Amber_WL_Simulation(Amber_Simulation_Parameters amber_params_,WL_Simulation_Parameters wl_params):
        T_WL_Simulation_Combined<Physical_System_Amber>(wl_params),Base(wl_params),amber_params(amber_params_)
    {

    }

    virtual typename WL::WL_DS_Parameters set_WL_DS_parameters(){

        typename WL::WL_DS_Parameters params_ds = Base::set_WL_DS_parameters();

        //load bin list from file if file was given
        std::list<Bin_energy_range> bins_list;
        if(!amber_params.energy_levels_file.empty()){
            std::cout << "loading energy levels list...";
            std::ifstream eFile;
            eFile.open(amber_params.energy_levels_file);
            double current_elevel = 0;
            double previous_elevel = 0;
            bool first = true;
            while(eFile >> current_elevel){
                if(!first){
                    bins_list.push_back({previous_elevel,current_elevel});
                }
                else first = false;
                previous_elevel = current_elevel;
            }
        }
        params_ds.base_ds_params.initial_bins = bins_list;

        return params_ds;
    }

    virtual typename WL::Physical_systems_parameters set_physical_system_parameters(){

        typename WL::Physical_systems_parameters params_phy;

        //here we remove translation and rotations
        std::vector<int> coords_to_remove = Base::params.coords_to_remove;//{0,1,2,3,4,6};

        //params_phy[0].dimension = conformation_loader.get_geometric_model_ensemble()[0].size();
        params_phy[0].coords_to_remove = coords_to_remove;
        //params_phy[0].local_min = darting_pos;

        params_phy[0].S = amber_params.S;
        params_phy[0].initial_pos = amber_params.initial_pos;//conformation_loader.get_geometric_model_ensemble()[0];
        //params_phy[0].initial_pos = conformation_loader.get_geometric_model_ensemble()[0];

        params_phy[0].emin = -100;
        params_phy[0].emax = amber_params.max_energy;
        params_phy[0].constraints_file = amber_params.constraints_file;

        return params_phy;
    }

    virtual typename WL::Parameters set_WL_general_parameters(){

        typename WL::Parameters params_WL;

        params_WL.save_type = DoS_save_frequency_type::Log_scale;
        params_WL.save_rate = 1.005;
        params_WL.debug_display_rate = 10000;
        params_WL.roll_back_check_frequency = 100;

        return params_WL;
    }

    Amber_Simulation_Parameters amber_params;
};




int main(int argc, char* argv[]){

    namespace po = boost::program_options;

    std::string config_file = "diala_single_well_config.txt";
    std::string darting_file;
    std::string min_file;

    po::options_description desc("Allowed options");
    desc.add_options()
            ("starting_pt_file", po::value<std::string>(&min_file)->default_value("diala_wl_starting_pt"), "file with starting point coordinates")
            ;
    /*desc.add_options()
            ("help,h", "produce help message")
            ("num_steps,n", po::value<uint64_t>(&num_steps)->default_value(1000000),  "number of steps")
            ("bin_size,b", po::value<double>(&bin_size)->default_value(0.5), "default bin size")
            ("allow_splitting", po::value<int>(&allow_splitting)->default_value(0), "0 if bin splitting is not allowded, 1 if allowded")
            ("max_energy", po::value<double>(&max_energy)->default_value(10), "max energy sampled")
            ("starting_pt_file", po::value<std::string>(&min_file)->default_value("diala_wl_starting_pt"), "file with starting point coordinates")
            ("constraints_file", po::value<std::string>(&constraints_file)->default_value("constraints.txt"), "constraints file")
            ("darting_file", po::value<std::string>(&darting_file)->default_value("darting_diala.txt"), "darting file")
            ("min_eigenvalue", po::value<double>(&min_eigenvalue)->default_value(10), "minumum eigenvalue for darting")
            ("energy_levels_file", po::value<std::string>(&energy_levels_file)->default_value(""), "file containing energy starting energy levels list. Can be empty")
            ("darting_threshold", po::value<double>(&darting_threshold)->default_value(1), "threshold under which darting takes place")
            ("gaussian_exploration_probability", po::value<double>(&gaussian_exploration_probability)->default_value(0.01), "probability of using a gaussian move")
            ("gaussian_exploration_sigma", po::value<double>(&gaussian_exploration_sigma)->default_value(0.01), "sigma for gaussian moves")
            ("cone_probability", po::value<double>(&proba_cone)->default_value(0.3), "probability of using the cone")
            ("flat_hist_threshold", po::value<double>(&flat_hist_threshold)->default_value(0.1), "threshold for flat histogram criterion.")
            ("use_cone", po::value<int>(&use_cone)->default_value(1), "use cone")
            ("output_names", po::value<std::string>(&output_names)->default_value(""), "prefix to put in front of output files")
            ("flat_hist_freq", po::value<int>(&flat_hist_freq)->default_value(100000), "frequency at which flat histogram criterion is checked")
            ("gamma0", po::value<double>(&gamma0)->default_value(1.), "gamma 0")
            ;*/


    Amber_WL_Simulation::Amber_Simulation_Parameters amber_params;
    WL_Simulation_Parameters wl_simulation_params;
    wl_simulation_params.coords_to_remove = {0,1,2,3,4,6}; //removing translation and rotations

    amber_params.add_program_options(desc);
    wl_simulation_params.add_program_options(desc);

    po::variables_map vm;
    po::store(po::parse_command_line(argc, argv, desc), vm);

    std::ifstream c_file;
    c_file.open(config_file.c_str());
    po::store(po::parse_config_file(c_file, desc), vm);
    po::notify(vm);


    if (vm.count("help")) {
        std::cout << desc << "\n";
        return 1;
    }


    /*std::list<Bin_energy_range> bins_list;
    if(!energy_levels_file.empty()){
        std::cout << "loading energy levels list...";
        std::ifstream eFile;
        eFile.open(energy_levels_file);
        double current_elevel = 0;
        double previous_elevel = 0;
        bool first = true;
        while(eFile >> current_elevel){
            if(!first){
                bins_list.push_back({previous_elevel,current_elevel});
            }
            else first = false;
            previous_elevel = current_elevel;
        }
    }*/


    std::string structure_file = "diala_good.pdb";
    std::string pdb_file = "pdb.txt";
    std::string force_field_file = "amber-ff14sb.xml";


    //! [Creating the covalent structure]
    SBL::Covalent_structure_loader structure_loader;
    structure_loader.add_input_file_name(structure_file);
    structure_loader.set_coarse_level(0);
    structure_loader.load(false, std::cout);
    //! [Creating the covalent structure]


    //! [Loading conformations]
    SBL::Conformations_loader conformation_loader;
    conformation_loader.set_loaded_hydrogen(true);
    //conformation_loader.add_input_points_file_name("ala5_mini.txt");
    conformation_loader.add_input_pdb_file_name(pdb_file);
    conformation_loader.load(false, std::cout);


    std::vector<double> min_pos;
    std::ifstream inFile;
    inFile.open(min_file);
    int size;
    inFile >> size;
    min_pos.resize(size);
    std::string unit;
    for(int i =0; i < size; i++){
        inFile >> min_pos[i];// >> unit;
        //std::cout << min_pos[i] << unit;
    }
    //convert everything from nm to angstroms. This should be done with the unit module in theory.
    /*if(unit == "nm"){
        for(int i =0; i < size; i++){
            min_pos[i] *= 10;
            std::cout << min_pos[i] << " " << conformation_loader.get_geometric_model_ensemble()[0][i] << std::endl;
        }
    }*/

    Helper_Functions_Amber::align_conformation(min_pos);

    std::vector<std::vector<double>> darting_pos;
    std::ifstream dartFile;
    dartFile.open(darting_file);

    while(dartFile >> size){
        std::vector<double> dpos;
        dpos.resize(size);
        std::string unit;
        for(int i =0; i < size; i++){
            dartFile >> dpos[i];// >> unit;
            //std::cout << min_pos[i] << unit;
        }


        Helper_Functions_Amber::align_conformation(dpos);
        darting_pos.push_back(dpos);
    }
    dartFile.close();

    //! [Loading conformations]

    //! [Loading force field parameters]
    SBL::Potential_energy_parameters_loader parameters_loader;
    parameters_loader.set_file_name(force_field_file);
    parameters_loader.set_is_nanometer(true);//Amber metric scale in nanometer
    parameters_loader.set_is_degree(false);//Amber angles in radian
    parameters_loader.set_is_kilojoule(true);//Amber constants are for joule, not calories
    parameters_loader.set_is_coulomb(true);
    parameters_loader.set_ignore_1_3_interactions(true);
    parameters_loader.load(true);

    SBL::Covalent_structure S;
    SBL::Build_structure_parameters()(structure_loader.get_molecular_covalent_structures()[0][0], S);

    amber_params.S = S;

    //computing hessian at local minimum
    /*auto hess_ = Hessian_Calculator_Amber(min_pos,S);
    Eigen::MatrixXd Hessian(min_pos.size(),min_pos.size());
    for(int i = 0; i < min_pos.size(); i++){
        for(int j = 0; j < min_pos.size(); j++){
            Hessian(i,j) = hess_.at(i,j);
        }
    }

    SBL::Molecular_potential_energy ecalc;
    double min_energy = Unit_system_traits::value(ecalc(min_pos,S));

    //adjusting min_pos with hessian and gradient
    Energy_Calculator_Amber gcalc;
    SBL::Unit_system_traits::Molar_energy_quantity e_min;
    std::vector<SBL::Molar_energy_gradient_quantity> g_min(min_pos.size());
    Eigen::VectorXd grad(min_pos.size());
    for(int i = 0; i < min_pos.size();i++){
        grad[i] = Unit_system_traits::value(g_min[i]);
    }
    gcalc.compute_energy(min_pos, g_min,e_min,S);
    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es;
    es.compute(Hessian);
    Eigen::VectorXd h(min_pos.size());
    for(int i = 0; i < h.size();i++)
        h[i] = 0;

    for(int i = 0; i < es.eigenvalues().size();i++){
        double dotg = grad.dot(es.eigenvectors().col(i));
        double lambda = es.eigenvalues()[i];

        if(lambda > 0.01){
            //e(min+hi) = e_min + dotg*hi + lambda/2 * hi^2
            //dotg = -lambda* hi
            //hi = -dotg/lambda
            double hi = -dotg/lambda;
            h = h + hi * es.eigenvectors().col(i);
        }
    }
    for(int i = 0; i < min_pos.size();i++){
        min_pos[i] += h[i];
    }*/
    Helper_Functions_Amber::align_conformation(min_pos);

    amber_params.initial_pos = min_pos;

    Amber_WL_Simulation sim(amber_params,wl_simulation_params);
    //sim.run(100000000);
    sim.run(wl_simulation_params.num_steps);


    //=======================================================================================================================================
    //========================================================================================================================================
    //=====================================  set simulation parameters  =====================================================================
    //========================================================================================================================================

    /*WL_Amber::Parameters params_test_adaptative;
    WL_Amber::Physical_systems_parameters params_phy;
    WL_Amber::WL_DS_Parameters params_ds;
    WL_Amber::MS_controllers_parameters params_controller;
    WL_Amber::Move_Set_Parameters params_ms;

    std::vector<int> coords_to_remove = {0,1,2,3,4,6};

    std::get<0>(params_ms[0].params).coords_to_remove = coords_to_remove;
    std::get<1>(params_ms[0].params).minimas = darting_pos;
    std::get<1>(params_ms[0].params).coord_to_remove = coords_to_remove;
    std::get<1>(params_ms[0].params).threshold = darting_threshold;
    std::get<1>(params_ms[0].params).min_eigenvalue = min_eigenvalue;

    params_phy[0].dimension = conformation_loader.get_geometric_model_ensemble()[0].size();
    params_phy[0].coords_to_remove = coords_to_remove;
    params_phy[0].local_mins = darting_pos;

    params_phy[0].S = S;
    params_phy[0].initial_pos = min_pos;//conformation_loader.get_geometric_model_ensemble()[0];
    //params_phy[0].initial_pos = conformation_loader.get_geometric_model_ensemble()[0];

    params_phy[0].emin = -100;
    params_phy[0].emax = max_energy;
    params_phy[0].constraints_file = constraints_file;*/

    /*params_phy[0].local_minimum = min_pos;
    params_phy[0].Hessian = Hessian;
    params_phy[0].local_minimum_energy = min_energy;*/

    /*params_ds.base_ds_params.gamma_0 = gamma0;
    params_ds.base_ds_params.learning_rate = -1;
    params_ds.base_ds_params.histo_check_frequency = flat_hist_freq;
    params_ds.base_ds_params.flat_histogram_threshold = flat_hist_threshold;
    params_ds.base_ds_params.density_updater_type = 2;
    params_ds.base_ds_params.accept_new_bins = true;
    params_ds.base_ds_params.energy_levels_continuous = true;
    params_ds.base_ds_params.new_bins_size = bin_size;
    params_ds.base_ds_params.initial_bins = bins_list;
    //params_ds.base_ds_params.one_over_t_algo = WL_Amber::WL_DS_Parameters::One_Over_t_Policy::One_Over_t_Deterministic;


    std::get<0>(params_controller[0].params).use_cone = use_cone;

    std::get<0>(params_controller[0].params).allow_splitting = allow_splitting;
    std::get<0>(params_controller[0].params).update_stopping_time = 7;
    std::get<0>(params_controller[0].params).update_parameters_frequency = 10000;//10000;
    std::get<0>(params_controller[0].params).reduced_dimension = conformation_loader.get_geometric_model_ensemble()[0].size() - coords_to_remove.size();

    std::get<0>(params_controller[0].params).proba_exploration = gaussian_exploration_probability;
    std::get<0>(params_controller[0].params).adaptative = false;
    std::get<0>(params_controller[0].params).proba_cone = proba_cone;
    std::get<0>(params_controller[0].params).radius = gaussian_exploration_sigma;

    params_test_adaptative.save_type = DoS_save_frequency_type::Log_scale;
    params_ds.base_ds_params.save_events = false;
    params_test_adaptative.save_rate = 1.005;
    params_test_adaptative.debug_display_rate = 10000;

    params_test_adaptative.roll_back_check_frequency = 100;
    //params_test.WL_DS_params
    //WL_Amber WL_test_amber(params_test_adaptative,params_phy,params_ds);
    //WL_test_amber.run_WL(100000000);




    //=======================================================================================================================================
    //========================================================================================================================================
    //=====================================  start simulation  ==============================================================================
    //========================================================================================================================================
    double T = 300; //room temperature

    WL_Amber WL_test_amber(params_test_adaptative,params_ds,params_phy,params_controller,params_ms);
    WL_test_amber.run_WL(num_steps);*/

    //std::vector<Dihedrals> angles = WL_test_amber.get_data_structure().angles_list;
    //std::vector<std::vector<double>> pos = WL_test_amber.get_data_structure().pos_list;

    //TODO: restore saved results
    /*std::vector<std::pair<uint64_t,double>> results_cv;
    std::vector<std::tuple<double,double,double>> results_distribution;
    std::vector<std::vector<double>> pos_list = WL_test_amber.get_data_structure().pos_list;

    //compute integral
    for (auto &snap : WL_test_amber.get_snapshots()){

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

            //integral_res += estimated.convert_to<double>() * snap.ds_snapshot.bin_properties[i].energy_average;//(bin_up + bin_down)/2;
            //std::cout << snap.ds_snapshot.bin_properties[i].energy_average << "    " << (bin_up + bin_down)/2 << std::endl;
            //integral_res += estimated * bin_up;

            //double E = (bin_up + bin_down)/2 * 6.9477 * std::pow(10,-21);
            //double Kb = 1.38064852 * std::pow(10,-23);
            //we simplify the std::pow
            double E = (bin_up + bin_down)/2 * 6.9477;
            double Kb = 1.38064852 / 100.;

            double val = std::exp(-E/(Kb*T));
            //std::cout << val << " " << E << " " << Kb << " " << estimated.convert_to<double>() << std::endl;
            integral_res += val * estimated.convert_to<double>();
            //std::cout << integral_res << std::endl;
        }
        //std::cout << "====" << std::endl;
        results_cv.push_back({snap.ds_snapshot.num_steps,integral_res.convert_to<double>()});
    }

    auto snap = WL_test_amber.get_snapshots().back();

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
        results_distribution.push_back({bin_down,bin_up,estimated.convert_to<double>()});
        //std::cout << (bin_up + bin_down)/2 << " " << proba << std::endl;
    }


    std::string filename = output_names + std::string("diala_res.txt");
    std::ofstream myfile;
    myfile.open (filename);

    for(int i = 0; i < results_cv.size(); i++){
        myfile << results_cv[i].first << " " <<results_cv[i].second << std::endl;
    }

    myfile.close();

    std::string filename2 = output_names + "diala_distribution" + ".txt";
    std::ofstream myfile2;
    myfile2.open (filename2);

    //only save the first distribution
    for(int j = 0; j < results_distribution.size() ; j++){
        myfile2 << std::get<0>(results_distribution[j]) << " " << std::get<1>(results_distribution[j]) << " " << std::get<2>(results_distribution[j]) << std::endl;
    }

    myfile2.close();

    std::string filename_connectivity = output_names + "diala_connectivity.txt";
    WL_Stats_Serializer WLSS;
    WLSS.save_connectivity(filename_connectivity,snap);

    std::string filename4 = output_names + "wl_conf_history.txt";
    std::ofstream myfile4;
    myfile4.open (filename4);

    //std::vector<std::vector<double>> pos_list = std::get<2>(results[0]);
    for(auto& pos : pos_list){
        myfile4 << pos.size() << std::endl;
        for(int i = 0; i < pos.size(); i++){
            myfile4 << pos[i] << " ";
        }
        myfile4 << std::endl;
    }
    myfile4.close();*/
    /*for(int i =0; i < results[0].size(); i++){
        std::cout << results[0][i].first << ": " << results[0][i].second << std::endl;
    }*/

    return 1;

}
