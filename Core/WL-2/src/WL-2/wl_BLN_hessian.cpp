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
#include <SBL/CSB/Hessian_Move_Set.hpp>
//#include <SBL/CSB/surface_move_set.hpp>

#include "Force_field_coarse_gradient_BLN.hpp"
//#include "Force_field_coarse_BLN.hpp"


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



class Physical_System_BLN{
public:

    class Physical_Conformation{
    public:
        typedef std::vector<double> Data_Type;
        typedef double Float_Type;

    private:
        std::vector<double> data;
        std::vector<Molar_energy_gradient_quantity> grad;

    public:
        Unit_system_traits::Molar_energy_quantity energy;

    public:
        double get_energy() const {return energy.value();}
        std::vector<double>& get_data(){return data;}
        const std::vector<double>& get_data()const{return data;}

        std::vector<double>& get_grad(){return *((std::vector<double>*)&grad);} //niiiiiiiiiiicceeeeeeeeee TODO:fix this? Good luck! Not gonna do it  PS:screw the compiler
        const std::vector<double>& get_grad()const {return *((std::vector<double>*)&grad);}//suppppperrrrrrrr niiiiiiiiiceeeee TODO: fix this too? Not doing it either

        double* get_grad_as_C_array(){return (double*)grad.data();}

        void compute_energy(){

            //std::vector<Molar_energy_gradient_quantity> C;
            for(int i =0; i < grad.size();i++){
                get_grad()[i] = 0;
            }
            bg(data, C, grad);
            ag(data, C, grad);
            tg(data, C, grad);
            ljg(data, C, grad);
            //eg(data, C, grad);
            //energy = ecalc(data, C);
            Molar_energy b1 = calculator_bonded.get_bond_lengths_contribution(data, C);
            Molar_energy b2 = calculator_bonded.get_bond_angles_contribution(data, C);
            Molar_energy b3 = calculator_bonded.get_dihedral_angles_contribution(data, C);
            Molar_energy nb = calculator_non_bonded(data, C);
            energy = b1 + b2 + b3 + nb;
        }

    public:
        Bond_length_gradient_contribution bg;
        Bond_angle_gradient_contribution ag;
        Torsion_angle_gradient_contribution tg;
        Lennard_Jones_gradient_contribution ljg;
        Potential_energy_bonded calculator_bonded;
        Potential_energy_non_bonded calculator_non_bonded;
        //Electrostatic_gradient_contribution eg;
        Molecular_potential_energy ecalc;

        static Covalent_structure C;
    };

    typedef Hessian_Move_Set<Physical_Conformation> Move_Set;

    typedef typename Move_Set::Conformation Conformation;

    class Initial_Parameters{
    public:
        unsigned int dimension;
        double radius; //used for exploration maybe? TODO check this!
        double proba_exploration = 0.1;
        double proba_cone = 0.1;
        bool adaptative = false;
        Covalent_structure S;
        std::vector<double> initial_pos;
        std::vector<double> local_minimum;
        double local_minimum_energy;
        Eigen::MatrixXd Hessian;
        double max_energy = -99;
    };

public:

    Physical_System_BLN() = default;

    //Warning: this assume that move_set_internal_conf is initialized!
    Physical_System_BLN(Initial_Parameters parameters):
        move_set(&move_set_internal_conf,parameters.Hessian,parameters.local_minimum,parameters.local_minimum_energy,std::vector<int>{0,1,2,3,4,6})
    {
        move_set.set_dimension(parameters.dimension);
        move_set.set_proba_exploration(parameters.proba_exploration);
        move_set.set_adaptativity(parameters.adaptative);
        move_set.set_proba_cone(parameters.proba_cone);
        //get_starting_sample(&move_set_internal_conf);

        #pragma omp critical
        {
        Physical_Conformation::C = parameters.S;
        }
        initial_pos = parameters.initial_pos;
        dim = parameters.dimension;

        move_set.internal_conf->get_data().resize(initial_pos.size());
        move_set.internal_conf->get_grad().resize(initial_pos.size());

        max_e = parameters.max_energy;
    }

    bool check_boundary_condition_fast(const Conformation* const pt){
        return pt->get_energy() < max_e;
        /*double norm = 0;
        for(int i = 0; i < dim; i++){
            norm += (pt->get_data()[i] - initial_pos[i])*(pt->get_data()[i] - initial_pos[i]);
        }
        norm = sqrt(norm);
        return norm < 0.01;*/
    }

    //!
    //! \brief check_boundary_condition_slow we do nothing more than with fast as the boundary condition is trivial here
    //! \param pt
    //! \return
    //!
    bool check_boundary_condition_slow(const Conformation* const pt){
        return true;
    }

    void get_starting_sample(Conformation* conf){
        conf->get_data() = initial_pos;
        conf->get_grad().resize(initial_pos.size());
        conf->compute_energy();
    }

    Move_Set& get_move_set(){
        return move_set;
    }

    //used to restore intrnal states of move sets to get thparameters.radiuse same sequence of points generated
    void set_move_set(const Move_Set& move_set_){
        move_set = move_set_;
    }

    unsigned int get_dimension(){return dim;}

public:
    Conformation move_set_internal_conf;

    Move_Set move_set;
    std::vector<double> initial_pos;

    unsigned int dim;
    double max_e;
};

Covalent_structure Physical_System_BLN::Physical_Conformation::C;


class WL_DS_BLN : public T_WL_Data_Structure_Adaptative<Physical_System_BLN::Conformation,1>{
public:
    typedef T_WL_Data_Structure_Adaptative<Physical_System_BLN::Conformation,1> Base;

    typedef typename Base::DS_conformation DS_conformation;
    typedef typename Base::Bin_index Bin_index;

    typedef typename Base::Initial_Parameters Initial_Parameters;

    typedef typename Base::DS_snapshot DS_snapshot;
    typedef typename Base::Snapshot_ptr  Snapshot_ptr;

    WL_DS_BLN(){}

    WL_DS_BLN(Initial_Parameters parameters):
        Base(parameters)
    {
    }

    void update_histogram(const DS_conformation& newpt,const DS_conformation& oldpt,const bool& accepted,const bool& boundary_check){
        Base::update_histogram(newpt,oldpt,accepted,boundary_check);
        if(Base::Base::num_steps% 1000 == 0){
            pos_list.push_back(oldpt.pt->get_data());
        }
    }

public:

    std::vector<std::vector<double>> pos_list;


};


typedef T_Wang_Landau_2_Adaptative_Hess<Physical_System_BLN,1,WL_DS_BLN> WL_BLN;


Eigen::Matrix3d get_matrix(Eigen::Vector3d a,Eigen::Vector3d b){//const std::vector<OpenMM::Vec3>& pos){
    /*OpenMM::Vec3 a = pos[1] / norm(pos[1]);
     *	OpenMM::Vec3 b(1,0,0);*/

    Eigen::Vector3d v = a.cross(b);//crossProd(a,b);
    double s = v.norm();
    double c = a.dot(b);

    Eigen::Matrix3d vm;
    //vm.row(0) = {0,-v[2],v[1]};
    vm.row(0)[0] = 0;
    vm.row(0)[1] = -v[2];
    vm.row(0)[2] = v[1];
    //vm.row(1) = {v[2],0,-v[0]};
    vm.row(1)[0] = v[2];
    vm.row(1)[1] = 0;
    vm.row(1)[2] = -v[0];
    //vm.row(2) = {-v[1],v[0],0};
    vm.row(2)[0] = -v[1];
    vm.row(2)[1] = v[0];
    vm.row(2)[2] = 0;

    Eigen::Matrix3d vm2 = vm*vm;

    Eigen::Matrix3d Id = Eigen::Matrix3d::Identity();

    Eigen::Matrix3d R = Id;
    R = R + vm;
    R = R + vm2*(1./(1.+c));

    return R;
}

//gives a conformation a fixed rotation and translation
void align_conformation(std::vector<double>& vec){

    //first translate BLN so that the first bead is in 0
    std::array<double,3> x0 = {vec[0],vec[1],vec[2]};
    for(int i = 0; i < vec.size()/3; i++){
        for(int j = 0; j < 3; j++)
            vec[3*i + j] -= x0[j];
    }

    //then rotate BLN such that the 2nd bead is in the z axis
    Eigen::Vector3d vec1;
    vec1 << vec[3] , vec[3 +1] , vec[3 +2];
    Eigen::Vector3d zAxis;
    zAxis << 0 , 0 , 1;
    Eigen::Matrix3d matA = get_matrix(vec1/vec1.norm(),zAxis);
    for(int i = 0; i < vec.size()/3;i++){
        Eigen::Vector3d veci;
        veci << vec[3*i] , vec[3*i +1] , vec[3*i +2];
        Eigen::Vector3d v = matA * veci;
        vec[3*i] = v[0];
        vec[3*i+1] = v[1];
        vec[3*i+2] = v[2];
    }


    Eigen::Vector3d dirA;
    dirA << vec[3*2] , vec[3*2 +1] , vec[3*2 +2];
    //OpenMM::Vec3 dirA = posA[2];
    //dirA[0] = 0;
    dirA[2] = 0;
    dirA = dirA / dirA.norm();

    Eigen::Vector3d yAxis;
    yAxis << 0 , 1 , 0;
    matA = get_matrix(dirA,yAxis);

    for(int i = 1; i < vec.size()/3;i++){
        Eigen::Vector3d veci;
        veci << vec[3*i] , vec[3*i +1] , vec[3*i +2];
        Eigen::Vector3d v = matA * veci;
        vec[3*i] = v[0];
        vec[3*i+1] = v[1];
        vec[3*i+2] = v[2];
    }
}


int main(int argc, char* argv[]){

    namespace po = boost::program_options;

    uint64_t num_steps;
    double max_energy;
    std::string initial_conf_fn;
    std::string forcefield_fn;
    std::string local_minimum_fn;
    double bin_size;
    int num_repeats;

    po::options_description desc("Allowed options");
    desc.add_options()
            ("help,h", "produce help message")
            ("num_steps,n", po::value<uint64_t>(&num_steps)->default_value(100000000),  "number of steps")
            ("max_energy", po::value<double>(&max_energy)->default_value(20), "maximum energy the algorithm is allowded to visit")
            ("initial_conformation,c", po::value<std::string>(&initial_conf_fn)->default_value(""), "filename of the starting conformation")
            ("local_minimum", po::value<std::string>(&local_minimum_fn)->default_value(""), "filename of the local_minimum")
            ("force_field,f", po::value<std::string>(&forcefield_fn)->default_value(""), "filename of the forcefield")
            ("bin_size,b", po::value<double>(&bin_size)->default_value(1), "default bin size")
            ("num_repeats,r", po::value<int>(&num_repeats)->default_value(1), "num_repeats")
            ;

    po::variables_map vm;
    po::store(po::parse_command_line(argc, argv, desc), vm);
    po::notify(vm);

    if (vm.count("help")) {
        std::cout << desc << "\n";
        return 1;
    }

    //Loads a a conformation file.
    Conformations_loader conformation_loader;
    conformation_loader.add_input_points_file_name(initial_conf_fn);
    conformation_loader.add_input_points_file_name(local_minimum_fn);
    conformation_loader.load(true, std::cout);


    std::vector<double> local_minimum = conformation_loader.get_geometric_model_ensemble(1)[0];
    std::vector<double> initial_conformation = conformation_loader.get_geometric_model_ensemble(0)[0];

    align_conformation(local_minimum);
    align_conformation(initial_conformation);

    //Creates the linear covalent structure from knowledge of it.
    Covalent_structure_base S_slow;
    Covalent_structure_builder()(S_slow);

    //Loads BLN parameters.
    Potential_energy_parameters_loader parameters;
    parameters.set_file_name(forcefield_fn);
    parameters.set_is_degree(false);
    parameters.set_is_nanometer(false);
    parameters.set_is_kilojoule(false);
    parameters.load(true);
    // Non_bonded_visitor::Is_under_threshold::ignore_angle_bonds(true);

    //int num_p = 30;
    //if(argc > 3)
    //num_p = atoi(argv[3]);

    Covalent_structure S;
    Build_structure_parameters()(S_slow, S);

    /*Bond_length_gradient_contribution bg;
    Bond_angle_gradient_contribution ag;
    Torsion_angle_gradient_contribution tg;
    Lennard_Jones_gradient_contribution ljg;*/


    #pragma omp parallel for
    for(int r = 0; r < num_repeats; r++){

        WL_BLN::Initial_Parameters params_test_adaptative;
        WL_BLN::Physical_systems_initial_parameters params_phy;
        WL_BLN::WL_DS_Initial_Parameters params_ds;

        params_phy[0].radius = 0.1;
        params_phy[0].dimension = conformation_loader.get_geometric_model_ensemble()[0].size();
        params_phy[0].proba_exploration = 0.1;
        params_phy[0].adaptative = false;
        params_phy[0].proba_cone = 0.3;
        params_phy[0].S = S;
        //params_phy[0].initial_pos = min_pos;//conformation_loader.get_geometric_model_ensemble()[0];
        params_phy[0].initial_pos = conformation_loader.get_geometric_model_ensemble()[0];
        params_phy[0].max_energy = max_energy;

        params_ds.base_ds_params.gamma_0 = 1;
        params_ds.base_ds_params.learning_rate = -1;
        params_ds.base_ds_params.histo_check_frequency = 1000;
        params_ds.base_ds_params.flat_histogram_threshold = 0.1;
        params_ds.base_ds_params.density_updater_type = 2;
        params_ds.base_ds_params.accept_new_bins = true;
        params_ds.base_ds_params.energy_levels_continuous = true;
        params_ds.base_ds_params.new_bins_size = bin_size;


        params_test_adaptative.use_cone = true;

        params_test_adaptative.allow_splitting = true;
        params_test_adaptative.bin_splits_stopping_time = 2;
        params_test_adaptative.bin_split_check_frequency = 1000;//10000;
        params_test_adaptative.start_radius = 0.05;

        params_test_adaptative.save_type = DoS_save_frequency_type::Normal_scale;
        params_ds.base_ds_params.save_events = false;
        params_test_adaptative.save_frequency = 100000;
        params_test_adaptative.debug_display_rate = 10000;

        params_test_adaptative.roll_back_check_frequency = 2000000;
        //params_test.WL_DS_params
        WL_BLN WL_test_BLN(params_test_adaptative,params_phy,params_ds);
        WL_test_BLN.run_WL(num_steps);


        std::string filename1 = "BLN_cv_" + std::to_string(r) + ".txt";
        std::ofstream myfile1;
        myfile1.open (filename1);

        //compute integral
        for (auto &snap : WL_test_BLN.get_snapshots()){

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

                double E = (bin_up + bin_down)/2;
                double T = 0.5;

                double val = std::exp(-E/T);
                integral_res += val * estimated.convert_to<double>();
            }
            //results_cv.push_back({snap.ds_snapshot.num_steps,integral_res.convert_to<double>()});
            myfile1 << snap.ds_snapshot.num_steps << " " << integral_res.convert_to<double>() << std::endl;
        }
        myfile1.close();


        auto snap = WL_test_BLN.get_snapshots().back();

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

        std::string filename2 = "BLN_distribution_" + std::to_string(r) + ".txt";
        std::ofstream myfile2;
        myfile2.open (filename2);

        for(int i = 0; i < snap.ds_snapshot.bin_properties.size();i++){
            double bin_up = snap.ds_snapshot.bin_ranges[i].second;
            double bin_down = snap.ds_snapshot.bin_ranges[i].first;
            boost::multiprecision::mpfr_float estimated = boost::multiprecision::exp(log_theta[i] - max) / tot;
            myfile2 << bin_down << " " << bin_up << " " << estimated << std::endl;
        }

        myfile2.close();

        std::string filename4 = "wl_conf_history_BLN_" + std::to_string(r) + ".txt";
        std::ofstream myfile4;
        myfile4.open (filename4);

        std::vector<std::vector<double>> pos_list = WL_test_BLN.get_data_structure().pos_list;
        for(auto& pos : pos_list){
            myfile4 << pos.size() << std::endl;
            for(int i = 0; i < pos.size(); i++){
                myfile4 << pos[i] << " ";
            }
            myfile4 << std::endl;
        }
        myfile4.close();
    }

    return 1;

}
