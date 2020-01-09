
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

#include "Force_field_atomic_amber_gradient.hpp"

#include "2Dexample.h"

//#include "WL_density_of_states_updater.hpp"

#include <SBL/CSB/WL_v2.hpp>
#include <SBL/CSB/WL_XML_Serializer.hpp>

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




class Energy_Calculator_Amber{
public:
    static void compute_energy(const std::vector<double>& pt, std::vector<SBL::Molar_energy_gradient_quantity>& grad, SBL::Unit_system_traits::Molar_energy_quantity & energy){

        static SBL::Bond_length_gradient_contribution bg;
        static SBL::Bond_angle_gradient_contribution ag;
        static SBL::Torsion_angle_gradient_contribution tg;
        static SBL::Lennard_Jones_gradient_contribution ljg;
        static SBL::Electrostatic_gradient_contribution eg;
        static SBL::Molecular_potential_energy ecalc;

        static SBL::Covalent_structure C;


        //std::vector<Molar_energy_gradient_quantity> C;
        bg(pt, C, grad);
        ag(pt, C, grad);
        tg(pt, C, grad);
        ljg(pt, C, grad);
        eg(pt, C, grad);
        //out << C.size();
        energy = ecalc(pt, C);

    }
};

class Physical_System_Amber{
public:

    class Physical_Conformation{
    public:
        typedef std::vector<double> Data_Type;
        typedef double Float_Type;

    private:
        std::vector<double> data;
        std::vector<SBL::Molar_energy_gradient_quantity> grad;

    public:
        SBL::Unit_system_traits::Molar_energy_quantity energy;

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
            eg(data, C, grad);
            energy = ecalc(data, C);
        }

    public:
        SBL::Bond_length_gradient_contribution bg;
        SBL::Bond_angle_gradient_contribution ag;
        SBL::Torsion_angle_gradient_contribution tg;
        SBL::Lennard_Jones_gradient_contribution ljg;
        SBL::Electrostatic_gradient_contribution eg;
        SBL::Molecular_potential_energy ecalc;

        static SBL::Covalent_structure C;
    };

    typedef Adaptative_Move_Set<Physical_Conformation> Move_Set;

    typedef typename Move_Set::Conformation Conformation;

    class Initial_Parameters{
    public:
        unsigned int dimension;
        double radius; //used for exploration maybe? TODO check this!
        double proba_exploration = 0.1;
        double proba_cone = 0.1;
        bool adaptative = false;
        SBL::Covalent_structure S;
        std::vector<double> initial_pos;
    };

public:

    Physical_System_Amber() = default;

    //Warning: this assume that move_set_internal_conf is initialized!
    Physical_System_Amber(Initial_Parameters parameters):
        move_set(&move_set_internal_conf)
    {
        move_set.set_dimension(parameters.dimension);
        move_set.set_proba_exploration(parameters.proba_exploration);
        move_set.set_adaptativity(parameters.adaptative);
        move_set.set_proba_cone(parameters.proba_cone);
        //get_starting_sample(&move_set_internal_conf);

        Physical_Conformation::C = parameters.S;
        initial_pos = parameters.initial_pos;
        dim = parameters.dimension;

        move_set.internal_conf->get_data().resize(initial_pos.size());
        move_set.internal_conf->get_grad().resize(initial_pos.size());
    }

    bool check_boundary_condition_fast(const Conformation* const pt){
        return (pt->get_energy() < -90)&&(pt->get_energy() > -102.885);
        double norm = 0;
        for(int i = 0; i < dim; i++){
            norm += (pt->get_data()[i] - initial_pos[i])*(pt->get_data()[i] - initial_pos[i]);
        }
        norm = sqrt(norm);
        return norm < 0.01;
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
};

SBL::Covalent_structure Physical_System_Amber::Physical_Conformation::C;

typedef T_Wang_Landau_2_Adaptative_Hess<Physical_System_Amber> WL_Amber;



int main(int argc, char* argv[]){

    if(argc < 4)
      return -1;

    //! [Creating the covalent structure]
    SBL::Covalent_structure_loader structure_loader;
    structure_loader.add_input_file_name(argv[1]);
    structure_loader.set_coarse_level(0);
    structure_loader.load(false, std::cout);
    //! [Creating the covalent structure]


    //! [Loading conformations]
    SBL::Conformations_loader conformation_loader;
    conformation_loader.set_loaded_hydrogen(true);
    //conformation_loader.add_input_points_file_name("ala5_mini.txt");
    conformation_loader.add_input_pdb_file_name(argv[2]);
    conformation_loader.load(false, std::cout);
    std::vector<double> min_pos;
    std::ifstream inFile;
    inFile.open("ala5_mini.txt");
    int size;
    inFile >> size;
    min_pos.resize(size);
    for(int i =0; i < size; i++){
        inFile >> min_pos[i];
    }

    //! [Loading conformations]

    //! [Loading force field parameters]
    SBL::Potential_energy_parameters_loader parameters_loader;
    parameters_loader.set_file_name(argv[3]);
    parameters_loader.set_is_nanometer(true);//Amber metric scale in nanometer
    parameters_loader.set_is_degree(false);//Amber angles in radian
    parameters_loader.set_is_kilojoule(true);//Amber constants are for joule, not calories
    parameters_loader.set_is_coulomb(true);
    parameters_loader.set_ignore_1_3_interactions(true);
    parameters_loader.load(true);

    if(argc > 4)
      SBL::Non_bonded_visitor::set_threshold(atof(argv[4]));

    SBL::Covalent_structure S;
    SBL::Build_structure_parameters()(structure_loader.get_covalent_structure(0), S);



    WL_Amber::Initial_Parameters params_test_adaptative;
    WL_Amber::Physical_systems_initial_parameters params_phy;
    WL_Amber::WL_DS_Initial_Parameters params_ds;

    params_phy[0].radius = 0.1;
    params_phy[0].dimension = conformation_loader.get_geometric_model_ensemble()[0].size();
    params_phy[0].proba_exploration = 0.1;
    params_phy[0].adaptative = false;
    params_phy[0].proba_cone = 0.3;
    params_phy[0].S = S;
    params_phy[0].initial_pos = min_pos;//conformation_loader.get_geometric_model_ensemble()[0];
    //params_phy[0].initial_pos = conformation_loader.get_geometric_model_ensemble()[0];

    params_ds.base_ds_params.gamma_0 = 1;
    params_ds.base_ds_params.learning_rate = -1;
    params_ds.base_ds_params.histo_check_frequency = 1000;
    params_ds.base_ds_params.flat_histogram_threshold = 0.1;
    params_ds.base_ds_params.density_updater_type = 2;
    params_ds.base_ds_params.accept_new_bins = true;
    params_ds.base_ds_params.energy_levels_continuous = true;
    params_ds.base_ds_params.new_bins_size = 1;


    params_test_adaptative.use_cone = true;

    params_test_adaptative.allow_splitting = false;
    params_test_adaptative.bin_splits_stopping_time = 7;
    params_test_adaptative.bin_split_check_frequency = 1000;//10000;
    params_test_adaptative.start_radius = 0.05;

    params_test_adaptative.save_type = DoS_save_frequency_type::Normal_scale;
    params_ds.base_ds_params.save_events = false;
    params_test_adaptative.save_frequency = 100000;
    params_test_adaptative.debug_display_rate = 10000;

    params_test_adaptative.roll_back_check_frequency = 2;
    //params_test.WL_DS_params
    WL_Amber WL_test_amber(params_test_adaptative,params_phy,params_ds);
    WL_test_amber.run_WL(100000000);

    //test_ND_Cone test;
    //test_ND_Cone test(50,false,0.5,0.1,false);
    //test.run(500000);


    namespace po = boost::program_options;


    return 1;

}
