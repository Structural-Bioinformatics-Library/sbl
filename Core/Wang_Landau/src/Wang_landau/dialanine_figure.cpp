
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

//#include <SBL/CSB/WL_v2.hpp>
#include <SBL/CSB/WL_MS.hpp>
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



class Energy_Calculator_Amber{
public:
    static void compute_energy(const std::vector<double>& pt, std::vector<SBL::Molar_energy_gradient_quantity>& grad,
                               SBL::Unit_system_traits::Molar_energy_quantity & energy,SBL::Covalent_structure& C){

        static SBL::Bond_length_gradient_contribution bg;
        static SBL::Bond_angle_gradient_contribution ag;
        static SBL::Torsion_angle_gradient_contribution tg;
        static SBL::Lennard_Jones_gradient_contribution ljg;
        static SBL::Electrostatic_gradient_contribution eg;
        static SBL::Molecular_potential_energy ecalc;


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

struct Dihedrals{
    double phi;
    double psi;
};

class Physical_System_Amber{
public:

    //special version for dialanine where we store dihedrals angles too
    class Physical_Conformation{
    public:
        typedef std::vector<double> Data_Type;
        typedef double Float_Type;

    private:
        std::vector<double> data;
        std::vector<SBL::Molar_energy_gradient_quantity> grad;

    public:
        SBL::Unit_system_traits::Molar_energy_quantity energy;
        Dihedrals angles;

    public:
        double get_energy() const {return energy.value();}
        std::vector<double>& get_data(){return data;}
        const std::vector<double>& get_data()const{return data;}

        std::vector<double>& get_grad(){return *((std::vector<double>*)&grad);} //niiiiiiiiiiicceeeeeeeeee TODO:fix this? Good luck! Not gonna do it  PS:screw the compiler
        const std::vector<double>& get_grad()const {return *((std::vector<double>*)&grad);}//suppppperrrrrrrr niiiiiiiiiceeeee TODO: fix this too? Not doing it either

        double* get_grad_as_C_array(){return (double*)grad.data();}

        Dihedrals get_dihedrals() {return angles;}

        Dihedrals compute_dihedrals(){
            SBL::CSB::T_Molecular_primitive_internal_coordinates< SBL::Conformation, SBL::Covalent_structure > internal_coord;
            auto it = Physical_Conformation::C.dihedral_angles_begin() + 9;
            angles.phi = internal_coord.get_torsion_angle(data,Physical_Conformation::C, *it)*180/3.14;
            it = Physical_Conformation::C.dihedral_angles_begin() + 13;
            angles.psi = internal_coord.get_torsion_angle(data,Physical_Conformation::C, *it)*180/3.14;
        }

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

            compute_dihedrals();
            //std::cout << energy << " " ;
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
        double emin;
        double emax;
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

#pragma omp critical
        {
        Physical_Conformation::C = parameters.S;
    }
        initial_pos = parameters.initial_pos;
        dim = parameters.dimension;

        move_set.internal_conf->get_data().resize(initial_pos.size());
        move_set.internal_conf->get_grad().resize(initial_pos.size());
        emin = parameters.emin;
        emax = parameters.emax;
    }

    bool check_boundary_condition_fast(const Conformation* const pt){

        /*if(index%freq == 0){
            SBL::CSB::T_Molecular_primitive_internal_coordinates< SBL::Conformation, SBL::Covalent_structure > internal_coord;
            auto it = Physical_Conformation::C.dihedral_angles_begin() + 9;
            double phi = internal_coord.get_torsion_angle(pt->get_data(),Physical_Conformation::C, *it)*180/3.14;
            it = Physical_Conformation::C.dihedral_angles_begin() + 13;
            double psi = internal_coord.get_torsion_angle(pt->get_data(),Physical_Conformation::C, *it)*180/3.14;

            dihedrals a;
            a.phi = phi;
            a.psi = psi;
            angles.push_back(a);
            std::cout << phi << " " << psi << std::endl;
        }
        index++;*/

        //angle phi index: 9
        //phi = -146.17585748
        //angle psi index: 13
        //psi = 158.57
        //minima -> C_7eq
        //box: cf Reaction coordinates of biomolecular isomerization
        //  −150° < phi < −30° and 0° < psi < 180°
        // in rad:
        // -2.617993878 < phi < -0.5235987756
        // 0 < psi < 3.1415926536
        /*double min_phi = -2.617993878;
        double max_phi = -0.5235987756;
        double min_psi = 0;
        double max_psi = 3.1415926536;

        bool in_box =(phi > min_phi) && (phi < max_phi) && (psi > min_psi) && (psi < max_psi);*/

        return (pt->get_energy() < emax)&&(pt->get_energy() > emin);// && in_box;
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
    double emin;
    double emax;
};

SBL::Covalent_structure Physical_System_Amber::Physical_Conformation::C;

//template <class Conformation, int num_generators = 1>
class WL_DS_Diala : public T_WL_Data_Structure_Adaptative<Physical_System_Amber::Conformation>{
public:
    typedef T_WL_Data_Structure_Adaptative<Physical_System_Amber::Conformation> Base;

    typedef typename Base::DS_conformation DS_conformation;
  //typedef typename Base::Bin_index Bin_index;

    typedef typename Base::Initial_Parameters Initial_Parameters;

    typedef typename Base::DS_snapshot DS_snapshot;
    typedef typename Base::Snapshot_ptr  Snapshot_ptr;

    WL_DS_Diala(){}

    WL_DS_Diala(Initial_Parameters parameters):
        Base(parameters)
    {
        /*double e = -22;
        increment = 0.1;
        while( increment < 1){
            energy_list.push_back(e);
            e+=increment;
            increment *=1.1;
        }
        while(e < 40){
            energy_list.push_back(e);
            e+=1;
        }*/
    }

    void update_histogram(const DS_conformation& newpt,const DS_conformation& oldpt,const bool& accepted,const bool& boundary_check){
        Base::update_histogram(newpt,oldpt,accepted,boundary_check);
        if(Base::Base::num_steps% 100 == 0){
            auto angle = oldpt.pt->get_dihedrals();
            angles_list.push_back(angle);
        }
        if(Base::Base::num_steps% 1000 == 0){
            pos_list.push_back(oldpt.pt->get_data());
        }
    }

public:
    std::vector<Dihedrals> angles_list;
    std::vector<std::vector<double>> pos_list;

protected:
    /*virtual std::list<Bin_energy_range> get_new_bins_ranges(const double& energy) {
        int index = 0;
        for(int i = 0; i < energy_list.size()-1; i++){
            if(energy > energy_list[i] && energy <= energy_list[i+1])
                index = i;
        }

        std::list<Bin_energy_range> list;

        if(Base::Base::bin_ranges.empty()){
            imin = index;
            imax = index + 1;
            list.push_back({energy_list[index],energy_list[index+1]});
            return list;
        }

        if(index < imin){
            for(int i = index; i < imin; i++){
                list.push_back({energy_list[i],energy_list[i+1]});
            }
            imin = index;
        }

        if(index >= imax){
            for(int i = imax; i <= index; i++){
                list.push_back({energy_list[i],energy_list[i+1]});
            }
            imax = index+1;
        }

        return list;
    }*/

public:
    std::vector<double> energy_list;//used to create new bins
    int imin = -1;
    int imax = -1;

};

typedef T_Wang_Landau_2_Adaptative_Hess<Physical_System_Amber,1,WL_DS_Diala> WL_Amber;


//make copies of the arguments for paraleisation
std::tuple<std::vector<std::pair<uint64_t,double>>,
std::vector<std::tuple<double,double,double>>,std::vector<Dihedrals>,
std::vector<std::vector<double>>> run(uint64_t num_steps,double T,typename WL_Amber::Initial_Parameters params_test_adaptative,
                                                                                             typename WL_Amber::Physical_systems_initial_parameters params_phy,
                                                                                             typename WL_Amber::WL_DS_Initial_Parameters params_ds){

    WL_Amber WL_test_amber(params_test_adaptative,params_phy,params_ds);
    WL_test_amber.run_WL(num_steps);

    std::vector<Dihedrals> angles = WL_test_amber.get_data_structure().angles_list;
    std::vector<std::vector<double>> pos = WL_test_amber.get_data_structure().pos_list;

    std::vector<std::pair<uint64_t,double>> results_cv;
    std::vector<std::tuple<double,double,double>> results_distribution;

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


    return {results_cv,results_distribution,angles,pos};
}


void print_info(auto info){
    std::cout << info.atom_name << " " << info.res_name << std::endl;
}


void angle_list(SBL::Covalent_structure& S){

    std::cout << "============================================\n"
              << "listing angles\n "
              << "======================================" << std::endl;


    std::vector<double> min_pos;
    std::vector<SBL::Molar_energy_gradient_quantity> grad;
    SBL::Unit_system_traits::Molar_energy_quantity energy;
    std::ifstream inFile;


    inFile.open("minima_list.txt");
    int size;
    int i = 0;

    std::vector<std::tuple<double,double,double>> minimas;

    std::string filename2 = "min_distrib.txt";
    std::ofstream myfile2;
    myfile2.open (filename2);


    while(inFile >> size){
        min_pos.resize(size);
        grad.resize(size);

        for(int i =0; i < size; i++){
            inFile >> min_pos[i];
        }

        Energy_Calculator_Amber::compute_energy(min_pos,grad,energy,S);
        SBL::CSB::T_Molecular_primitive_internal_coordinates< SBL::Conformation, SBL::Covalent_structure > internal_coord;
        auto it = S.dihedral_angles_begin() + 9;
        double phi =internal_coord.get_torsion_angle(min_pos,S, *it)*180/3.14;
        it = S.dihedral_angles_begin() + 13;
        double psi =internal_coord.get_torsion_angle(min_pos,S, *it)*180/3.14;

        double tha = 0.0;

        if(minimas.empty())
            minimas.push_back({phi,psi,energy.value()});
        else{
            bool found = false;
            for(auto min : minimas){
                double mphi = std::get<0>(min);
                double mpsi = std::get<1>(min);
                double me = std::get<2>(min);
                double e = energy.value();
                if(std::abs(mphi - phi) < tha && (std::abs(mpsi - psi) < tha) && (std::abs(e - me) < 1)){
                    found = true;
                    break;
                }

            }
            if(!found){
                minimas.push_back({phi,psi,energy.value()});
                std::cout << "i= " << i << " phi " << phi << " psi " << psi << " energy " << energy.value() << std::endl;
                myfile2 << phi << " " << psi << " " << energy.value() << std::endl;
            }
        }
        i++;

    }

    myfile2.close();
}

int main(int argc, char* argv[]){

    namespace po = boost::program_options;

    uint64_t num_steps;
    int num_repeats;
    double bin_size;
    double max_energy;


    po::options_description desc("Allowed options");
    desc.add_options()
            ("help,h", "produce help message")
            ("num_steps,n", po::value<uint64_t>(&num_steps)->default_value(1000000),  "number of steps")
            ("num_repeats,r", po::value<int>(&num_repeats)->default_value(1), "number of repeats for the computation of the average error")
            ("bin_size,b", po::value<double>(&bin_size)->default_value(1), "default bin size")
            ("max_energy", po::value<double>(&max_energy)->default_value(10), "max energy sampled")
            ;

    po::variables_map vm;
    po::store(po::parse_command_line(argc, argv, desc), vm);
    po::notify(vm);

    if (vm.count("help")) {
        std::cout << desc << "\n";
        return 1;
    }


    std::string structure_file = "diala_good.pdb";
    std::string pdb_file = "pdb.txt";
    std::string min_file = "min_diala";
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
    std::cout << "A";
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
    if(unit == "nm"){
        for(int i =0; i < size; i++){
            min_pos[i] *= 10;
            std::cout << min_pos[i] << " " << conformation_loader.get_geometric_model_ensemble()[0][i] << std::endl;
        }
    }

    std::cout << "sizes :" << conformation_loader.get_geometric_model_ensemble()[0].size() << min_pos.size() << std::endl;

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

    //if(argc > 4)
    //      Non_bonded_visitor::set_threshold(atof(argv[4]));

    SBL::Covalent_structure S;
    SBL::Build_structure_parameters()(structure_loader.get_covalent_structure(0), S);


    //angle_list(S);
    //return 0;

    /*SBL::CSB::T_Molecular_primitive_internal_coordinates< SBL::Conformation, SBL::Covalent_structure > internal_coord;
    auto particles = S.get_particles();
    int i = 0;
    for(auto it = S.dihedral_angles_begin(); it!=S.dihedral_angles_end(); it++){
        SBL::Covalent_structure::Torsion_angle_rep t_angle = *it;
        SBL::CSB::Particle_info_for_force_field info1 = particles[t_angle.atom_1];
        SBL::CSB::Particle_info_for_force_field info2 = particles[t_angle.atom_2];
        SBL::CSB::Particle_info_for_force_field info3 = particles[t_angle.atom_3];
        SBL::CSB::Particle_info_for_force_field info4 = particles[t_angle.atom_4];
        if(info1.atom_name == "H" || info2.atom_name == "H" || info3.atom_name == "H" || info4.atom_name == "H"){

        }
        else{
            print_info(info1);
            print_info(info2);
            print_info(info3);
            print_info(info4);
            std::cout << internal_coord.get_torsion_angle(conformation_loader.get_geometric_model_ensemble()[0],S, *it) << std::endl;
            std::cout << i << std::endl << std::endl;
        }
        i++;
    }

    auto it = S.dihedral_angles_begin() + 9;
    std::cout << "phi : " << internal_coord.get_torsion_angle(conformation_loader.get_geometric_model_ensemble()[0],S, *it)*180/3.14<<std::endl;
    std::cout << "phi : " << internal_coord.get_torsion_angle(min_pos,S, *it)*180/3.14<<std::endl;
    it = S.dihedral_angles_begin() + 13;
    std::cout << "psi : " << internal_coord.get_torsion_angle(conformation_loader.get_geometric_model_ensemble()[0],S, *it)*180/3.14<<std::endl;
    std::cout << "psi : " << internal_coord.get_torsion_angle(min_pos,S, *it)*180/3.14<<std::endl;*/
    //angle phi index: 9
    //phi = -146.17585748
    //angle psi index: 13
    //psi = 158.57
    //minima -> C_7eq
    //box: cf Reaction coordinates of biomolecular isomerization
    //  −150° < phi < −30° and 0° < psi < 180°
    // in rad:
    // -2.617993878 < phi < -0.5235987756
    // 0 < psi < 3.1415926536

    //return 0;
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

    params_phy[0].emin = -100;
    params_phy[0].emax = max_energy;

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

    params_test_adaptative.save_type = DoS_save_frequency_type::Log_scale;
    params_ds.base_ds_params.save_events = false;
    params_test_adaptative.save_rate = 1.005;
    params_test_adaptative.debug_display_rate = 10000;

    params_test_adaptative.roll_back_check_frequency = 2000;
    //params_test.WL_DS_params
    //WL_Amber WL_test_amber(params_test_adaptative,params_phy,params_ds);
    //WL_test_amber.run_WL(100000000);

    double T = 300; //room temperature
    std::vector<std::tuple<std::vector<std::pair<uint64_t,double>>,std::vector<std::tuple<double,double,double>>,std::vector<Dihedrals>,
            std::vector<std::vector<double>>>> results(num_repeats);

#pragma omp parallel for
    for(int i = 0; i < num_repeats; i++){
        results[i] = run(num_steps,T,params_test_adaptative,params_phy,params_ds);
    }

    std::string filename = "diala_res.txt";
    std::ofstream myfile;
    myfile.open (filename);

    for(int i = 0; i < std::get<0>(results[0]).size(); i++){
        myfile << std::get<0>(results[0])[i].first << " ";
        for(int j = 0; j < results.size() ; j++){
            myfile << std::get<0>(results[j])[i].second << " ";
        }
        myfile << std::endl;
    }

    myfile.close();

    for(int i = 0; i < num_repeats; i++){
        std::string filename2 = "diala_distribution" + std::to_string(i) + ".txt";
        std::ofstream myfile2;
        myfile2.open (filename2);

        std::vector<std::tuple<double,double,double>> distrib = std::get<1>(results[i]);
        //only save the first distribution
        for(int j = 0; j < distrib.size() ; j++){
            myfile2 << std::get<0>(distrib[j]) << " " << std::get<1>(distrib[j]) << " " << std::get<2>(distrib[j]) << std::endl;
        }

        myfile2.close();
    }

    std::string filename3 = "phi_psi.txt";
    std::ofstream myfile3;
    myfile3.open (filename3);

    std::vector<Dihedrals> angles = std::get<2>(results[0]);
    for(auto& angle : angles){
        myfile3 << angle.phi << " " << angle.psi << std::endl;
    }
    myfile3.close();

    std::string filename4 = "wl_conf_history.txt";
    std::ofstream myfile4;
    myfile4.open (filename4);

    std::vector<std::vector<double>> pos_list = std::get<3>(results[0]);
    for(auto& pos : pos_list){
        myfile4 << pos.size() << std::endl;
        for(int i = 0; i < pos.size(); i++){
            myfile4 << pos[i] << " ";
        }
        myfile4 << std::endl;
    }
    myfile4.close();
    /*for(int i =0; i < results[0].size(); i++){
        std::cout << results[0][i].first << ": " << results[0][i].second << std::endl;
    }*/

    return 1;

}
