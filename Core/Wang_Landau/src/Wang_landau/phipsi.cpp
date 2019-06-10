 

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



/*struct Dihedrals{
    double phi;
    double psi;
};


Dihedrals compute_dihedrals(const std::vector<double>& conf,const SBL::Covalent_structure& C ){
    SBL::CSB::T_Molecular_primitive_internal_coordinates< SBL::Conformation, SBL::Covalent_structure > internal_coord;
    auto it = C.dihedral_angles_begin() + 9;
    angles.phi = internal_coord.get_torsion_angle(data,C, *it)*180/3.14;
    it = C.dihedral_angles_begin() + 13;
    angles.psi = internal_coord.get_torsion_angle(data,C, *it)*180/3.14;
}*/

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


void angle_list(SBL::Covalent_structure& S,std::string confFile,std::string outFile){

    std::cout << "============================================\n"
              << "listing angles\n "
              << "======================================" << std::endl;


    std::vector<double> min_pos;
    std::vector<SBL::Molar_energy_gradient_quantity> grad;
    SBL::Unit_system_traits::Molar_energy_quantity energy;
    std::ifstream inFile;


    inFile.open(confFile);
    int size;
    int i = 0;

    std::vector<std::tuple<double,double,double>> minimas;

    std::string filename2 = outFile;
    std::ofstream myfile2;
    myfile2.open (filename2);


    while(inFile >> size){
        min_pos.resize(size);
        grad.resize(size);

        for(int j =0; j < size; j++){
            inFile >> min_pos[j];
        }

        Energy_Calculator_Amber::compute_energy(min_pos,grad,energy,S);
        SBL::CSB::T_Molecular_primitive_internal_coordinates< SBL::Conformation, SBL::Covalent_structure > internal_coord;
        auto it = S.dihedral_angles_begin() + 9;
        double phi =internal_coord.get_torsion_angle(min_pos,S, *it)*180/3.14;
        it = S.dihedral_angles_begin() + 13;
        double psi =internal_coord.get_torsion_angle(min_pos,S, *it)*180/3.14;

        double tha = 0.0;

        if(minimas.empty()){
            minimas.push_back({phi,psi,energy.value()});
            myfile2 << phi << " " << psi << " " << energy.value() << std::endl;
        }
        else{
            std::cout << "i " << i ;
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

    std::string confFile;
    std::string outFile;

    po::options_description desc("Allowed options");
    desc.add_options()
            ("help,h", "produce help message")
            ("conformations,c", po::value<std::string>(&confFile)->default_value(""),  "conformation file")
            ("output,o", po::value<std::string>(&outFile)->default_value("phipsi.txt"),  "conformation file")
            ;

    po::variables_map vm;
    po::store(po::parse_command_line(argc, argv, desc), vm);
    po::notify(vm);

    if (vm.count("help")) {
        std::cout << desc << "\n";
        return 1;
    }


    std::string structure_file = "diala_good.pdb";
    std::string force_field_file = "amber-ff14sb.xml";

    //! [Creating the covalent structure]
    SBL::Covalent_structure_loader structure_loader;
    structure_loader.add_input_file_name(structure_file);
    structure_loader.set_coarse_level(0);
    structure_loader.load(false, std::cout);
    //! [Creating the covalent structure]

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
    SBL::Build_structure_parameters()(structure_loader.get_covalent_structure(0), S);


    angle_list(S,confFile,outFile);


    return 1;

}
