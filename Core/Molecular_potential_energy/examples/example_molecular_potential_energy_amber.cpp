#include <iostream>
#include "Force_field_atomic_amber.hpp"
#include <chrono>

int main(int argc, char *argv[])
{
    if(argc < 3) {
        return -1;
    }

    //! [Creating the covalent structure]
    Covalent_structure_loader structure_loader;
    structure_loader.set_loaded_file_paths({argv[1]});
    structure_loader.set_coarse_level(0);
    structure_loader.load(false, std::cout);
    //! [Creating the covalent structure]


    //! [Loading conformations]
    Conformations_loader conformation_loader;
    Conformations_loader::Molecular_system_loader& msl = conformation_loader.get_molecular_system_loader();
    msl.set_loaded_file_paths({argv[1]});
    msl.set_loaded_hydrogens(true);
    conformation_loader.load(false, std::cout);
    //! [Loading conformations]

    //! [Loading force field parameters]
    Potential_energy_parameters_loader parameters_loader;
    parameters_loader.set_file_name(argv[2]);
    parameters_loader.set_is_nanometer(true);//Amber metric scale in nanometer
    parameters_loader.set_is_degree(false);//Amber angles in radian
    parameters_loader.set_is_kilojoule(true);//Amber constants are for joule, not calories
    parameters_loader.set_is_coulomb(true);
    parameters_loader.set_ignore_1_3_interactions(true);
    parameters_loader.load(true);
    
    if (argc > 3) {
        Non_bonded_visitor::set_threshold(atof(argv[3]));
    }
    Covalent_structure S;
    Build_structure_parameters()(structure_loader.get_molecular_covalent_structures()[0][0], S);
    
    //! [Loading force field parameters]
    //! [Computing potential energy]
    Bonded_contributions bc_funct;
    LJ_contributions lj_funct;
    QQ_contributions qq_funct;
      
    unsigned nb_repeat = 1000;
    for(unsigned i = 0; i <  conformation_loader.get_conformations()[0].size(); i++)
    {

        auto start = std::chrono::steady_clock::now();

        for(int j = 0; j < nb_repeat; j++){
            Molar_energy bcb =  bc_funct.get_bond_lengths_contribution(conformation_loader.get_conformations()[0][i], S);
            Molar_energy bca =  bc_funct.get_bond_angles_contribution(conformation_loader.get_conformations()[0][i], S);
            Molar_energy bct =  bc_funct.get_dihedral_angles_contribution(conformation_loader.get_conformations()[0][i], S);
            Molar_energy lj = lj_funct(conformation_loader.get_conformations()[0][i], S);
            Molar_energy qq = qq_funct(conformation_loader.get_conformations()[0][i], S);
        }
        auto finish = std::chrono::steady_clock::now();
        double elapsed_seconds = std::chrono::duration_cast<std::chrono::duration<double> >(finish - start).count();
        std::cout << "time: " << elapsed_seconds/nb_repeat << "s" << std::endl;
	Molar_energy bcb =  bc_funct.get_bond_lengths_contribution(conformation_loader.get_conformations()[0][i], S);
	Molar_energy bca =  bc_funct.get_bond_angles_contribution(conformation_loader.get_conformations()[0][i], S);
	Molar_energy bct =  bc_funct.get_dihedral_angles_contribution(conformation_loader.get_conformations()[0][i], S);
	Molar_energy lj = lj_funct(conformation_loader.get_conformations()[0][i], S);
	Molar_energy qq = qq_funct(conformation_loader.get_conformations()[0][i], S);
	std::cout << bcb << " + " << bca << " + " << bct << " + " << lj << " + " << qq << " = " << (bcb + bca + bct + lj + qq) << std::endl;
    }
    
    return 0;
}
