#include <iostream>


#include "Force_field_atomic_amber.hpp"

#include <chrono>


//#include <SBL/IO/potential_energy_parameters_optimal.hpp>

int main(int argc, char *argv[])
{
    if(argc < 4)
        return -1;

    //! [Creating the covalent structure]
    Covalent_structure_loader structure_loader;
    structure_loader.add_input_file_name(argv[1]);
    structure_loader.set_coarse_level(0);
    structure_loader.load(false, std::cout);
    Covalent_structure S = structure_loader.get_covalent_structure(0);
    //! [Creating the covalent structure]


    //! [Loading conformations]
    Conformations_loader conformation_loader;
    conformation_loader.set_loaded_hydrogen(true);
    conformation_loader.add_input_pdb_file_name(argv[2]);
    conformation_loader.load(false, std::cout);
    //! [Loading conformations]

    //! [Loading force field parameters]
    Potential_energy_parameters parameters;
    parameters.set_file_name(argv[3]);
    parameters.set_is_nanometer(true);//Amber metric scale in nanometer
    parameters.set_is_degree(false);//Amber angles in radian
    parameters.set_is_kilojoule(true);//Amber constants are for joule, not calories
    parameters.set_is_coulomb(true);
    // parameters.set_force_constant_scale_factor(0.239005736138);//Amber constants are for joule, not calories
    parameters.load(true);

    auto res = SBL::IO::build_optimal_structures<Covalent_structure,Potential_energy_parameters, Particle_info_optimal>(S,parameters);
    auto S_optimal = res.first;
    Bonded_contributions_optimal bc_funct_optimal;
    LJ_contributions_optimal lj_funct_optimal;
    QQ_contributions_optimal qq_funct_optimal;
    Non_bonded_visitor_optimal::Is_under_threshold::ignore_angle_bonds(true);
    //Non_bonded_contributions nbc_funct_optimal;

    //! [Loading force field parameters]
    //! [Computing potential energy]
    Bonded_contributions bc_funct;
    LJ_contributions lj_funct;
    QQ_contributions qq_funct;
    Non_bonded_visitor::Is_under_threshold::ignore_angle_bonds(true);
    if(argc > 4)
        Non_bonded_visitor::set_threshold(atof(argv[4]));

    for(unsigned i = 0; i <  conformation_loader.get_geometric_model_ensemble().size(); i++)
    {
        Non_bonded_visitor::set_geometry(conformation_loader.get_geometric_model_ensemble()[i]);

        auto start = std::chrono::steady_clock::now();

        for(int j = 0; j < 1000; j++){
            Molar_energy bcb =  bc_funct.get_bond_lengths_contribution(conformation_loader.get_geometric_model_ensemble()[i], S);
            Molar_energy bca =  bc_funct.get_bond_angles_contribution(conformation_loader.get_geometric_model_ensemble()[i], S);
            Molar_energy bct =  bc_funct.get_dihedral_angles_contribution(conformation_loader.get_geometric_model_ensemble()[i], S);
            Molar_energy lj = lj_funct(conformation_loader.get_geometric_model_ensemble()[i], S);
            Molar_energy qq = qq_funct(conformation_loader.get_geometric_model_ensemble()[i], S);
        }
        auto finish = std::chrono::steady_clock::now();
        double elapsed_seconds = std::chrono::duration_cast<std::chrono::duration<double> >(finish - start).count();
        std::cout << "time: " << elapsed_seconds << "s" << std::endl;

        Molar_energy bct =  bc_funct.get_dihedral_angles_contribution(conformation_loader.get_geometric_model_ensemble()[i], S);
        //Molar_energy nbc = nbc_funct(conformation_loader.get_geometric_model_ensemble()[i], S);
        Molar_energy lj = lj_funct(conformation_loader.get_geometric_model_ensemble()[i], S);
        Molar_energy qq = qq_funct(conformation_loader.get_geometric_model_ensemble()[i], S);
        //std::cout << std::setprecision(20);
        //std::cout << "bonds        : " << bcb << std::endl;
        //std::cout << "angles       : " << bca << std::endl;
        std::cout << "propers      : " << bct << std::endl;
        std::cout << "lj           : " << lj << std::endl;
        std::cout << "qq           : " << qq << std::endl;
        std::cout << "non-bonded   : " << (lj+qq) << std::endl;
        //std::cout << "Total        : " << (bcb + bca + bct + lj + qq) << std::endl;

        //Non_bonded_visitor::set_geometry(conformation_loader.get_geometric_model_ensemble()[i]);
        auto start2 = std::chrono::steady_clock::now();

        for(int j = 0; j < 1000; j++){
            Molar_energy bcb_optimal =  bc_funct_optimal.get_bond_lengths_contribution(conformation_loader.get_geometric_model_ensemble()[i], S_optimal);
            Molar_energy bca_optimal =  bc_funct_optimal.get_bond_angles_contribution(conformation_loader.get_geometric_model_ensemble()[i], S_optimal);
            Molar_energy bct_optimal =  bc_funct_optimal.get_dihedral_angles_contribution(conformation_loader.get_geometric_model_ensemble()[i], S_optimal);
            Molar_energy lj_optimal = lj_funct_optimal(conformation_loader.get_geometric_model_ensemble()[i], S_optimal);
            Molar_energy qq_optimal = qq_funct_optimal(conformation_loader.get_geometric_model_ensemble()[i], S_optimal);
        }

        auto finish2 = std::chrono::steady_clock::now();
        double elapsed_seconds2 = std::chrono::duration_cast<std::chrono::duration<double> >(finish2 - start2).count();
        std::cout << "time: " << elapsed_seconds2 << "s" << std::endl;
        std::cout << "ratio " << elapsed_seconds / elapsed_seconds2;
        Molar_energy bca_optimal =  bc_funct_optimal.get_bond_angles_contribution(conformation_loader.get_geometric_model_ensemble()[i], S_optimal);
        Molar_energy bct_optimal =  bc_funct_optimal.get_dihedral_angles_contribution(conformation_loader.get_geometric_model_ensemble()[i], S_optimal);
        Molar_energy lj_optimal = lj_funct_optimal(conformation_loader.get_geometric_model_ensemble()[i], S_optimal);
        Molar_energy qq_optimal = qq_funct_optimal(conformation_loader.get_geometric_model_ensemble()[i], S_optimal);
        //Molar_energy nbc_optimal = nbc_funct_optimal(conformation_loader.get_geometric_model_ensemble()[i], S_optimal);
        //std::cout << std::setprecision(20);
        //std::cout << "bonds        : " << bcb_optimal << std::endl;
        std::cout << "angles       : " << bca_optimal << std::endl;
        std::cout << "propers      : " << bct_optimal << std::endl;
        std::cout << "lj           : " << lj_optimal << std::endl;
        std::cout << "qq           : " << qq_optimal << std::endl;
        //std::cout << "non-bonded   : " << nbc << std::endl;
        //std::cout << "Total        : " << (bcb + bca + bct + nbc) << std::endl;

    }
    //! [Computing potential energy]

    return 0;
}
