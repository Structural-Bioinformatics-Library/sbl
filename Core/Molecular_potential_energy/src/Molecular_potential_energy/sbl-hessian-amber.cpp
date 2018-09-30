//! \sbl_add_program_to_Applications{sbl-energy-amber.exe, Computes the potential energy of a list of conformations using the Amber force field, Molecular_potential_energy}

#include <iostream>
#include "Force_field_atomic_amber_hess.hpp"
#include <SBL/CSB/Matrix.hpp>
typedef SBL::CSB::T_Matrix<FT> Matrix;
//typedef SBL::CSB::T_Matrix_sparse<FT> Matrix;
//typedef SBL::CSB::T_Matrix_sym<FT> Matrix;
//typedef SBL::CSB::T_Matrix_sym_sparse<FT> Matrix;

struct Options
{
    bool help;

    std::string conformations_fn;
    std::string structure_fn;
    std::string parameters_fn;
    double      non_bonded_threshold;
    bool        verbose;
    bool        dimensionless;
    bool        load_water;

    inline Options(void)
        : help(false),
          conformations_fn(""),
          structure_fn(""),
          parameters_fn(""),
          non_bonded_threshold(-1),
          verbose(false),
          dimensionless(false),
          load_water(false)
    {
    }
};

void parse_command_line(int argc, char *argv[], Options& options)
{
    boost::program_options::options_description description("Options");

    description.add_options()
            ("help,h", boost::program_options::bool_switch(&options.help)->implicit_value(true)->default_value(false), "Print this help message")
            ("conformations,c", boost::program_options::value<std::string>(&options.conformations_fn), "List of conformations")
            ("structure,s", boost::program_options::value<std::string>(&options.structure_fn), "PDB file for the covalent structure of the molecule")
            ("parameters,p", boost::program_options::value<std::string>(&options.parameters_fn), "FFXML file for the force fields parameters")
            ("non-bonded-threshold,t", boost::program_options::value<double>(&options.non_bonded_threshold), "Threshold over non-bonded distances (non positive is ignored)")
            ("verbose,v", boost::program_options::bool_switch(&options.verbose)->implicit_value(true)->default_value(false), "Toggle to verbose mode")
            ("dimensionless,d", boost::program_options::bool_switch(&options.dimensionless)->implicit_value(true)->default_value(false), "Remove the unit from the output values")
            ("with-water,w", boost::program_options::bool_switch(&options.load_water)->implicit_value(true)->default_value(false), "Load water molecules");

    boost::program_options::variables_map vm;
    boost::program_options::store(boost::program_options::parse_command_line(argc, argv, description), vm);
    boost::program_options::notify(vm);

    if(options.help)
    {
        std::cout << description << std::endl;
        exit(EXIT_SUCCESS);
    }
}



int main(int argv, char** argc){

    Options options;
    parse_command_line(argv, argc, options);

    Covalent_structure_loader structure_loader;
    Conformations_loader conformation_loader;
    Potential_energy_parameters_loader parameters_loader;

    structure_loader.add_input_file_name(options.structure_fn);
    structure_loader.set_loaded_water(options.load_water);
    conformation_loader.add_input_pdb_file_name(options.conformations_fn);
    conformation_loader.set_loaded_water(options.load_water);
    parameters_loader.set_file_name(options.parameters_fn);
    if(options.non_bonded_threshold > 0)
        Non_bonded_visitor::set_threshold(options.non_bonded_threshold);

    structure_loader.set_coarse_level(0);
    conformation_loader.set_loaded_hydrogen(true);
    parameters_loader.set_is_nanometer(true);//Amber metric scale in nanometer
    parameters_loader.set_is_degree(false);//Amber angles in radian
    parameters_loader.set_is_kilojoule(true);//Amber constants are for joule, not calories
    parameters_loader.set_is_coulomb(true);
    parameters_loader.set_ignore_1_3_interactions(true);

    if(options.verbose)
        std::cout << "Loading conformations..." << std::endl;
    conformation_loader.load(options.verbose, std::cout);
    if(options.verbose)
        std::cout << "Loading force field parameters..." << std::endl;
    parameters_loader.load(options.verbose);
    if(options.verbose)
        std::cout << "Loading covalent structure..." << std::endl;
    structure_loader.load(options.verbose, std::cout);
    
    Covalent_structure S;
    Build_structure_parameters()(structure_loader.get_covalent_structure(0), S);
    Molecular_potential_energy comp;
    for(unsigned i = 0; i <  conformation_loader.get_geometric_model_ensemble().size(); i++)
    {
        Molar_energy energy =  comp(conformation_loader.get_geometric_model_ensemble()[i], S);
        if(options.dimensionless)
            std::cout << Unit_system_traits::value(energy) << std::endl;
        else
            std::cout << energy << std::endl;

        Bond_angle_hessian_contribution ah;
        Bond_length_hessian_contribution lh;
        Lennard_Jones_hessian_contribution LJh;
        Electrostatic_hessian_contribution eh;
        Torsion_angle_hessian_contribution tah;


        int num_atoms = conformation_loader.get_geometric_model_ensemble()[i].size();


        std::cout << "computing hessian direct computation...";
        Matrix hess(num_atoms);
	Molecular_potential_energy_hessian calc;
        calc(conformation_loader.get_geometric_model_ensemble()[i], S,hess);
        std::cout << "done" << std::endl;
	
        std::cout << "computing contribution by contribution...";
        hess.init(num_atoms);
        ah(conformation_loader.get_geometric_model_ensemble()[i], S,hess);
        lh(conformation_loader.get_geometric_model_ensemble()[i], S,hess);
        LJh(conformation_loader.get_geometric_model_ensemble()[i], S,hess);
        eh(conformation_loader.get_geometric_model_ensemble()[i], S,hess);
        tah(conformation_loader.get_geometric_model_ensemble()[i], S,hess);
        std::cout << "done" << std::endl;

        std::cout << "numerical computation of hessian..." ;
        Matrix hess2(num_atoms);
        Molecular_potential_energy_numerical_hessian_angles aaa;aaa(conformation_loader.get_geometric_model_ensemble()[i], S,hess2);
        std::cout <<"done" << std::endl;

        double max = 0;

        for(int i  = 0; i < num_atoms; i++){
            for(int j = 0; j < num_atoms; j++){
                //std::cout << hess.at(i,j) - hess2.at(i,j) << "  ";
                if(std::abs(hess2.at(i,j)) < 0.0001) hess2.at(i,j) = 0;
                if(std::abs( hess.at(i,j) - hess2.at(i,j)) > 10) {//std::cout << "HERE";
                    std::cout <<hess2.at(i,j) << " " << hess.at(i,j) <<"  ";
                    std::cout << i << " " << j << std::endl;
                }
                if(std::abs( hess.at(i,j) - hess2.at(i,j)) > max) max = std::abs( hess.at(i,j) - hess2.at(i,j));
            }
            //std::cout << std::endl;
        }

        std::cout << "MAX: " << max;


    }
    
    return 0;
}

