#include <iostream>
#include <SBL/CSB/Force_field_Amber.hpp>

typedef SBL::CSB::T_Force_field_Amber<> Force_field;

// usage: example_molecular_potential_energy_amber.exe structure.pdb amber-ff14sb.xml [threshold]
// The optional threshold is a distance (in angstroms) for the non-bonded pairs.
int main(int argc, char *argv[])
{
    if(argc < 3) {
        std::cerr << "usage: " << argv[0] << " structure.pdb amber-ff14sb.xml [threshold]" << std::endl;
        return 1;
    }

    //! [Creating the covalent structure]
    Force_field::Covalent_structure_loader structure_loader;
    structure_loader.set_loaded_file_paths({argv[1]});
    structure_loader.set_coarse_level(0);
    structure_loader.set_loaded_hydrogens(true);
    structure_loader.load(false, std::cout);
    if(structure_loader.get_molecular_covalent_structures().empty()) {
        std::cerr << argv[1] << ": covalent structure not built" << std::endl;
        return 1;
    }
    //! [Creating the covalent structure]


    //! [Loading conformations]
    Force_field::Conformations_loader conformation_loader;
    Force_field::Conformations_loader::Molecular_system_loader& msl = conformation_loader.get_molecular_system_loader();
    msl.set_loaded_file_paths({argv[1]});
    msl.set_loaded_hydrogens(true);
    conformation_loader.load(false, std::cout);
    if(conformation_loader.get_conformations().empty() || conformation_loader.get_conformations()[0].empty()) {
        std::cerr << argv[1] << ": no conformation loaded" << std::endl;
        return 1;
    }
    //! [Loading conformations]

    //Each atom read must be a particle of the covalent structure
    const Force_field::Covalent_structure_base& S_base = structure_loader.get_molecular_covalent_structures()[0];
    if(S_base.get_number_of_embedded_particles() != conformation_loader.get_conformations()[0][0].size() / 3) {
        std::cerr << argv[1] << ": the atoms read do not match the covalent structure" << std::endl;
        return 1;
    }

    //! [Loading force field parameters]
    Force_field::Potential_energy_parameters_loader parameters_loader;
    parameters_loader.set_file_name(argv[2]);
    Force_field::set_parameters(parameters_loader);
    parameters_loader.load(true);

    //The visitor of the non-bonded pairs: the pairs closer than the threshold (0: all the pairs)
    const Force_field::Non_bonded_visitor non_bonded_visitor(argc > 3 ? atof(argv[3]) : 0.);

    //The energies take a vector of covalent structures and a vector of conformations: here, one of each.
    //The parameters of the structure are built once the force field is loaded.
    const std::vector<Force_field::Covalent_structure> Ss = {Force_field::Covalent_structure(S_base, parameters_loader)};
    //! [Loading force field parameters]

    //! [Computing potential energy]
    Force_field::Bonded_contributions bc_funct;
    Force_field::LJ_contributions lj_funct(non_bonded_visitor);
    Force_field::Coulomb_contributions qq_funct(non_bonded_visitor);

    for(const Force_field::Conformation& C : conformation_loader.get_conformations()[0])
    {
        const std::vector<Force_field::Conformation> Cs(1, C);
        //The bonded contributions, in their order: bond lengths, valence angles, proper and improper dihedral angles, CMAP pairs
        Force_field::Molar_energy bcb =  bc_funct.get_contribution<0>()(Cs, Ss);
        Force_field::Molar_energy bca =  bc_funct.get_contribution<1>()(Cs, Ss);
        Force_field::Molar_energy bct =  bc_funct.get_contribution<2>()(Cs, Ss);
        Force_field::Molar_energy bci =  bc_funct.get_contribution<3>()(Cs, Ss);
        Force_field::Molar_energy bcc =  bc_funct.get_contribution<4>()(Cs, Ss);
        Force_field::Molar_energy lj = lj_funct(Cs, Ss);
        Force_field::Molar_energy qq = qq_funct(Cs, Ss);
        std::cout << bcb << " + " << bca << " + " << bct << " + " << bci << " + " << bcc << " + " << lj << " + " << qq
                  << " = " << (bcb + bca + bct + bci + bcc + lj + qq) << std::endl;
    }
    //! [Computing potential energy]

    return 0;
}
