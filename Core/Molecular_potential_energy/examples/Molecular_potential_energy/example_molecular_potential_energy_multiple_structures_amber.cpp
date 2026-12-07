#include <iostream>
#include <vector>

#include <SBL/CSB/Force_field_Amber.hpp>

typedef SBL::CSB::T_Force_field_Amber<> Force_field;

// The pairs between two different structures only (WithinStructures = false), and their LJ and Coulomb energy
typedef SBL::CSB::T_Unbonded_particles_visitor<Force_field::Covalent_structure, false> Between_structures_visitor;
typedef SBL::CSB::T_Molecular_potential_energy_contribution<Between_structures_visitor, Force_field::Lennard_Jones_term, Force_field::Electrostatic_term> Interaction_energy;

// usage: example_molecular_potential_energy_multiple_structures_amber.exe structure.pdb amber-ff14sb.xml
// Two copies of the structure, the second translated by 7 angstroms along z, as two covalent structures with
// their own conformations: the energy of the system, the interaction energy between the copies, and the
// gradient of each copy.
int main(int argc, char *argv[]) {
    if (argc < 3) {
        std::cerr << "usage: " << argv[0] << " structure.pdb amber-ff14sb.xml" << std::endl;
        return 1;
    }

    //! [Loading the structure, its conformation and the parameters]
    Force_field::Potential_energy_parameters_loader parameters_loader;
    parameters_loader.set_file_name(argv[2]);
    Force_field::set_parameters(parameters_loader);
    parameters_loader.load(false);

    Force_field::Covalent_structure_loader structure_loader;
    structure_loader.set_loaded_file_paths({argv[1]});
    structure_loader.set_loaded_hydrogens(true);
    structure_loader.load(false, std::cout);

    Force_field::Conformations_loader conformation_loader;
    conformation_loader.get_molecular_system_loader().set_loaded_file_paths({argv[1]});
    conformation_loader.get_molecular_system_loader().set_loaded_hydrogens(true);
    conformation_loader.load(false, std::cout);
    if (structure_loader.get_molecular_covalent_structures().empty() || conformation_loader.get_conformations().empty() ||
        conformation_loader.get_conformations()[0].empty()) {
        std::cerr << argv[1] << ": structure or conformation not loaded" << std::endl;
        return 1;
    }
    //! [Loading the structure, its conformation and the parameters]

    //! [Several structures]
    // The energies take a vector of covalent structures and a vector of conformations, the k-th conformation
    // being that of the k-th structure. Here, the structure twice, and its conformation, then translated.
    const Force_field::Covalent_structure S(structure_loader.get_molecular_covalent_structures()[0], parameters_loader);
    const Force_field::Conformation &C = conformation_loader.get_conformations()[0][0];
    Force_field::Conformation C_translated(C);
    for (std::size_t i = 2; i < C_translated.size(); i += 3)
        C_translated[i] += 7;
    const std::vector<Force_field::Covalent_structure> Ss = {S, S};
    const std::vector<Force_field::Conformation> Cs = {C, C_translated};

    // The energy of the system: that of each structure, and the non-bonded pairs between the structures
    const Force_field::Molecular_potential_energy energy;
    std::cout << "energy of the two structures: " << energy(Cs, Ss) << std::endl;
    std::cout << "energy of one structure: " << energy({C}, {S}) << std::endl;
    std::cout << "interaction energy: " << Interaction_energy()(Cs, Ss) << std::endl;

    // The gradient: one vector per structure, 3 derivatives per particle
    Force_field::Molar_energy_gradients gradients;
    energy(Cs, Ss, gradients);
    for (std::size_t k = 0; k < gradients.size(); k++)
        std::cout << "gradient of structure " << k << ": " << gradients[k].size() << " derivatives, the first one "
                  << Force_field::Unit_system_traits::value(gradients[k][0]) << " kcal/mol/A" << std::endl;
    //! [Several structures]

    return 0;
}
