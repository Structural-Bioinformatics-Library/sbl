#include <cmath>
#include <iostream>
#include <string>

#include <SBL/CSB/Biomolecular_complex_instantiations.hpp>
#include <SBL/CSB/Force_field_Amber.hpp>
#include <SBL/CSB/Force_field_Amber_non_bonded.hpp>

//! [types]
// A complex whose energy is that of Amber (bonded and non-bonded terms), and its loader
typedef SBL::CSB::T_Force_field_Amber<double> Force_field;
typedef SBL::CSB::T_Biomolecular_complex<SBL::CSB::Protein_representation_HIT, SBL::CSB::Nucleic_acid_representation_HIT, Force_field> Complex;
typedef SBL::IO::T_Biomolecular_complex_loader<Complex, SBL::CSB::MCS_loader_biomols_HIT> Complex_loader;

// The same with Amber light: the non-bonded terms of Amber only (Lennard-Jones and Coulomb), each with its cutoff
typedef SBL::CSB::T_Force_field_Amber_non_bonded<double> Force_field_light;
typedef SBL::CSB::T_Biomolecular_complex<SBL::CSB::Protein_representation_HIT, SBL::CSB::Nucleic_acid_representation_HIT, Force_field_light> Complex_light;
typedef SBL::IO::T_Biomolecular_complex_loader<Complex_light, SBL::CSB::MCS_loader_biomols_HIT> Complex_loader_light;
//! [types]

// One complex of a receptor and a ligand, one molecule each: the energy of the complex, of each molecule, and between
// them; then the energy between them and the force on the ligand, as the ligand moves away.
template <class ComplexLoader>
int dock(const std::string &receptor_file, const std::string &ligand_file, const std::string &ff_file) {
    typedef typename ComplexLoader::Biomolecular_complex Complex;

    //! [loading]
    ComplexLoader loader;
    loader.get_molecular_covalent_structure_loader().set_loaded_file_paths({receptor_file, ligand_file});
    loader.get_molecular_covalent_structure_loader().set_loaded_hydrogens(true);
    loader.get_parameters_loader().set_file_name(ff_file); // one complex of the two files (default)
    if (!loader.load(false, std::cout))
        return 1;
    Complex &complex = loader.get_biomolecular_complexes().at(0);
    //! [loading]

    //! [light]
    // Amber light: Lennard-Jones within 8 A, Coulomb within 12 A (10 A each by default)
    if constexpr (std::is_same_v<typename Complex::Force_field, Force_field_light>)
        complex.set_non_bonded_thresholds(8., 12.);
    //! [light]

    if (complex.get_molecules().size() != 2) {
        std::cerr << "one molecule per file expected" << std::endl;
        return 1;
    }
    const std::size_t receptor = 0, ligand = 1; // the molecules of the first file, then those of the second

    //! [energies]
    std::cout << "energy " << complex.energy() << " = " << complex.intra_molecular_energy(receptor) << " (receptor) + "
              << complex.intra_molecular_energy(ligand) << " (ligand) + " << complex.inter_molecular_energy(receptor, ligand) << " (between them) kcal/mol" << std::endl;
    //! [energies]

    //! [moving]
    // A conformation of the complex is a vector of conformations, one per molecule: the ligand moves away along z,
    // the energy between the molecules and its gradient on the ligand (the force on it) decrease
    std::vector<typename Complex::Conformation> conformations = complex.get_conformation();
    for (double shift : {0., 3., 10.}) {
        std::vector<typename Complex::Conformation> moved = conformations;
        for (std::size_t p = 2; p < moved[ligand].size(); p += 3)
            moved[ligand][p] += shift;
        typename Complex::Gradients gradients; // one vector per molecule, in kcal/mol/A
        const double inter = complex.inter_molecular_energy(receptor, ligand, moved, gradients);
        double force = 0;
        for (double g : gradients[ligand])
            force += g * g;
        std::cout << "ligand moved by " << shift << " A: energy between them " << inter << " kcal/mol, |gradient on the ligand| " << std::sqrt(force) << " kcal/mol/A" << std::endl;
    }
    //! [moving]
    return 0;
}

// usage: example_biomolecular_complex_docking.exe receptor.pdb ligand.pdb amber-ff14sb.xml
// The docking with Amber, then with Amber light.
int main(int argc, char *argv[]) {
    if (argc < 4) {
        std::cerr << "usage: " << argv[0] << " receptor.pdb ligand.pdb amber-ff14sb.xml" << std::endl;
        return 1;
    }
    std::cout << "-- Amber (Lennard-Jones and Coulomb within 10 A, the default)" << std::endl;
    if (dock<Complex_loader>(argv[1], argv[2], argv[3]) != 0)
        return 1;
    std::cout << "-- Amber light (Lennard-Jones within 8 A, Coulomb within 12 A)" << std::endl;
    return dock<Complex_loader_light>(argv[1], argv[2], argv[3]);
}
