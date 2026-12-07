#include <filesystem>
#include <iostream>
#include <string>
#include <vector>

#include <SBL/CSB/Biomolecular_complex_instantiations.hpp>

// The ready-to-use complex and loader of the instantiations (lineage HIT, no force field)
typedef SBL::CSB::Biomolecular_complex_HIT Complex;
typedef SBL::CSB::Biomolecular_complex_loader_HIT Complex_loader;

// usage: example_biomolecular_complex_several_complexes.exe structure.pdb [structure.pdb ...]
// One complex per file (as the option --complex-per-file): the molecules of each complex, and the type of their chains.
int main(int argc, char *argv[]) {
    if (argc < 2) {
        std::cerr << "usage: " << argv[0] << " structure.pdb [structure.pdb ...]" << std::endl;
        return 1;
    }

    //! [loading]
    Complex_loader loader;
    loader.get_molecular_covalent_structure_loader().set_loaded_file_paths(std::vector<std::string>(argv + 1, argv + argc));
    loader.set_complex_per_file(true); // one complex per file, instead of one complex of all the files
    if (!loader.load(false, std::cout))
        return 1;
    //! [loading]

    //! [complexes]
    for (const Complex &complex : loader.get_biomolecular_complexes()) {
        std::cout << "complex " << std::filesystem::path(complex.get_name()).filename().string() << ": " << complex.get_molecules().size() << " molecule(s)" << std::endl;
        for (const Complex::Molecule &molecule : complex.get_molecules()) {
            std::cout << "  molecule of chain(s) ";
            for (char c : molecule.get_chains())
                std::cout << c << (molecule.get_covalent_structure().get_type(c) == SBL::CSB::BUILD_PROTEIN ? " (polypeptide) " : " (polynucleotide) ");
            std::cout << molecule.get_covalent_structure().get_number_of_embedded_particles() << " particles" << std::endl;
        }
    }
    //! [complexes]
    return 0;
}
