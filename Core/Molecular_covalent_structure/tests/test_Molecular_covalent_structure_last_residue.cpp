// The last residue of a chain that cannot be built (here, a SO4 of the chain A loaded with the hetero-atoms) makes
// the chain invalid, as the other residues do: the file is skipped. It used to be ignored: the SO4 was added as a
// residue of the chain, made of ghost particles, and the residue before it lost its terminal atom OXT.
// Without the hetero-atoms, the protein is built with its OXT. With the unknown residues encoded as UNK, the SO4 is a
// residue UNK at the end of the chain: the covalent structure is built, VAL 177 being then an interior residue.
// Usage: test_Molecular_covalent_structure_last_residue.exe data_dir

#include <SBL/CSB/Molecular_covalent_structure_instantiations.hpp>

#include <iostream>
#include <string>

typedef SBL::CSB::MCS_loader_biomols_HIT MCS_loader;

// The number of covalent structures built from the file, and whether the OXT of VAL 177 is embedded in the first one
static std::size_t load(const std::string &fname, bool hetatoms, bool residue_unknown, bool &has_OXT) {
    MCS_loader loader;
    loader.set_loaded_file_paths({fname});
    loader.set_loaded_hetatoms(hetatoms);
    loader.set_residue_unknown(residue_unknown);
    loader.load(false, std::cout);
    has_OXT = false;
    if (loader.get_molecular_covalent_structures().empty())
        return 0;
    const auto &mcs = loader.get_molecular_covalent_structures()[0];
    for (auto it = mcs.particles_begin(); it != mcs.particles_end(); ++it)
        if (mcs.get_graph()[*it].res_id == 177 && mcs.get_graph()[*it].atom_name == "OXT")
            has_OXT = true;
    return loader.get_molecular_covalent_structures().size();
}

int main(int argc, char *argv[]) {
    if (argc != 2) {
        std::cerr << "usage: " << argv[0] << " data_dir" << std::endl;
        return 1;
    }
    std::string data_dir = argv[1];
    if (data_dir.back() != '/')
        data_dir += '/';
    const std::string fname = data_dir + "test_last_residue_unknown.pdb";

    int failures = 0;
    bool has_OXT;

    // Without the hetero-atoms: the protein, VAL 177 being C-terminal
    if (load(fname, false, false, has_OXT) != 1 || !has_OXT) {
        std::cerr << "without hetero-atoms: one covalent structure with the OXT of VAL 177 expected" << std::endl;
        ++failures;
    }

    // With the hetero-atoms: the SO4, last residue of the chain A, cannot be built, and the file is skipped
    if (load(fname, true, false, has_OXT) != 0) {
        std::cerr << "with hetero-atoms: the file should be skipped (the SO4, last residue of the chain, cannot be built)" << std::endl;
        ++failures;
    }

    // With the hetero-atoms and the unknown residues encoded as UNK: a covalent structure is built, with the UNK as
    // last residue of the chain
    if (load(fname, true, true, has_OXT) != 1 || has_OXT) {
        std::cerr << "with hetero-atoms and --residue-unknown: one covalent structure, with VAL 177 as interior residue, expected" << std::endl;
        ++failures;
    }

    std::cout << (failures == 0 ? "all tests passed" : "FAILED") << std::endl;
    return failures == 0 ? 0 : 1;
}
