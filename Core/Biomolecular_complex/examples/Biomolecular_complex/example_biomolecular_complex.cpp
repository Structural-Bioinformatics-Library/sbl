#include <algorithm>
#include <iostream>
#include <map>
#include <vector>

#include <SBL/CSB/Biomolecular_complex_instantiations.hpp>

// The number of residues of a chain, and its first and last residues
template <class Chain>
void print_residues(const Chain &chain) {
    // The residue iterators are forward only: no std::prev(chain.residues_end()), the last residue is reached forward
    auto first = chain.residues_begin(), last = first;
    for (auto it = first; it != chain.residues_end(); ++it)
        last = it;
    std::cout << chain.get_number_of_residues() << " residues, " << first->residue_name() << first->residue_sequence_number() << " ... "
              << last->residue_name() << last->residue_sequence_number();
}

// usage: example_biomolecular_complex.exe structure.pdb
// The complex of a PDB or mmCIF file: its molecules, their chains (polypeptide or polynucleotide), and the particles
// of each chain.
int main(int argc, char *argv[]) {
    if (argc < 2) {
        std::cerr << "usage: " << argv[0] << " structure.pdb" << std::endl;
        return 1;
    }

    //! [loading]
    // A ready-to-use complex and loader of the instantiations (lineage HIT, no force field)
    typedef SBL::CSB::Biomolecular_complex_HIT Complex;
    typedef SBL::CSB::Biomolecular_complex_loader_HIT Complex_loader;
    Complex_loader loader;
    loader.get_molecular_covalent_structure_loader().set_loaded_file_paths({argv[1]});
    if (!loader.load(false, std::cout))
        return 1;
    const Complex &complex = loader.get_biomolecular_complexes().at(0);
    //! [loading]

    //! [molecules]
    std::cout << complex.get_molecules().size() << " molecule(s)" << std::endl;
    for (std::size_t i = 0; i < complex.get_molecules().size(); i++) {
        const Complex::Molecule &molecule = complex.get_molecules()[i];
        std::cout << "molecule " << i << ": chain(s) ";
        for (char c : molecule.get_chains())
            std::cout << c;
        std::cout << ", " << molecule.get_covalent_structure().get_number_of_embedded_particles() << " particles" << std::endl;
        //! [molecules]

        //! [chains]
        // The chains of the molecule: the type of each chain is recorded in the covalent structure of the molecule
        for (char c : molecule.get_chains()) {
            const SBL::CSB::MCS_type type = molecule.get_covalent_structure().get_type(c);
            if (type == SBL::CSB::BUILD_PROTEIN) {
                const auto &chain = molecule.get_proteins().front()->get_chain(c);
                std::cout << "  polypeptide chain " << c << ": ";
                print_residues(chain);
                const auto second = std::next(chain.residues_begin());
                std::cout << ", phi/psi of the 2nd residue (rad) " << chain.get_phi_angle(*second).second << " " << chain.get_psi_angle(*second).second << std::endl;
            } else if (type == SBL::CSB::BUILD_NA) {
                const auto &chain = molecule.get_nucleic_acids().front()->get_chain(c);
                std::cout << "  polynucleotide chain " << c << ": ";
                print_residues(chain);
                std::cout << std::endl;
            }
        }
        //! [chains]

        //! [particles]
        // The particles of each chain, in the conformation of the molecule: the vertex v of the covalent structure
        // of the molecule is at the position p of its conformation (coordinates 3p, 3p+1, 3p+2)
        const Complex::Molecular_covalent_structure &S = molecule.get_covalent_structure();
        const Complex::Conformation &C = complex.get_conformation()[i];
        std::map<char, std::vector<int>> chain_positions;
        for (auto v : boost::make_iterator_range(boost::vertices(S.get_graph())))
            if (S.is_embedded(v))
                chain_positions[S.get_graph()[v].chain_id].push_back(S.get_particle_linearPosition(v));
        for (const auto &[c, positions] : chain_positions) {
            const int p = *std::min_element(positions.begin(), positions.end());
            std::cout << "  chain " << c << ": " << positions.size() << " particles, the first one at " << C[3 * p] << " " << C[3 * p + 1] << " " << C[3 * p + 2] << std::endl;
        }
        //! [particles]
    }
    return 0;
}
