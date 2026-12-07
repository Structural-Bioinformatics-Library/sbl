// Tests of get_sub_structure, through get_chain and get_molecule: the sub-structure of a chain holds the
// particles, bonds and linear positions of the chain only, and does not depend on the original structure.

#include <SBL/CSB/Molecular_covalent_structure_instantiations.hpp>

#include <iostream>
#include <map>
#include <memory>
#include <set>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

typedef SBL::CSB::MCS_loader_biomols_HIT MCS_loader;
typedef MCS_loader::Molecular_covalent_structure_builder::Molecular_covalent_structure Covalent_structure;
typedef Covalent_structure::Particle_rep Particle_rep;
typedef Covalent_structure::Particle_info Particle_info;

int n_failures = 0;

void check(bool b, const std::string &message) {
    std::cout << (b ? "ok      " : "FAILED  ") << message << std::endl;
    if (!b)
        ++n_failures;
}

// A particle info, as a comparable value: chain, residue number, insertion code, residue name, atom name
typedef std::tuple<char, int, char, std::string, std::string> Key;
Key key(const Particle_info &p) { return Key(p.chain_id, p.res_id, p.ins_code, p.res_name, p.atom_name); }

// The particles of S, by their info, with their linear position
std::map<Key, int> particles_of(const Covalent_structure &S) {
    std::map<Key, int> particles;
    for (auto v : boost::make_iterator_range(boost::vertices(S.get_graph())))
        particles.emplace(key(S.get_graph()[v]), S.get_particle_linearPosition(v));
    return particles;
}

// The bonds of S, as pairs of particle infos (in increasing order), with their type
std::map<std::pair<Key, Key>, int> bonds_of(const Covalent_structure &S) {
    std::map<std::pair<Key, Key>, int> bonds;
    for (auto e : boost::make_iterator_range(boost::edges(S.get_graph()))) {
        Key a = key(S.get_graph()[boost::source(e, S.get_graph())]), b = key(S.get_graph()[boost::target(e, S.get_graph())]);
        if (b < a)
            std::swap(a, b);
        bonds.emplace(std::make_pair(a, b), int(S.get_graph()[e]));
    }
    return bonds;
}

// Checks that the sub-structure S of the chain chain_id of the structure G is the restriction of G to the chain
void check_chain(const Covalent_structure &G, const Covalent_structure &S, char chain_id) {
    const std::string chain = std::string("chain ") + chain_id + ": ";

    // Particles: those of the chain, with their info
    std::map<Key, int> G_particles;
    for (const auto &[info, position] : particles_of(G))
        if (std::get<0>(info) == chain_id)
            G_particles.emplace(info, position);
    const std::map<Key, int> S_particles = particles_of(S);
    check(S_particles.size() == G_particles.size() && S.get_number_of_particles() == G_particles.size(), chain + "same particles as the chain");
    bool same_particles = S_particles.size() == G_particles.size();
    for (const auto &[info, position] : S_particles)
        same_particles = same_particles && G_particles.count(info);
    check(same_particles, chain + "same particle infos");

    // Linear positions: 0 ... n-1 for the embedded particles, in the order of the positions in G
    std::map<int, int> G_to_S;   // position in G -> position in S, embedded particles only
    bool embedding_kept = true;
    for (const auto &[info, position] : S_particles) {
        const int G_position = G_particles.count(info) ? G_particles.at(info) : -2;
        embedding_kept = embedding_kept && ((position < 0) == (G_position < 0));
        if (position >= 0)
            G_to_S.emplace(G_position, position);
    }
    check(embedding_kept, chain + "embedded particles are those of the chain");
    bool positions_ok = true;
    int expected = 0;
    for (const auto &[G_position, S_position] : G_to_S)
        positions_ok = positions_ok && S_position == expected++;
    check(positions_ok && std::size_t(expected) == S.get_number_of_embedded_particles(), chain + "linear positions 0 ... n-1, order of the chain kept");

    // Bonds: those of G between two particles of the chain, with their type
    std::map<std::pair<Key, Key>, int> G_bonds;
    for (const auto &[bond, type] : bonds_of(G))
        if (std::get<0>(bond.first) == chain_id && std::get<0>(bond.second) == chain_id)
            G_bonds.emplace(bond, type);
    check(bonds_of(S) == G_bonds, chain + "same bonds and bond types as the chain (" + std::to_string(G_bonds.size()) + ")");

    // P7: no particle of another chain is found in S, by its info or by its serial number
    bool other_found = false, other_serial_found = false;
    for (auto v : boost::make_iterator_range(boost::vertices(G.get_graph()))) {
        const Particle_info &info = G.get_graph()[v];
        if (info.chain_id == chain_id)
            continue;
        other_found = other_found || S.find_particle(info).first;
        if (info.atom != nullptr) {
            try {
                S.get_atom_serial_number_particle(info.atom->atom_serial_number());
                other_serial_found = true;
            } catch (const std::out_of_range &) {
            }
        }
    }
    check(!other_found, chain + "no particle of another chain found by find_particle");
    check(!other_serial_found, chain + "no serial number of another chain");

    // The particles of S are found by their info and by their serial number, at themselves
    bool found_at_self = true;
    for (auto v : boost::make_iterator_range(boost::vertices(S.get_graph()))) {
        const std::pair<bool, Particle_rep> f = S.find_particle(S.get_graph()[v]);
        found_at_self = found_at_self && f.first && f.second == v;
        if (S.get_graph()[v].atom != nullptr && S.is_embedded(v))
            found_at_self = found_at_self && S.get_atom_serial_number_particle(S.get_graph()[v].atom->atom_serial_number()) == v;
    }
    check(found_at_self, chain + "each particle found at itself (info and serial number)");
}

int main(int argc, char *argv[]) {
    if (argc != 2) {
        std::cerr << "Usage: " << argv[0] << " data_directory" << std::endl;
        return 1;
    }
    std::string data_dir = argv[1];
    if (data_dir.back() != '/')
        data_dir += '/';

    std::unique_ptr<MCS_loader> loader = std::make_unique<MCS_loader>();
    loader->set_loaded_file_paths({data_dir + "1vfb.cif.gz"});
    loader->set_loaded_hydrogens(true);
    loader->set_loaded_water(false);
    loader->set_coarse_level(0);
    if (!loader->load(0, std::cout) || loader->get_molecular_covalent_structures().size() != 1) {
        std::cerr << "1vfb.cif.gz: no covalent structure" << std::endl;
        return 1;
    }
    Covalent_structure &G = loader->get_molecular_covalent_structures()[0];

    // Each chain
    std::set<char> chain_ids;
    for (auto v : boost::make_iterator_range(boost::vertices(G.get_graph())))
        chain_ids.insert(G.get_graph()[v].chain_id);
    check(chain_ids == std::set<char>{'A', 'B', 'C'}, "1vfb has the chains A, B and C");
    std::map<char, Covalent_structure> chains;
    for (char c : chain_ids)
        G.get_chain(c, chains[c]);
    for (char c : chain_ids)
        check_chain(G, chains.at(c), c);

    // The versions returning the structure give the same structures
    for (char c : chain_ids) {
        const Covalent_structure C = G.get_chain(c);
        check(particles_of(C) == particles_of(chains.at(c)) && bonds_of(C) == bonds_of(chains.at(c)),
              std::string("chain ") + c + ": get_chain(c) == get_chain(c, S)");
    }

    // The sub-structure of a sub-structure: the molecules of a chain (as Linear_polymer_representation does)
    Covalent_structure &A = chains.at('A');
    std::vector<Particle_rep> molecules;
    A.get_molecules(std::back_inserter(molecules));
    std::size_t n_in_molecules = 0;
    for (Particle_rep m : molecules) {
        std::vector<Particle_rep> particles;
        A.get_particles_in_molecule(m, std::back_inserter(particles));
        Covalent_structure M;
        A.get_molecule(m, M);
        n_in_molecules += M.get_number_of_particles();
        check(M.get_number_of_particles() == particles.size(), "molecule of chain A: as many particles as the connected component");
        const Covalent_structure M_value = A.get_molecule(m);
        const Covalent_structure M_range = A.get_sub_structure(particles.begin(), particles.end());
        check(particles_of(M_value) == particles_of(M) && bonds_of(M_value) == bonds_of(M) && particles_of(M_range) == particles_of(M) && bonds_of(M_range) == bonds_of(M),
              "molecule of chain A: get_molecule(m) == get_sub_structure(range) == get_molecule(m, S)");
    }
    check(n_in_molecules == A.get_number_of_particles(), "molecules of chain A cover the chain");

    // Independence: changing, then destroying, the original structure does not change the sub-structures
    const std::map<Key, int> A_particles = particles_of(A);
    const std::map<std::pair<Key, Key>, int> A_bonds = bonds_of(A);
    for (auto v : boost::make_iterator_range(boost::vertices(G.get_graph())))
        G.get_graph()[v].atom_name = "XX";
    check(particles_of(A) == A_particles, "chain A unchanged when the original structure changes");
    loader.reset();
    check(particles_of(A) == A_particles && bonds_of(A) == A_bonds, "chain A unchanged when the original structure is destroyed");

    // A copy of a sub-structure is a sub-structure as well
    const Covalent_structure A_copy = A;
    check(particles_of(A_copy) == A_particles && bonds_of(A_copy) == A_bonds, "copy of chain A");

    std::cout << (n_failures == 0 ? "All tests passed" : std::to_string(n_failures) + " test(s) failed") << std::endl;
    return n_failures == 0 ? 0 : 1;
}
