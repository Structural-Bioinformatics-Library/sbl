//! \sbl_add_program_to_Applications{sbl-biomolecular-complex-info.exe, Loads PDB or mmCIF files and prints statistics about their complexes and molecules and about the polypeptide and polynucleotide chains of these molecules\, and their potential energies with a force field, Biomolecular_complex}

#include <iostream>
#include <cmath>
#include <map>
#include <set>
#include <string>
#include <vector>

// The complexes, their loader and the protein / nucleic acid representations
#include <SBL/CSB/Biomolecular_complex_instantiations.hpp>
#include <SBL/CSB/Force_field_Amber.hpp>
#include <SBL/IO/Biomolecular_complex_energy_XML_writer.hpp>

//! [types]
typedef SBL::CSB::Protein_representation_HIT Protein_representation;
typedef typename Protein_representation::Polypeptide_chain Polypeptide_chain;

typedef SBL::CSB::Nucleic_acid_representation_HIT Nucleic_acid_representation;
typedef typename Nucleic_acid_representation::Polynucleotide_chain Polynucleotide_chain;

// Without force field: the predefined loader
typedef SBL::CSB::Biomolecular_complex_loader_HIT Biomolecular_complex_loader;

// With the force field Amber, for the potential energies
typedef SBL::CSB::T_Force_field_Amber<double> Force_field;
typedef SBL::CSB::T_Biomolecular_complex<Protein_representation, Nucleic_acid_representation, Force_field> Biomolecular_complex_with_energy;
typedef SBL::IO::T_Biomolecular_complex_loader<Biomolecular_complex_with_energy, SBL::CSB::MCS_loader_biomols_HIT> Biomolecular_complex_loader_with_energy;
//! [types]

// The options of the program, besides those of the loader
struct Program_options {
    bool write_energy_xml = false; // --energy-xml
    std::string directory_output;  // --directory-output
    std::string output_prefix;     // --output-prefix
};

template <class Loader>
void parse_command_line(int argc, char *argv[], Loader &loader, Program_options &options) {
    boost::program_options::options_description description("Options");

    bool help = false;

    description.add_options()("help,h", boost::program_options::bool_switch(&help)->implicit_value(true)->default_value(false), "Print this help message")
        ("energy-xml", boost::program_options::bool_switch(&options.write_energy_xml)->default_value(false),
         "With a force field: writes the energy of each complex, term by term, of the complex, of each molecule and of each pair of molecules, "
         "in the XML file <prefix>-potential-energy-<chains of each molecule, separated by ->.xml (e.g. 1vfb-potential-energy-AB-C.xml)")
        ("directory-output,d", boost::program_options::value<std::string>(&options.directory_output)->default_value("."),
         "Directory of the output files (created if needed)")
        ("output-prefix", boost::program_options::value<std::string>(&options.output_prefix)->default_value(""),
         "Prefix of the output files (default: the name of the file of the complex without extension, or those of its files joined by _)");

    description.add(loader.add_options());

    boost::program_options::variables_map vm;
    boost::program_options::store(boost::program_options::parse_command_line(argc, argv, description), vm);
    boost::program_options::notify(vm);

    if (argc == 1 || help) {
        std::cout << description << std::endl;
        exit(EXIT_SUCCESS);
    }
}

// The loading of the program, in C++: the same choices as its options. Not called.
[[maybe_unused]] static void loading_variants(Biomolecular_complex_loader &loader) {
    //! [loading-variants]
    // One file, some of its chains (--load-chains A,B,C)
    loader.get_molecular_covalent_structure_loader().set_loaded_file_paths({"1vfb.pdb"});
    loader.get_molecular_covalent_structure_loader().set_loaded_chains({{"A", "B", "C"}});

    // One file: the chains A and B form one molecule, without covalent bond between them (--molecules AB,C)
    loader.set_molecules({"AB", "C"});

    // Two files: one complex of the molecules of both (default), or one complex per file (--complex-per-file)
    loader.get_molecular_covalent_structure_loader().set_loaded_file_paths({"receptor.pdb", "ligand.pdb"});
    loader.set_molecules({});
    loader.set_complex_per_file(true);
    //! [loading-variants]
}

// The chains of a molecule, by identifier (hence in increasing order)
struct Molecule_chains {
    std::map<char, Polypeptide_chain *> polypeptides;
    std::map<char, Polynucleotide_chain *> polynucleotides;
};

//! [chains]
template <class Molecule>
Molecule_chains get_chains(const Molecule &molecule) {
    Molecule_chains chains;
    for (const auto &prot : molecule.get_proteins())
        for (auto it = prot->chains_begin(); it != prot->chains_end(); it++)
            chains.polypeptides[it->first] = &it->second;
    for (const auto &na : molecule.get_nucleic_acids())
        for (auto it = na->chains_begin(); it != na->chains_end(); it++)
            chains.polynucleotides[it->first] = &it->second;
    return chains;
}
//! [chains]

// Counts common to polypeptide and polynucleotide chains: connected components, residues, particles,
// atoms of each element, residues of each type, and the temperature factors
template <class Chain>
void stats_chain_counts(Chain &P) {
    std::cout << "-- Number of connected components: " << P.get_number_of_components() << std::endl;
    std::cout << "-- Number of residues: " << P.get_number_of_residues() << std::endl;
    std::cout << "-- Number of embedded particles: " << P.get_number_of_embedded_particles() << std::endl;

    double min_B = 0, max_B = 0, ave_B = 0;
    std::map<std::string, std::size_t> elements;
    for (auto it = P.atoms_begin(); it != P.atoms_end(); it++) {
        if ((*it).is_hetatm())
            std::cout << "-- -- HETATM: " << SBL::PDB::get_atom_pdb_reduced_format(*it) << std::endl;
        elements[(*it).element()]++;

        const double B = (*it).temperature_factor();
        if (it == P.atoms_begin()) {
            min_B = B;
            max_B = B;
        } else {
            max_B = std::max(max_B, B);
            min_B = std::min(min_B, B);
        }
        ave_B += B;
    }
    ave_B /= P.get_number_of_embedded_particles();

    std::cout << "-- Number of atoms of each element:" << std::endl;
    for (const auto &e : elements)
        std::cout << "-- -- " << e.first << ": " << e.second << std::endl;
    std::cout << "-- Temperature factors (min / max / average): " << min_B << " " << max_B << " " << ave_B << std::endl;

    std::map<std::string, std::size_t> res_names;
    for (auto it = P.residues_begin(); it != P.residues_end(); it++)
        res_names[it->residue_name()]++;
    std::cout << "-- Number of residues of each type:" << std::endl;
    for (const auto &r : res_names)
        std::cout << "-- -- " << r.first << ": " << r.second << std::endl;
}

// The numbers of CA, C and N atoms in a range of backbone atoms
template <class Backbone_iterator>
std::string backbone_counts(Backbone_iterator begin, Backbone_iterator end) {
    std::size_t num_ca = 0, num_c = 0, num_n = 0;
    for (Backbone_iterator it = begin; it != end; it++) {
        const std::string atom_name = (*it).atom_name();
        if (atom_name == "CA")
            num_ca++;
        else if (atom_name == "C")
            num_c++;
        else if (atom_name == "N")
            num_n++;
    }
    return std::to_string(num_ca) + " CA, " + std::to_string(num_c) + " C, " + std::to_string(num_n) + " N";
}

// The sequence number of a residue, followed by its insertion code if any
template <class Residue>
std::string resid(const Residue &res) {
    std::string s = std::to_string(res.residue_sequence_number());
    const char code = res.insertion_code();
    if (code != ' ' && code != '\0')
        s += code;
    return s;
}

void stats_polypeptide_chain(Polypeptide_chain &P) {
    std::cout << std::endl
              << "Statistics over polypeptide chain " << P.get_chain_id() << std::endl;
    stats_chain_counts(P);

    // Backbone atoms, of the chain and of each of its connected components
    std::cout << "-- Backbone between resids " << resid(P.get_first_residue()) << " and " << resid(P.get_last_residue()) << ": "
              << backbone_counts(P.backbone_begin(), P.backbone_end()) << std::endl;
    if (P.get_number_of_components() > 1)
        for (std::size_t i = 0; i < P.get_number_of_components(); i++)
            std::cout << "-- -- Component between resids " << resid(P.get_first_residue(i)) << " and " << resid(P.get_last_residue(i)) << ": "
                      << backbone_counts(P.backbone_begin(i), P.backbone_end(i)) << std::endl;

    // Geometric statistics
    double x = 0, y = 0, z = 0, num_calphas = 0;
    for (Polypeptide_chain::Calpha_iterator it = P.calphas_begin(); it != P.calphas_end(); it++) {
        x += P.get_x(*it);
        y += P.get_y(*it);
        z += P.get_z(*it);
        num_calphas++;
    }
    std::cout << "-- Centroid of the CA: (" << x / num_calphas << ", " << y / num_calphas << ", " << z / num_calphas << ")" << std::endl;
    const Polypeptide_chain::Point_3 com = P.compute_heavy_atoms_center_of_mass();
    std::cout << "-- Center of mass of the heavy atoms: (" << com.x() << ", " << com.y() << ", " << com.z() << ")" << std::endl;

    double mean_length = 0, num_bonds = 0;
    for (Polypeptide_chain::Bond_iterator it = P.bonds_begin(); it != P.bonds_end(); it++) {
        mean_length += (*it).get_bond_length();
        num_bonds++;
    }
    std::cout << "-- Mean bond length: " << mean_length / num_bonds << std::endl;
}

void stats_polynucleotide_chain(Polynucleotide_chain &P) {
    std::cout << std::endl
              << "Statistics over polynucleotide chain " << P.get_chain_id() << std::endl;
    stats_chain_counts(P);
}

// The potential energies of a complex: that of each molecule, between each pair of molecules, and of the complex; the
// gradient of the energy of the complex on each molecule
template <class Complex>
void print_energies(const Complex &complex) {
    //! [energies]
    const std::size_t n = complex.get_molecules().size();
    std::cout << std::endl
              << "Potential energies of the complex " << complex.get_name() << " (kcal/mol)" << std::endl;
    double sum = 0;
    for (std::size_t i = 0; i < n; i++) {
        const double e = complex.intra_molecular_energy(i);
        std::cout << "-- Molecule " << i << ": " << e << std::endl;
        sum += e;
    }
    for (std::size_t i = 0; i < n; i++)
        for (std::size_t j = i + 1; j < n; j++) {
            const double e = complex.inter_molecular_energy(i, j);
            std::cout << "-- Between the molecules " << i << " and " << j << ": " << e << std::endl;
            sum += e;
        }
    std::cout << "-- Complex: " << complex.energy() << " (sum of the above: " << sum << ")" << std::endl;
    //! [energies]

    //! [gradients]
    // The energy in a given conformation, one per molecule (here, that of the complex), and its gradients
    const std::vector<typename Complex::Conformation> conformations = complex.get_conformation();
    typename Complex::Gradients gradients;
    complex.energy(conformations, gradients);
    for (std::size_t i = 0; i < n; i++) {
        double norm = 0;
        for (double g : gradients[i])
            norm += g * g;
        std::cout << "-- |Gradient| on the molecule " << i << ": " << std::sqrt(norm) << " kcal/mol/A" << std::endl;
    }
    //! [gradients]
}

// The energies of each complex in an XML file. Two complexes of the same file name (e.g. same --output-prefix and same
// chains): the index of the complex is appended to the prefix of the second one
template <class Loader>
void write_energies(const Loader &loader, const Program_options &options) {
    //! [energy-xml]
    typedef SBL::IO::T_Biomolecular_complex_energy_XML_writer<typename Loader::Biomolecular_complex> Writer;
    const std::string force_field = Loader::Biomolecular_complex::Force_field::Potential_energy_parameters_loader::get_file_name();
    std::set<std::string> file_names;
    for (std::size_t k = 0; k < loader.get_biomolecular_complexes().size(); k++) {
        const auto &complex = loader.get_biomolecular_complexes()[k];
        std::string prefix = options.output_prefix.empty() ? Writer::get_default_prefix(complex) : options.output_prefix;
        if (file_names.count(Writer::get_file_name(complex, prefix)))
            prefix += "-" + std::to_string(k);
        file_names.insert(Writer::get_file_name(complex, prefix));
        std::cout << "Potential energy of the complex " << complex.get_name() << " written to "
                  << Writer::write(complex, options.directory_output, prefix, force_field) << std::endl;
    }
    //! [energy-xml]
}

template <class Loader>
int run(int argc, char *argv[]) {
    //! [loading]
    Loader loader;
    Program_options options;
    parse_command_line(argc, argv, loader, options);
    if (!loader.load(false, std::cout))
        return EXIT_FAILURE;
    //! [loading]

    if constexpr (!Loader::Biomolecular_complex::has_force_field)
        if (options.write_energy_xml) {
            std::cerr << "--energy-xml needs a force field (--ff-parameters-filename)" << std::endl;
            return EXIT_FAILURE;
        }

    // Summary: the molecules of each complex, and the chains of each molecule
    //! [molecules]
    for (const auto &complex : loader.get_biomolecular_complexes()) {
        std::cout << std::endl
                  << "Complex " << complex.get_name() << ": " << complex.get_molecules().size() << " molecule(s)" << std::endl;
        for (std::size_t i = 0; i < complex.get_molecules().size(); i++) {
            const auto &molecule = complex.get_molecules()[i];
            const Molecule_chains chains = get_chains(molecule);
            std::cout << "-- Molecule " << i << ": " << molecule.get_chains().size() << " chain(s), "
                      << molecule.get_covalent_structure().get_number_of_embedded_particles() << " embedded particles" << std::endl;
            for (char c : molecule.get_chains()) {
                std::cout << "-- -- Chain " << c << ": ";
                if (chains.polypeptides.count(c)) {
                    Polypeptide_chain &P = *chains.polypeptides.at(c);
                    std::cout << "polypeptide, " << P.get_number_of_residues() << " residues, " << P.get_number_of_embedded_particles() << " embedded particles";
                } else if (chains.polynucleotides.count(c)) {
                    Polynucleotide_chain &P = *chains.polynucleotides.at(c);
                    std::cout << "polynucleotide, " << P.get_number_of_residues() << " residues, " << P.get_number_of_embedded_particles() << " embedded particles";
                } else
                    std::cout << "neither a polypeptide nor a polynucleotide";
                std::cout << std::endl;
            }
        }
    }
    //! [molecules]

    // The potential energies, with a force field
    if constexpr (Loader::Biomolecular_complex::has_force_field) {
        for (const auto &complex : loader.get_biomolecular_complexes())
            print_energies(complex);
        if (options.write_energy_xml)
            write_energies(loader, options);
    }

    // Statistics over each chain
    //! [chain-statistics]
    for (const auto &complex : loader.get_biomolecular_complexes())
        for (const auto &molecule : complex.get_molecules()) {
            const Molecule_chains chains = get_chains(molecule);
            for (const auto &p : chains.polypeptides)
                stats_polypeptide_chain(*p.second);
            for (const auto &p : chains.polynucleotides)
                stats_polynucleotide_chain(*p.second);
        }
    //! [chain-statistics]

    return EXIT_SUCCESS;
}

// With the option --ff-parameters-filename, the complexes have the force field Amber and their energies are printed.
// The help lists all the options, those of the force field included.
int main(int argc, char *argv[]) {
    bool with_energy = argc == 1;
    for (int i = 1; i < argc; i++) {
        const std::string arg = argv[i];
        if (arg.rfind("--ff-parameters-filename", 0) == 0 || arg == "--help" || arg == "-h")
            with_energy = true;
    }
    return with_energy ? run<Biomolecular_complex_loader_with_energy>(argc, argv) : run<Biomolecular_complex_loader>(argc, argv);
}
