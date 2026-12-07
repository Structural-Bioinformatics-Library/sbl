// The programs sbl-energy-amber, sbl-energy-charmm and sbl-energy-BLN: the energy of each term of a force
// field (SBL::CSB::T_Force_field_Amber, T_Force_field_CHARMM or T_Force_field_BLN), for each conformation.
//
// - Amber and CHARMM: the covalent structure is that of the PDB file given by -s. The conformations are those
//   of the PDB files listed in the file given by -c, or else the structure itself. The Lennard-Jones and Coulomb
//   pairs are those closer than their thresholds -t (all the pairs by default): -t d for both, -t d1 d2 for
//   Lennard-Jones (d1) and Coulomb (d2).
// - BLN: the covalent structure is that of BLN69. The conformations are those of the file given by -C, one per
//   line: the number of coordinates (207), then the coordinates.
//
// Prints, for each conformation, `name value` lines: `conformation i` (from 0), with --counts the numbers of
// particles and of tuples of each term (n_particles, n_bonds...), then the energy of each term and the total,
// in kcal/mol, and with --time `time_total_ms t`: the time of one evaluation of the total energy, in
// milliseconds (the best of several runs, loading excluded).

#ifndef ENERGY_PROGRAM_HPP
#define ENERGY_PROGRAM_HPP

#include <algorithm>
#include <chrono>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

#include <boost/program_options.hpp>

#include <SBL/IO/PathFileToPaths.h>

struct Energy_program_options {
    std::string structure_fn;
    std::string confpdb_fn;
    std::string confpoints_fn;
    std::string ff_parameters_fn;
    double lennard_jones_threshold = 0; // -t, in angstroms (0: all the pairs)
    double coulomb_threshold = 0;
    bool counts = false;
    bool time = false;
    bool verbose = false;
};

// The force fields whose covalent structure is loaded from a PDB file (Amber, CHARMM), and not built (BLN)
template <class ForceField>
constexpr bool loads_structure = requires { typename ForceField::Covalent_structure_loader; };

// The option -t: the thresholds of the Lennard-Jones and Coulomb pairs, one value for both or two values
inline void add_thresholds_option(boost::program_options::options_description &description, std::vector<double> &thresholds) {
    description.add_options()("non-bonded-threshold,t", boost::program_options::value<std::vector<double>>(&thresholds)->multitoken(),
                              "Distance thresholds of the non-bonded pairs, in angstroms: -t d for the Lennard-Jones and Coulomb pairs, -t d1 d2 for "
                              "the Lennard-Jones (d1) and Coulomb (d2) pairs (default 0: all the pairs)");
}

// Sets the thresholds of the option -t; exits on more than two values
inline void set_thresholds(const std::vector<double> &thresholds, Energy_program_options &options) {
    if (thresholds.size() > 2) {
        std::cerr << "-t takes one threshold (Lennard-Jones and Coulomb) or two (Lennard-Jones, then Coulomb), not " << thresholds.size() << std::endl;
        std::exit(EXIT_FAILURE);
    }
    if (!thresholds.empty()) {
        options.lennard_jones_threshold = thresholds.front();
        options.coulomb_threshold = thresholds.back();
    }
}

template <class ForceField>
Energy_program_options parse_command_line(int argc, char *argv[]) {
    namespace po = boost::program_options;
    Energy_program_options options;
    bool help = false;
    std::vector<double> thresholds;

    po::options_description description("Options");
    description.add_options()("help,h", po::bool_switch(&help), "Print this help message");
    if constexpr (loads_structure<ForceField>) {
        description.add_options()("structure,s", po::value<std::string>(&options.structure_fn), "PDB file of the covalent structure, and of the conformation without -c");
        description.add_options()("conf-from-pdbs,c", po::value<std::string>(&options.confpdb_fn), "File listing the PDB files of the conformations (default: the structure itself)");
        add_thresholds_option(description, thresholds);
    } else {
        description.add_options()("conf-from-points,C", po::value<std::string>(&options.confpoints_fn), "File of the conformations, one per line: the number of coordinates, then the coordinates");
    }
    description.add_options()("ff", po::value<std::string>(&options.ff_parameters_fn), "XML file of the force field parameters");
    description.add_options()("counts", po::bool_switch(&options.counts), "Also print the numbers of particles and of tuples of each term");
    description.add_options()("time", po::bool_switch(&options.time), "Also print the time of one evaluation of the total energy, in milliseconds (best of several runs)");
    description.add_options()("verbose,v", po::bool_switch(&options.verbose), "Verbose mode");

    po::variables_map vm;
    po::store(po::parse_command_line(argc, argv, description), vm);
    po::notify(vm);
    set_thresholds(thresholds, options);

    const bool missing = options.ff_parameters_fn.empty() || (loads_structure<ForceField> ? options.structure_fn.empty() : options.confpoints_fn.empty());
    if (help || missing) {
        (help ? std::cout : std::cerr) << description << std::endl;
        std::exit(help ? EXIT_SUCCESS : EXIT_FAILURE);
    }
    return options;
}

// The number of tuples visited by the visitor
template <class Visitor, class ConformationType, class CovalentStructure>
long count_tuples(const std::vector<ConformationType> &Cs, const std::vector<CovalentStructure> &Ss) {
    long n = 0;
    Visitor().for_each(Cs, Ss, [](const auto &, const auto &, const auto &, long &out) { ++out; }, n);
    return n;
}

// The time of one call of f, in milliseconds: the best of the runs that fit in about one second, at least 3 and
// at most 100, after a first run (also timed)
template <class Function>
double best_time_ms(Function f) {
    const auto run = [&] {
        const auto start = std::chrono::steady_clock::now();
        f();
        return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - start).count();
    };
    double best = run();
    const int runs = std::clamp(static_cast<int>(1000. / std::max(best, 1e-3)), 3, 100);
    for (int k = 0; k < runs; k++)
        best = std::min(best, run());
    return best;
}

// The parameters of the force field, the covalent structure the energy works on, and the conformations. The
// energies take vectors of covalent structures and of conformations: here, one covalent structure
template <class ForceField>
struct Energy_program_system {
    typedef typename ForceField::Conformation Conformation;
    typedef typename ForceField::Covalent_structure Covalent_structure;

    typename ForceField::Potential_energy_parameters_loader parameters_loader;
    std::vector<Covalent_structure> Ss;
    unsigned n_particles = 0;
    // Keeps the molecular systems loaded from the PDB files, whose atoms are in the order of the conformations
    typename ForceField::Conformations_loader conformation_loader;
    std::vector<Conformation> conformations;
};

// Loads the system of the options: false, after a message, if nothing was loaded or if a conformation does not
// give one position to each particle
template <class ForceField>
bool load_system(const Energy_program_options &options, Energy_program_system<ForceField> &system) {
    typedef typename ForceField::Conformation Conformation;

    // Parameters: loaded before the covalent structure, whose parameters are built from them
    system.parameters_loader.set_file_name(options.ff_parameters_fn);
    ForceField::set_parameters(system.parameters_loader);
    system.parameters_loader.load(options.verbose);

    // The covalent structure, loaded or built, then the one the energy works on, with its parameters
    typename ForceField::Conformations_loader &conformation_loader = system.conformation_loader;
    if constexpr (loads_structure<ForceField>) {
        typename ForceField::Covalent_structure_loader structure_loader;
        structure_loader.set_loaded_file_paths({options.structure_fn});
        structure_loader.set_loaded_water(false);
        structure_loader.set_coarse_level(0);
        structure_loader.set_loaded_hydrogens(true);
        structure_loader.load(options.verbose, std::cout);
        if (structure_loader.get_molecular_covalent_structures().empty()) {
            std::cerr << options.structure_fn << ": no covalent structure built" << std::endl;
            return false;
        }
        const typename ForceField::Covalent_structure_base &S_base = structure_loader.get_molecular_covalent_structures()[0];
        system.n_particles = S_base.get_number_of_embedded_particles();
        system.Ss.emplace_back(S_base, system.parameters_loader);

        // Conformations: those of the PDB files listed after -c, or else the structure itself
        typename ForceField::Conformations_loader::Molecular_system_loader &ms_loader = conformation_loader.get_molecular_system_loader();
        if (!options.confpdb_fn.empty())
            ms_loader.set_loaded_file_paths(SBL::IO::path_file_to_paths(options.confpdb_fn));
        else
            ms_loader.set_loaded_file_paths({options.structure_fn});
        ms_loader.set_loaded_water(false);
        ms_loader.set_loaded_hydrogens(true);
    } else {
        typename ForceField::Covalent_structure_base S_base;
        typename ForceField::Covalent_structure_builder()(S_base);
        system.n_particles = S_base.get_number_of_embedded_particles();
        system.Ss.emplace_back(S_base, system.parameters_loader);
        conformation_loader.set_point_file_names({options.confpoints_fn});
    }
    conformation_loader.load(options.verbose, std::cout);

    // Checks (bug B11): something was loaded, and each conformation gives one position to each particle
    for (const std::vector<Conformation> &ensemble : conformation_loader.get_conformations())
        system.conformations.insert(system.conformations.end(), ensemble.begin(), ensemble.end());
    if (system.conformations.empty()) {
        std::cerr << "No conformation loaded" << std::endl;
        return false;
    }
    for (const Conformation &C : system.conformations)
        if (C.size() != 3 * system.n_particles) {
            std::cerr << "A conformation has " << C.size() / 3 << " particles, but the covalent structure " << system.n_particles;
            if constexpr (loads_structure<ForceField>)
                std::cerr << ": check the atom and residue names, and the TER records";
            std::cerr << std::endl;
            return false;
        }
    return true;
}

// The energy of the force field: Amber and CHARMM with the thresholds of the options, BLN with all the pairs
template <class ForceField>
typename ForceField::Molecular_potential_energy make_program_energy(const Energy_program_options &options) {
    if constexpr (loads_structure<ForceField>)
        return ForceField::make_energy(options.lennard_jones_threshold, options.coulomb_threshold);
    else
        return typename ForceField::Molecular_potential_energy();
}

// Prints the energy of each term, in the order of the force field, and the total, `name value` lines, in kcal/mol
template <class ForceField, class ConformationType, class CovalentStructure>
void print_energy_terms(const typename ForceField::Molecular_potential_energy &energy, const std::vector<ConformationType> &Cs,
                        const std::vector<CovalentStructure> &Ss) {
    double total = 0;
    energy.for_each_term(Cs, Ss, [&](const char *name, const auto &e) {
        std::cout << name << " " << ForceField::Unit_system_traits::value(e) << std::endl;
        total += ForceField::Unit_system_traits::value(e);
    });
    std::cout << "total " << total << std::endl;
}

template <class ForceField>
int run_energy_program(int argc, char *argv[]) {
    typedef typename ForceField::Conformation Conformation;
    typedef typename ForceField::Covalent_structure Covalent_structure;
    typedef typename ForceField::Unit_system_traits Unit_system_traits;

    const Energy_program_options options = parse_command_line<ForceField>(argc, argv);

    Energy_program_system<ForceField> system;
    if (!load_system(options, system))
        return EXIT_FAILURE;
    const std::vector<Covalent_structure> &Ss = system.Ss;
    const typename ForceField::Molecular_potential_energy energy = make_program_energy<ForceField>(options);

    std::cout << std::fixed << std::setprecision(6);
    for (std::size_t i = 0; i < system.conformations.size(); i++) {
        const std::vector<Conformation> Cs(1, system.conformations[i]);
        std::cout << "conformation " << i << std::endl;
        if (options.counts) {
            std::cout << "n_particles " << system.n_particles << std::endl;
            std::cout << "n_bonds " << count_tuples<SBL::CSB::T_Bonded_particles_visitor<Covalent_structure>>(Cs, Ss) << std::endl;
            std::cout << "n_angles " << count_tuples<SBL::CSB::T_Bond_angles_visitor<Covalent_structure>>(Cs, Ss) << std::endl;
            std::cout << "n_propers " << count_tuples<SBL::CSB::T_Dihedral_angles_visitor<Covalent_structure>>(Cs, Ss) << std::endl;
            std::cout << "n_impropers " << count_tuples<SBL::CSB::T_Improper_angles_visitor<Covalent_structure>>(Cs, Ss) << std::endl;
            std::cout << "n_cmap " << count_tuples<SBL::CSB::T_Cmap_pairs_visitor<Covalent_structure>>(Cs, Ss) << std::endl;
        }
        print_energy_terms<ForceField>(energy, Cs, Ss);
        if (options.time) {
            volatile double sink = 0; // keeps the evaluations from being optimized away
            std::cout << "time_total_ms " << best_time_ms([&] { sink = Unit_system_traits::value(energy(Cs, Ss)); }) << std::endl;
        }
    }
    return EXIT_SUCCESS;
}

#endif // ENERGY_PROGRAM_HPP
