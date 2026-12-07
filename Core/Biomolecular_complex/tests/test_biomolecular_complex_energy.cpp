// The potential energy of a T_Biomolecular_complex (one parameterized covalent structure per molecule) against that
// of sbl-energy-amber and sbl-energy-charmm (one parameterized covalent structure for the whole file, conformation of the conformation loader):
// the molecules, their coordinates, and the bonded, non-bonded and total energies and the gradients. Also a complex
// of two files (ala5-dimer.pdb split in two files) against the complex of the single file.
//
// Usage: test_biomolecular_complex_energy.exe complex_data_dir energy_data_dir amber|amber-non-bonded|charmm
//   complex_data_dir: Core/Biomolecular_complex/data (2lyz-two-chains.pdb: lysozyme with its residues 65-129 in a
//                     chain B, 3 of its 4 disulfide bonds linking the two chains; ala5-dimer-X.pdb and
//                     ala5-dimer-Y-as-X-two-models.pdb: the chains X and Y of ala5-dimer.pdb, Y renamed X, its
//                     model 2 translated by 3 A)
//   energy_data_dir:  Core/Molecular_potential_energy/data (pdb/ala5.pdb, pdb/ala5-dimer.pdb, the force fields in force-fields/)

#include <SBL/CSB/Protein_representation_instantiations.hpp>
#include <SBL/CSB/Nucleic_acid_representation_instantiations.hpp>
#include <SBL/CSB/Biomolecular_complex.hpp>
#include <SBL/IO/Biomolecular_complex_loader.hpp>

#include <SBL/CSB/Force_field_Amber.hpp>
#include <SBL/CSB/Force_field_Amber_non_bonded.hpp>
#include <SBL/CSB/Force_field_CHARMM.hpp>

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <map>
#include <memory>
#include <set>
#include <sstream>
#include <string>
#include <vector>

static int n_failures = 0;

void check(bool ok, const std::string &what) {
    std::cout << (ok ? "ok      " : "FAILED  ") << what << std::endl;
    if (!ok)
        ++n_failures;
}

void check_value(const std::string &what, double v, double reference) {
    const bool ok = std::abs(v - reference) <= 1e-9 * std::max(1.0, std::abs(reference));
    std::cout << (ok ? "ok      " : "FAILED  ") << std::left << std::setw(48) << what << std::right << std::setprecision(12)
              << std::setw(24) << v << std::setw(24) << reference << std::endl;
    if (!ok)
        ++n_failures;
}

template <class ForceField>
struct Test {
    typedef typename ForceField::Conformation Conformation;
    typedef typename ForceField::Covalent_structure Covalent_structure;
    typedef typename ForceField::Covalent_structure_base Covalent_structure_base;
    typedef typename ForceField::Molecular_potential_energy Energy;
    typedef typename Energy::Molar_energy_gradients Molar_energy_gradients;
    typedef std::vector<std::vector<double>> Gradients;

    typedef SBL::CSB::T_Biomolecular_complex<SBL::CSB::Protein_representation_HIT, SBL::CSB::Nucleic_acid_representation_HIT, ForceField> Complex;
    typedef SBL::IO::T_Biomolecular_complex_loader<Complex, SBL::CSB::MCS_loader_biomols_HIT> Complex_loader;

    static double value(const auto &q) { return ForceField::Unit_system_traits::value(q); }

    // The reference, as sbl-energy-amber and sbl-energy-charmm: the parameterized structure of the whole file, the conformation of the
    // conformation loader; also the number of embedded particles of the file
    static void load_reference(const std::string &pdb, const std::string &ff_file, std::vector<Covalent_structure> &S_ref,
                               std::vector<Conformation> &C_ref, std::size_t &n_embedded) {
        typename ForceField::Potential_energy_parameters_loader parameters_loader;
        parameters_loader.set_file_name(ff_file);
        ForceField::set_parameters(parameters_loader);
        parameters_loader.load(0);

        typename ForceField::Covalent_structure_loader structure_loader;
        structure_loader.set_loaded_file_paths({pdb});
        structure_loader.set_loaded_water(false);
        structure_loader.set_coarse_level(0);
        structure_loader.set_loaded_hydrogens(true);
        structure_loader.load(0, std::cout);
        const Covalent_structure_base &S_base = structure_loader.get_molecular_covalent_structures().at(0);
        S_ref.assign(1, Covalent_structure(S_base, parameters_loader));
        n_embedded = S_base.get_number_of_embedded_particles();

        typename ForceField::Conformations_loader conformation_loader;
        conformation_loader.get_molecular_system_loader().set_loaded_file_paths({pdb});
        conformation_loader.get_molecular_system_loader().set_loaded_water(false);
        conformation_loader.get_molecular_system_loader().set_loaded_hydrogens(true);
        conformation_loader.load(0, std::cout);
        C_ref.assign(1, conformation_loader.get_conformations().at(0).at(0));
        check(C_ref[0].size() == 3 * n_embedded, "reference: one position per embedded particle");
    }

    // The energy of the force field with a threshold for the Lennard-Jones and Coulomb pairs (0: all the pairs)
    static Energy energy_with_threshold(double threshold) {
        return ForceField::make_energy(threshold, threshold);
    }

    // The energy terms of the complex: each against that of the reference energy (whole file), their sums against the
    // energies, and each term of the complex against the sum of those of the molecules and of the pairs of molecules
    static void check_energy_terms(const Complex &complex, const Energy &reference, const std::vector<Conformation> &C_ref,
                                   const std::vector<Covalent_structure> &S_ref, const std::string &with) {
        typedef typename Complex::Energy_terms Energy_terms;
        auto names = [](const Energy_terms &terms) {
            std::vector<std::string> v;
            for (const auto &t : terms)
                v.push_back(t.first);
            return v;
        };
        auto sum = [](const Energy_terms &terms) {
            double e = 0;
            for (const auto &t : terms)
                e += t.second;
            return e;
        };

        const Energy_terms terms = complex.energy_terms();
        Energy_terms reference_terms;
        reference.for_each_term(C_ref, S_ref, [&](const char *name, const auto &e) { reference_terms.emplace_back(name, value(e)); });
        check(names(terms) == names(reference_terms), "energy terms: the names of the reference" + with);
        for (std::size_t k = 0; k < std::min(terms.size(), reference_terms.size()); k++)
            check_value("energy term " + terms[k].first + " = reference" + with, terms[k].second, reference_terms[k].second);
        check_value("sum of the energy terms = energy" + with, sum(terms), complex.energy());

        std::map<std::string, double> sum_by_name;
        const std::size_t n = complex.get_molecules().size();
        for (std::size_t i = 0; i < n; i++) {
            const Energy_terms intra = complex.intra_molecular_energy_terms(i);
            check(names(intra) == names(terms), "intra-molecular energy terms of molecule " + std::to_string(i) + ": the names of the complex" + with);
            check_value("sum of the intra-molecular energy terms of molecule " + std::to_string(i) + " = intra-molecular energy" + with, sum(intra), complex.intra_molecular_energy(i));
            for (const auto &t : intra)
                sum_by_name[t.first] += t.second;
            for (std::size_t j = i + 1; j < n; j++) {
                const Energy_terms inter = complex.inter_molecular_energy_terms(i, j);
                check(names(inter) == std::vector<std::string>{"lennard_jones", "coulomb"}, "inter-molecular energy terms: lennard_jones, coulomb" + with);
                check_value("sum of the inter-molecular energy terms " + std::to_string(i) + "-" + std::to_string(j) + " = inter-molecular energy" + with, sum(inter),
                            complex.inter_molecular_energy(i, j));
                for (const auto &t : inter)
                    sum_by_name[t.first] += t.second;
            }
        }
        for (const auto &t : terms)
            check_value("energy term " + t.first + " = sum over the molecules and the pairs" + with, sum_by_name[t.first], t.second);
    }

    static std::string scientific(double x) {
        std::ostringstream out;
        out << std::scientific << std::setprecision(2) << x;
        return out.str();
    }

    static bool close(double v, double w) { return std::abs(v - w) <= 1e-9 * std::max(1.0, std::abs(w)); }

    static void set_zero(const Gradients &like, Gradients &G) {
        G.resize(like.size());
        for (std::size_t i = 0; i < like.size(); i++)
            G[i].assign(like[i].size(), 0.);
    }

    static void add(const Gradients &G, Gradients &sum) {
        for (std::size_t i = 0; i < G.size(); i++)
            for (std::size_t p = 0; p < G[i].size(); p++)
                sum[i][p] += G[i][p];
    }

    static double max_abs(const Gradients &G) {
        double m = 0;
        for (const auto &g : G)
            for (double x : g)
                m = std::max(m, std::abs(x));
        return m;
    }

    static double max_difference_of(const Gradients &G, const Gradients &H) {
        if (G.size() != H.size())
            return 1e300;
        double m = 0;
        for (std::size_t i = 0; i < G.size(); i++) {
            if (G[i].size() != H[i].size())
                return 1e300;
            for (std::size_t p = 0; p < G[i].size(); p++)
                m = std::max(m, std::abs(G[i][p] - H[i][p]));
        }
        return m;
    }

    // The gradients of energy_and_gradients at the conformation 0 of the complex, against central differences of
    // energy (step 1e-5 A): all the molecules, those not involved having 0 gradients
    template <class EnergyAndGradients, class EnergyOnly>
    static void check_numerical_gradient(const Complex &complex, const std::string &what, const EnergyAndGradients &energy_and_gradients, const EnergyOnly &energy) {
        std::vector<Conformation> C = complex.get_conformation();
        Gradients G, N;
        energy_and_gradients(C, G);
        set_zero(G, N);
        const double h = 1e-5;
        for (std::size_t i = 0; i < C.size(); i++)
            for (std::size_t p = 0; p < C[i].size(); p++) {
                const double x = C[i][p];
                C[i][p] = x + h;
                const double e_plus = energy(C);
                C[i][p] = x - h;
                const double e_minus = energy(C);
                C[i][p] = x;
                N[i][p] = (e_plus - e_minus) / (2 * h);
            }
        const double difference = max_difference_of(G, N);
        check(difference <= 1e-4 * std::max(1.0, max_abs(N)), what + " = central differences (max difference " + scientific(difference) + ", max gradient " + scientific(max_abs(N)) + ")");
    }

    // The complexes of the files: one of all the files, or one per file
    static std::unique_ptr<Complex_loader> load_complexes(const std::vector<std::string> &paths, const std::string &ff_file, bool complex_per_file,
                                                          const std::vector<std::string> &molecules = {}, bool expect_loaded = true) {
        auto loader = std::make_unique<Complex_loader>();
        loader->get_molecular_covalent_structure_loader().set_loaded_file_paths(paths);
        loader->get_molecular_covalent_structure_loader().set_loaded_water(false);
        loader->get_molecular_covalent_structure_loader().set_loaded_hydrogens(true);
        loader->get_molecular_covalent_structure_loader().set_coarse_level(0);
        loader->get_parameters_loader().set_file_name(ff_file);
        loader->set_complex_per_file(complex_per_file);
        loader->set_molecules(molecules);
        const bool loaded = loader->load(0, std::cout);
        check(loaded == expect_loaded, expect_loaded ? "loaded" : "not loaded");
        return loader;
    }

    // pdb: the file; chains: the chains of each expected molecule; inter_chain_bonds: expected bonds between chains;
    // monomer: if not empty, a file whose energy is that of each molecule alone
    static void run(const std::string &pdb, const std::string &ff_file, const std::vector<std::string> &chains, std::size_t inter_chain_bonds, const std::string &monomer = "") {
        std::cout << "-- " << pdb << std::endl;

        std::vector<Covalent_structure> S_ref;
        std::vector<Conformation> C_ref;
        std::size_t n_embedded_ref = 0;
        load_reference(pdb, ff_file, S_ref, C_ref, n_embedded_ref);

        // The complex
        const auto loader = load_complexes({pdb}, ff_file, false);
        check(loader->get_biomolecular_complexes().size() == 1, "one complex");
        if (loader->get_biomolecular_complexes().size() != 1)
            return;
        Complex &complex = loader->get_biomolecular_complexes()[0];

        // The default thresholds (10 A), then all the pairs, as the reference
        typedef SBL::CSB::T_Biomolecular_complex_energy_data<ForceField> Energy_data;
        check(complex.get_lennard_jones_threshold() == Energy_data::default_lennard_jones_threshold &&
                  complex.get_coulomb_threshold() == Energy_data::default_coulomb_threshold,
              "default thresholds: 10 A");
        check_value("energy with the default thresholds = reference with 10 A", complex.energy(), value(energy_with_threshold(10.)(C_ref, S_ref)));
        complex.set_non_bonded_threshold(0.0);

        // Molecules: their chains, and all the embedded particles of the file
        std::vector<std::string> complex_chains;
        std::size_t n_embedded = 0;
        for (const auto &molecule : complex.get_molecules()) {
            complex_chains.emplace_back(molecule.get_chains().begin(), molecule.get_chains().end());
            n_embedded += molecule.get_covalent_structure().get_number_of_embedded_particles();
        }
        check(complex_chains == chains, "molecules and their chains");
        check(n_embedded == n_embedded_ref, "molecules cover the embedded particles of the file");

        // Bonds between chains, in the molecules
        std::size_t n_inter_chain = 0;
        for (const auto &molecule : complex.get_molecules()) {
            const auto &g = molecule.get_covalent_structure().get_graph();
            for (auto e : boost::make_iterator_range(boost::edges(g)))
                n_inter_chain += g[boost::source(e, g)].chain_id != g[boost::target(e, g)].chain_id;
        }
        check(n_inter_chain == inter_chain_bonds, "bonds between chains: " + std::to_string(n_inter_chain));

        // Coordinates: those of the reference, at the file positions
        const std::vector<Conformation> &C = complex.get_conformation();
        bool same_coordinates = C.size() == complex.get_molecules().size();
        for (std::size_t i = 0; same_coordinates && i < C.size(); i++) {
            const std::vector<int> &positions = complex.get_molecules()[i].get_file_positions();
            same_coordinates = C[i].size() == 3 * positions.size();
            for (std::size_t p = 0; same_coordinates && p < positions.size(); p++)
                for (int d = 0; d < 3; d++)
                    same_coordinates = same_coordinates && C[i][3 * p + d] == C_ref[0][3 * positions[p] + d];
        }
        check(same_coordinates, "coordinates of the molecules = those of the conformation loader");

        // Energies
        const auto &S = complex.get_covalent_structures_FF_parameterized();
        check_value("bonded energy", value(typename ForceField::Bonded_contributions()(C, S)), value(typename ForceField::Bonded_contributions()(C_ref, S_ref)));
        check_value("Lennard-Jones energy", value(typename ForceField::LJ_contributions()(C, S)), value(typename ForceField::LJ_contributions()(C_ref, S_ref)));
        check_value("Coulomb energy", value(typename ForceField::Coulomb_contributions()(C, S)), value(typename ForceField::Coulomb_contributions()(C_ref, S_ref)));
        check_value("total energy: complex.energy()", complex.energy(), value(Energy()(C_ref, S_ref)));

        // Gradients: those of the reference, at the file positions
        Gradients gradients;
        Molar_energy_gradients gradients_ref;
        check_value("total energy with gradients", complex.energy(C, gradients), value(Energy()(C_ref, S_ref, gradients_ref)));
        double max_difference = 0, max_gradient = 0;
        for (std::size_t i = 0; i < C.size(); i++) {
            const std::vector<int> &positions = complex.get_molecules()[i].get_file_positions();
            for (std::size_t p = 0; p < positions.size(); p++)
                for (int d = 0; d < 3; d++) {
                    const double g = gradients[i][3 * p + d], g_ref = value(gradients_ref[0][3 * positions[p] + d]);
                    max_difference = std::max(max_difference, std::abs(g - g_ref));
                    max_gradient = std::max(max_gradient, std::abs(g_ref));
                }
        }
        check(max_difference <= 1e-9 * std::max(1.0, max_gradient), "gradients = those of the reference (max difference " + std::to_string(max_difference) + ")");

        // Intra- and inter-molecular energies: their sum is the total energy, without and with a threshold
        const std::size_t n = complex.get_molecules().size();
        for (double threshold : {0.0, 8.0}) {
            complex.set_non_bonded_threshold(threshold);
            const std::string with = threshold > 0 ? " (threshold 8)" : " (no threshold)";
            const double total = complex.energy();
            if (threshold > 0)
                check_value("total energy" + with, total, value(energy_with_threshold(threshold)(C_ref, S_ref)));
            double sum = 0;
            for (std::size_t i = 0; i < n; i++)
                sum += complex.intra_molecular_energy(i);
            for (std::size_t i = 0; i < n; i++)
                for (std::size_t j = i + 1; j < n; j++) {
                    const double inter = complex.inter_molecular_energy(i, j);
                    check(std::abs(inter - complex.inter_molecular_energy(j, i)) <= 1e-9 * std::max(1.0, std::abs(inter)), "inter-molecular energy symmetric" + with);
                    sum += inter;
                }
            check_value("sum of intra + inter = total" + with, sum, total);
            check_energy_terms(complex, energy_with_threshold(threshold), C_ref, S_ref, with);

            // The same for the gradients
            Gradients total_gradients, gradients_sum, g;
            complex.energy(complex.get_conformation(), total_gradients);
            set_zero(total_gradients, gradients_sum);
            bool same_energies = true;
            for (std::size_t i = 0; i < n; i++) {
                same_energies = same_energies && close(complex.intra_molecular_energy(i, complex.get_conformation(), g), complex.intra_molecular_energy(i));
                add(g, gradients_sum);
                for (std::size_t j = i + 1; j < n; j++) {
                    same_energies = same_energies && close(complex.inter_molecular_energy(i, j, complex.get_conformation(), g), complex.inter_molecular_energy(i, j));
                    add(g, gradients_sum);
                }
            }
            check(same_energies, "energies with gradients = energies without" + with);
            check(max_difference_of(gradients_sum, total_gradients) <= 1e-9 * std::max(1.0, max_abs(total_gradients)),
                  "sum of intra + inter gradients = total gradients" + with);
        }
        complex.set_non_bonded_threshold(0.0);

        // The energy of selected molecules: all of them, each one, and the first and last (in reverse order)
        std::vector<std::size_t> all(n);
        for (std::size_t i = 0; i < n; i++)
            all[i] = i;
        check_value("energy of all the molecules = total", complex.molecules_energy(all), complex.energy());
        for (std::size_t i = 0; i < n; i++)
            check_value("energy of the molecule " + std::to_string(i) + " selected = intra-molecular", complex.molecules_energy({i}), complex.intra_molecular_energy(i));
        if (n > 1) {
            const std::vector<std::size_t> pair = {n - 1, 0};
            check_value("energy of the molecules " + std::to_string(n - 1) + ", 0 = intra + intra + inter", complex.molecules_energy(pair),
                        complex.intra_molecular_energy(0) + complex.intra_molecular_energy(n - 1) + complex.inter_molecular_energy(0, n - 1));
            Gradients pair_gradients, g, pair_sum;
            check_value("energy of the molecules " + std::to_string(n - 1) + ", 0, with gradients", complex.molecules_energy(pair, complex.get_conformation(), pair_gradients), complex.molecules_energy(pair));
            set_zero(pair_gradients, pair_sum);
            complex.intra_molecular_energy(0, complex.get_conformation(), g);
            add(g, pair_sum);
            complex.intra_molecular_energy(n - 1, complex.get_conformation(), g);
            add(g, pair_sum);
            complex.inter_molecular_energy(0, n - 1, complex.get_conformation(), g);
            add(g, pair_sum);
            check(max_difference_of(pair_gradients, pair_sum) <= 1e-9 * std::max(1.0, max_abs(pair_sum)), "gradients of the molecules " + std::to_string(n - 1) + ", 0 = intra + intra + inter");
        }
        Gradients all_gradients, total_gradients;
        complex.molecules_energy(all, complex.get_conformation(), all_gradients);
        complex.energy(complex.get_conformation(), total_gradients);
        check(max_difference_of(all_gradients, total_gradients) <= 1e-9 * std::max(1.0, max_abs(total_gradients)), "gradients of all the molecules = total gradients");
        bool thrown_twice = false, thrown_out = false;
        try {
            complex.molecules_energy({0, 0});
        } catch (const std::runtime_error &) {
            thrown_twice = true;
        }
        try {
            complex.molecules_energy({n});
        } catch (const std::runtime_error &) {
            thrown_out = true;
        }
        check(thrown_twice && thrown_out, "selection of a molecule twice, or of no molecule, throws");

        // Gradients by central differences, on the small complexes
        if (n_embedded <= 200)
            for (std::size_t i = 0; i < n; i++) {
                check_numerical_gradient(complex, "gradient of the energy of the molecule " + std::to_string(i) + " selected",
                                         [&](const std::vector<Conformation> &C, Gradients &G) { return complex.molecules_energy({i}, C, G); },
                                         [&](const std::vector<Conformation> &C) { return complex.molecules_energy({i}, C); });
                check_numerical_gradient(complex, "intra-molecular gradient of molecule " + std::to_string(i),
                                         [&](const std::vector<Conformation> &C, Gradients &G) { return complex.intra_molecular_energy(i, C, G); },
                                         [&](const std::vector<Conformation> &C) { return complex.intra_molecular_energy(i, C); });
                for (std::size_t j = i + 1; j < n; j++)
                    check_numerical_gradient(complex, "inter-molecular gradient of molecules " + std::to_string(i) + ", " + std::to_string(j),
                                             [&](const std::vector<Conformation> &C, Gradients &G) { return complex.inter_molecular_energy(i, j, C, G); },
                                             [&](const std::vector<Conformation> &C) { return complex.inter_molecular_energy(i, j, C); });
            }

        // Each molecule alone has the energy of the monomer
        if (!monomer.empty()) {
            std::vector<Covalent_structure> S_monomer;
            std::vector<Conformation> C_monomer;
            std::size_t n_monomer = 0;
            load_reference(monomer, ff_file, S_monomer, C_monomer, n_monomer);
            const double e_monomer = value(Energy()(C_monomer, S_monomer));
            for (std::size_t i = 0; i < n; i++)
                check_value("intra-molecular energy of molecule " + std::to_string(i) + " = monomer", complex.intra_molecular_energy(i), e_monomer);
        }

        // The same molecule twice
        bool thrown = false;
        try {
            complex.inter_molecular_energy(0, 0);
        } catch (const std::runtime_error &) {
            thrown = true;
        }
        check(thrown, "inter_molecular_energy(0, 0) throws");
    }

    // The molecules given by groups of chains (--molecules): the two chains X and Y of the dimer, without bond between
    // them, form one molecule, whose energy is that of the complex; the errors
    static void run_molecules(const std::string &dimer, const std::string &bonded_chains, const std::string &ff_file) {
        std::cout << "-- molecules given: " << dimer << std::endl;
        const auto reference_loader = load_complexes({dimer}, ff_file, false);
        const Complex &reference = reference_loader->get_biomolecular_complexes().at(0);

        const auto loader = load_complexes({dimer}, ff_file, false, {"XY"});
        if (loader->get_biomolecular_complexes().size() != 1)
            return;
        const Complex &complex = loader->get_biomolecular_complexes()[0];
        check(complex.get_molecules().size() == 1 && complex.get_molecules()[0].get_chains() == std::vector<char>{'X', 'Y'}, "--molecules XY: one molecule XY");
        check(complex.get_molecules()[0].get_proteins().size() == 1 && complex.get_molecules()[0].get_proteins()[0]->get_number_of_chains() == 2,
              "--molecules XY: one protein representation with two chains");
        check(complex.get_molecule('Y') == 0, "get_molecule('Y') = 0");
        check_value("--molecules XY: energy of the molecule XY = energy of the complex of two molecules", complex.intra_molecular_energy(0), reference.energy());
        check_value("--molecules XY: total energy unchanged", complex.energy(), reference.energy());

        const auto loader_X = load_complexes({dimer}, ff_file, false, {"X"});
        check(loader_X->get_biomolecular_complexes().at(0).get_molecules().size() == 2, "--molecules X: the chain Y is a molecule");

        std::cout << "(errors expected)" << std::endl;
        load_complexes({dimer}, ff_file, false, {"XZ"}, false);
        load_complexes({dimer}, ff_file, false, {"XY", "Y"}, false);
        load_complexes({dimer, dimer}, ff_file, false, {"XY"}, false);
        load_complexes({bonded_chains}, ff_file, false, {"A", "B"}, false);
    }

    // The complex of two files, the first with the molecule X of the dimer, the second with its molecule Y renamed X
    // (model 1; its model 2, translated by (0, 0, 3), is ignored), against the complex of the dimer
    static void run_two_files(const std::string &dimer, const std::string &first, const std::string &second, const std::string &ff_file) {
        std::cout << "-- " << first << " + " << second << std::endl;
        const auto dimer_loader = load_complexes({dimer}, ff_file, false);
        const Complex &reference = dimer_loader->get_biomolecular_complexes().at(0);

        check(load_complexes({first, second}, ff_file, true)->get_biomolecular_complexes().size() == 2, "with --complex-per-file: one complex per file");

        const auto loader = load_complexes({first, second}, ff_file, false);
        check(loader->get_biomolecular_complexes().size() == 1, "by default: one complex of all the files");
        if (loader->get_biomolecular_complexes().size() != 1)
            return;
        Complex &complex = loader->get_biomolecular_complexes()[0];

        const auto &molecules = complex.get_molecules();
        check(complex.get_molecular_systems().size() == 2, "two molecular systems");
        check(molecules.size() == 2 && molecules[0].get_file() == 0 && molecules[1].get_file() == 1, "one molecule per file");
        if (molecules.size() != 2)
            return;
        check(molecules[0].get_chains() == std::vector<char>{'X'} && molecules[1].get_chains() == std::vector<char>{'X'}, "both molecules of chain X");
        check(molecules[0].get_proteins().size() == 1 && molecules[1].get_proteins().size() == 1, "one protein representation per molecule");

        // The conformation: that of the dimer (the first model of the second file)
        check(complex.get_conformation() == reference.get_conformation(), "conformation = conformation of the dimer (first model)");
        check_value("total energy = dimer", complex.energy(), reference.energy());
        for (std::size_t i = 0; i < 2; i++)
            check_value("intra-molecular energy of molecule " + std::to_string(i) + " = dimer", complex.intra_molecular_energy(i), reference.intra_molecular_energy(i));
        check_value("inter-molecular energy = dimer", complex.inter_molecular_energy(0, 1), reference.inter_molecular_energy(0, 1));
        Gradients gradients, gradients_ref;
        complex.energy(complex.get_conformation(), gradients);
        reference.energy(reference.get_conformation(), gradients_ref);
        check(gradients == gradients_ref, "gradients = dimer");

        // The second molecule moved by (0, 0, 3): the same intra-molecular energies, another inter-molecular energy
        std::vector<Conformation> moved = complex.get_conformation();
        for (std::size_t p = 2; p < moved[1].size(); p += 3)
            moved[1][p] += 3.;
        for (std::size_t i = 0; i < 2; i++)
            check_value("moved: intra-molecular energy of molecule " + std::to_string(i) + " unchanged", complex.intra_molecular_energy(i, moved), complex.intra_molecular_energy(i));
        const double inter = complex.inter_molecular_energy(0, 1), inter_moved = complex.inter_molecular_energy(0, 1, moved);
        check(inter_moved != inter, "moved: inter-molecular energy changed (" + std::to_string(inter) + " -> " + std::to_string(inter_moved) + ")");
        check_value("moved: sum of intra + inter = total", complex.intra_molecular_energy(0, moved) + complex.intra_molecular_energy(1, moved) + inter_moved, complex.energy(moved));
    }
};

// The complex with the non-bonded terms of Amber only (T_Force_field_Amber_non_bonded), each with its cutoff: its
// energies against the Lennard-Jones and Coulomb contributions of the reference, with distinct cutoffs
struct Test_non_bonded {
    typedef SBL::CSB::T_Force_field_Amber_non_bonded<double> ForceField;
    typedef Test<ForceField> Base;
    typedef ForceField::Conformation Conformation;
    typedef ForceField::Covalent_structure Covalent_structure;
    typedef ForceField::Non_bonded_visitor Visitor;
    typedef Base::Gradients Gradients;

    static void run(const std::string &pdb, const std::string &ff_file) {
        std::cout << "-- non-bonded terms: " << pdb << std::endl;
        std::vector<Covalent_structure> S_ref;
        std::vector<Conformation> C_ref;
        std::size_t n_embedded_ref = 0;
        Base::load_reference(pdb, ff_file, S_ref, C_ref, n_embedded_ref);

        const auto loader = Base::load_complexes({pdb}, ff_file, false);
        Base::Complex &complex = loader->get_biomolecular_complexes().at(0);
        typedef SBL::CSB::T_Biomolecular_complex_energy_data<ForceField> Energy_data;
        check(complex.get_lennard_jones_threshold() == Energy_data::default_lennard_jones_threshold &&
                  complex.get_coulomb_threshold() == Energy_data::default_coulomb_threshold,
              "default thresholds: 10 A");

        // Lennard-Jones within 8 A, Coulomb within 12 A
        const double lj = 8., coulomb = 12.;
        complex.set_non_bonded_thresholds(lj, coulomb);
        const double reference = Base::value(ForceField::LJ_contributions(Visitor(lj))(C_ref, S_ref)) + Base::value(ForceField::Coulomb_contributions(Visitor(coulomb))(C_ref, S_ref));
        const double total = complex.energy();
        check_value("total energy = Lennard-Jones (8 A) + Coulomb (12 A)", total, reference);
        check(std::abs(total - Base::value(ForceField::make_energy(lj, lj)(C_ref, S_ref))) > 1e-6, "the Coulomb cutoff matters");

        // Intra- and inter-molecular energies and gradients: their sums are the total
        const std::size_t n = complex.get_molecules().size();
        double sum = 0;
        Gradients total_gradients, gradients_sum, g;
        complex.energy(complex.get_conformation(), total_gradients);
        Base::set_zero(total_gradients, gradients_sum);
        for (std::size_t i = 0; i < n; i++) {
            sum += complex.intra_molecular_energy(i, complex.get_conformation(), g);
            Base::add(g, gradients_sum);
            for (std::size_t j = i + 1; j < n; j++) {
                sum += complex.inter_molecular_energy(i, j, complex.get_conformation(), g);
                Base::add(g, gradients_sum);
            }
        }
        check_value("sum of intra + inter = total", sum, total);
        Base::check_energy_terms(complex, ForceField::make_energy(lj, coulomb), C_ref, S_ref, "");
        check(Base::max_difference_of(gradients_sum, total_gradients) <= 1e-9 * std::max(1.0, Base::max_abs(total_gradients)), "sum of intra + inter gradients = total gradients");

        // A cutoff of 0: all the Lennard-Jones pairs
        complex.set_non_bonded_thresholds(0., coulomb);
        check_value("Lennard-Jones cutoff 0 (all the pairs), Coulomb 12 A", complex.energy(),
                    Base::value(ForceField::LJ_contributions()(C_ref, S_ref)) + Base::value(ForceField::Coulomb_contributions(Visitor(coulomb))(C_ref, S_ref)));
        complex.set_non_bonded_thresholds(0., 0.);
        check_value("cutoffs 0: all the pairs", complex.energy(), Base::value(Base::Energy()(C_ref, S_ref)));
    }

    // T_Force_field_Amber with two distinct thresholds: its energy against the reference, Lennard-Jones and Coulomb
    // each with its threshold
    static void run_two_thresholds(const std::string &pdb, const std::string &ff_file) {
        typedef Test<SBL::CSB::T_Force_field_Amber<double>> Amber_test;
        std::cout << "-- two thresholds, Amber: " << pdb << std::endl;
        std::vector<Amber_test::Covalent_structure> S_ref;
        std::vector<Amber_test::Conformation> C_ref;
        std::size_t n_embedded_ref = 0;
        Amber_test::load_reference(pdb, ff_file, S_ref, C_ref, n_embedded_ref);
        const auto loader = Amber_test::load_complexes({pdb}, ff_file, false);
        auto &complex = loader->get_biomolecular_complexes().at(0);
        complex.set_non_bonded_thresholds(8., 12.);
        check(complex.get_lennard_jones_threshold() == 8. && complex.get_coulomb_threshold() == 12., "T_Force_field_Amber: two distinct thresholds");
        check_value("T_Force_field_Amber: energy = reference (Lennard-Jones 8 A, Coulomb 12 A)", complex.energy(),
                    Amber_test::value(SBL::CSB::T_Force_field_Amber<double>::make_energy(8., 12.)(C_ref, S_ref)));
        check(std::abs(complex.energy() - Amber_test::value(SBL::CSB::T_Force_field_Amber<double>::make_energy(8., 8.)(C_ref, S_ref))) > 1e-6,
              "T_Force_field_Amber: the Coulomb threshold matters");
        Amber_test::check_energy_terms(complex, SBL::CSB::T_Force_field_Amber<double>::make_energy(8., 12.), C_ref, S_ref, " (8 A, 12 A)");
    }
};

int main(int argc, char *argv[]) {
    if (argc != 4) {
        std::cerr << "Usage: " << argv[0] << " complex_data_dir energy_data_dir amber|amber-non-bonded|charmm" << std::endl;
        return 1;
    }
    std::string complex_dir = argv[1], energy_dir = argv[2];
    if (complex_dir.back() != '/')
        complex_dir += '/';
    if (energy_dir.back() != '/')
        energy_dir += '/';
    const std::string force_field = argv[3];

    auto run_all = [&](auto test, const std::string &ff_file) {
        test.run(energy_dir + "pdb/ala5.pdb", ff_file, {"X"}, 0);
        test.run(energy_dir + "pdb/ala5-dimer.pdb", ff_file, {"X", "Y"}, 0, energy_dir + "pdb/ala5.pdb");
        test.run(complex_dir + "2lyz-two-chains.pdb", ff_file, {"AB"}, 3);
        test.run_molecules(energy_dir + "pdb/ala5-dimer.pdb", complex_dir + "2lyz-two-chains.pdb", ff_file);
        test.run_two_files(energy_dir + "pdb/ala5-dimer.pdb", complex_dir + "ala5-dimer-X.pdb", complex_dir + "ala5-dimer-Y-as-X-two-models.pdb", ff_file);
    };
    if (force_field == "amber")
        run_all(Test<SBL::CSB::T_Force_field_Amber<double>>(), energy_dir + "force-fields/amber-ff14sb.xml");
    else if (force_field == "amber-non-bonded") {
        Test_non_bonded::run(energy_dir + "pdb/ala5-dimer.pdb", energy_dir + "force-fields/amber-ff14sb.xml");
        Test_non_bonded::run(complex_dir + "2lyz-two-chains.pdb", energy_dir + "force-fields/amber-ff14sb.xml");
        Test_non_bonded::run_two_thresholds(energy_dir + "pdb/ala5-dimer.pdb", energy_dir + "force-fields/amber-ff14sb.xml");
    } else if (force_field == "charmm")
        run_all(Test<SBL::CSB::T_Force_field_CHARMM<double>>(), energy_dir + "force-fields/charmm36.xml");
    else {
        std::cerr << "Unknown force field " << force_field << std::endl;
        return 1;
    }

    std::cout << (n_failures == 0 ? "All tests passed" : std::to_string(n_failures) + " test(s) failed") << std::endl;
    return n_failures == 0 ? 0 : 1;
}
