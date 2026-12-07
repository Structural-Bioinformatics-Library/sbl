// Non-regression of Molecular_potential_energy: the number of tuples each visitor enumerates, the
// energy of each term and the gradients, compared with stored values.
//
// usage: test_molecular_potential_energy_non_regression.exe data_dir amber|amber-ff19sb|charmm
//
// data_dir holds pdb/ala5.pdb, pdb/ala5-dimer.pdb (ala5 and its copy translated by 7 angstroms),
// force-fields/amber-ff14sb.xml, amber-ff19sb.xml and charmm36.xml. Returns 1 if a check fails. One force field per run: the
// tables of the loader are static, and loading a second force field throws.
//
// The stored values are the results of the package on 13 October 2026: those of the code before
// the move to vectors of structures, except the proper torsions, corrected for the dihedrals at
// exactly 180 degrees (B5), and the Coulomb terms, corrected for the Coulomb constant on
// 16 October 2026 (B10); all of them changed in their last digits on 22 October 2026, when the
// coordinates were read as doubles instead of floats (Molecular_system_loader). They pin the code,
// not the physics:
// - Amber ff14SB on ala5 matches OpenMM 8.6.1 for the bonds, angles, proper torsions, LJ and
//   Coulomb, and since 21 October 2026 for the impropers (B8), which the force field creates.
// - CHARMM 36 on ala5 (OpenMM's charmm36.xml since 21 October 2026, with its charges and its 1-4
//   Lennard-Jones parameters, B2) matches OpenMM 8.6.1 for the bonds, angles, Urey-Bradley, proper
//   torsions, impropers, LJ and Coulomb; CMAP is not computed (B9).
// After an intended change of the results, update the stored values and say why in the commit.
// The B-numbers refer to the bug list of doc/notes/molecular_potential_energy.md.

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

#include <SBL/IO/Molecular_covalent_structure_loader.hpp>
#include <SBL/CSB/Molecular_covalent_structure_instantiations.hpp>
#include <SBL/CSB/Conformation_traits_vector.hpp>
#include <SBL/IO/Conformation_loader.h>
#include <SBL/Models/Unit_system_traits_AKMA.hpp>
#include <SBL/Models/Unit_system_traits_for_potential_energy.hpp>
#include <SBL/CSB/Molecular_potential_energy.hpp>
#include <SBL/IO/Potential_energy_parameters_loader.hpp>
#include <SBL/CSB/Molecular_covalent_structure_FF_parameterized_builder.hpp>

// The types of the programs sbl-energy-amber and sbl-energy-charmm
typedef SBL::CSB::MCS_HIT Covalent_structure_base;
typedef SBL::CSB::MCS_loader_biomols_HIT Covalent_structure_loader;

typedef std::vector<double> Conformation;
typedef SBL::CSB::T_Conformation_builder_cartesian_default<Conformation> Conformation_builder;
typedef SBL::IO::T_Conformation_loader<Conformation_builder> Conformations_loader;

typedef SBL::Models::T_Unit_system_traits_AKMA<double> UST_base;
typedef SBL::Models::T_Unit_system_traits_for_potential_energy<UST_base> Unit_system_traits;
typedef Unit_system_traits::Molar_energy_quantity Molar_energy;

typedef SBL::IO::T_Potential_energy_parameters_loader<Covalent_structure_base, Unit_system_traits, double> Parameters_loader;
typedef SBL::CSB::T_Molecular_covalent_structure_FF_parameterized_builder<Covalent_structure_base, Parameters_loader> Build_structure_parameters;
typedef Build_structure_parameters::Covalent_structure Covalent_structure;

using namespace SBL::CSB;

// Visitors
typedef T_Bonded_particles_visitor<Covalent_structure> Bonds_visitor;
typedef T_Bond_angles_visitor<Covalent_structure> Bond_angles_visitor;
typedef T_Dihedral_angles_visitor<Covalent_structure> Dihedral_angles_visitor;
typedef T_Improper_angles_visitor<Covalent_structure> Improper_angles_visitor;
typedef T_Cmap_pairs_visitor<Covalent_structure> Cmap_pairs_visitor;
typedef T_Unbonded_particles_visitor<Covalent_structure> Pairs_visitor;
typedef T_Unbonded_particles_visitor<Covalent_structure, false> Inter_visitor;
typedef T_Unbonded_particles_with_threshold_visitor<Covalent_structure, Conformation> Threshold_visitor;

// Terms
typedef T_Molecular_potential_energy_bond_length_term_harmonic<Conformation, Covalent_structure> Bond_term;
typedef T_Molecular_potential_energy_bond_angle_term_harmonic<Conformation, Covalent_structure> Angle_term;
typedef T_Molecular_potential_energy_bond_angle_term_Urey_Bradley<Conformation, Covalent_structure> Urey_Bradley_term;
typedef T_Molecular_potential_energy_torsion_angle_term_periodic<Conformation, Covalent_structure> Torsion_term;
typedef T_Molecular_potential_energy_improper_angle_term<Conformation, Covalent_structure> Improper_term;
typedef T_Molecular_potential_energy_cmap_pair_term<Conformation, Covalent_structure> Cmap_term;
typedef T_Molecular_potential_energy_Lennard_Jones_term<Conformation, Covalent_structure> LJ_term;
typedef T_Molecular_potential_energy_electrostatic_term<Conformation, Covalent_structure> Coulomb_term;
typedef T_Molecular_potential_energy_LJ_and_Coulomb_term<Conformation, Covalent_structure> LJ_and_Coulomb_term;

// A term worth 1 per tuple: its contribution counts the tuples of the visitor
struct Count_term {
    using Conformation = ::Conformation;
    using Covalent_structure = ::Covalent_structure;
    using FT = double;
    using Unit_system_traits = Covalent_structure::Unit_system_traits;

    template <class Tuple>
    void operator()(const std::vector<Conformation> &, const std::vector<Covalent_structure> &, const Tuple &, Molar_energy &count) const {
        count += Molar_energy::from_value(1);
    }
};

// Contributions and energies
typedef T_Molecular_potential_energy_contribution<Bonds_visitor, Bond_term> Bonds;
typedef T_Molecular_potential_energy_contribution<Bond_angles_visitor, Angle_term> Angles;
typedef T_Molecular_potential_energy_contribution<Bond_angles_visitor, Urey_Bradley_term> Urey_Bradley;
typedef T_Molecular_potential_energy_contribution<Dihedral_angles_visitor, Torsion_term> Torsions;
typedef T_Molecular_potential_energy_contribution<Improper_angles_visitor, Improper_term> Impropers;
typedef T_Molecular_potential_energy_contribution<Cmap_pairs_visitor, Cmap_term> Cmap;
typedef T_Molecular_potential_energy_contribution<Pairs_visitor, LJ_term> LJ;
typedef T_Molecular_potential_energy_contribution<Pairs_visitor, Coulomb_term> Coulomb;
typedef T_Molecular_potential_energy_contribution<Inter_visitor, LJ_term> Inter_LJ;
typedef T_Molecular_potential_energy_contribution<Inter_visitor, Coulomb_term> Inter_Coulomb;
typedef T_Molecular_potential_energy_contribution<Threshold_visitor, LJ_term, Coulomb_term> Non_bonded_threshold;
typedef T_Molecular_potential_energy_contribution<Pairs_visitor, LJ_and_Coulomb_term> LJ_and_Coulomb;
typedef T_Molecular_potential_energy_contribution<Inter_visitor, LJ_and_Coulomb_term> Inter_LJ_and_Coulomb;
typedef T_Molecular_potential_energy_contribution<Threshold_visitor, LJ_and_Coulomb_term> LJ_and_Coulomb_threshold;
typedef T_Molecular_potential_energy_bonded_contribution<Conformation, Covalent_structure> Bonded;
typedef T_Molecular_potential_energy_contribution<Pairs_visitor, LJ_term, Coulomb_term> Non_bonded;
typedef T_Molecular_potential_energy<Bonded, Non_bonded> Energy;
typedef T_Molecular_potential_energy<Bonded, Urey_Bradley, Non_bonded> Energy_charmm;

// Gradients: each contribution and energy gives its gradient, f(Cs, Ss, gradients)
typedef Energy::Molar_energy_gradients Gradients;

template <class Quantity>
double value(const Quantity &q) { return Unit_system_traits::value(q); }

template <class Visitor>
long count(const std::vector<Conformation> &Cs, const std::vector<Covalent_structure> &Ss, const Visitor &visitor = Visitor()) {
    return std::lround(value(T_Molecular_potential_energy_contribution<Visitor, Count_term>(visitor)(Cs, Ss)));
}

static int n_failures = 0;

void report(bool ok, const std::string &what, double v, double reference) {
    std::cout << (ok ? "ok    " : "FAIL  ") << std::left << std::setw(68) << what << std::right
              << std::setw(26) << v << std::setw(26) << reference << std::endl;
    if (!ok)
        n_failures++;
}

// Integers (numbers of tuples): exact
void check_count(const std::string &what, long n, long reference) {
    report(n == reference, what, n, reference);
}

// Energies (kcal/mol) and squared norms of gradients: 1e-9 relative, which leaves room for a
// change of the order of the sums
void check_value(const std::string &what, double v, double reference) {
    report(std::abs(v - reference) <= std::max(1e-9, 1e-9 * std::abs(reference)), what, v, reference);
}

// Relative errors of gradients: below the bound
void check_below(const std::string &what, double v, double bound) {
    report(v <= bound, what, v, bound);
}

// Loads the covalent structure and the first conformation of a PDB file; false if they do not match.
bool load(const std::string &pdb, const Parameters_loader &parameters, Covalent_structure &S, Conformation &C) {
    Covalent_structure_loader covalent_loader;
    covalent_loader.set_loaded_file_paths({pdb});
    covalent_loader.set_loaded_hydrogens(true);
    covalent_loader.load(false, std::cout);
    if (covalent_loader.get_molecular_covalent_structures().empty()) {
        std::cerr << pdb << ": covalent structure not built" << std::endl;
        return false;
    }

    Conformations_loader conformations_loader;
    conformations_loader.get_molecular_system_loader().set_loaded_file_paths({pdb});
    conformations_loader.get_molecular_system_loader().set_loaded_hydrogens(true);
    conformations_loader.load(false, std::cout);
    if (conformations_loader.get_conformations().empty() || conformations_loader.get_conformations()[0].empty()) {
        std::cerr << pdb << ": no conformation loaded" << std::endl;
        return false;
    }

    const Covalent_structure_base &S_base = covalent_loader.get_molecular_covalent_structures()[0];
    C = conformations_loader.get_conformations()[0][0];
    if (S_base.get_number_of_embedded_particles() != C.size() / 3) {
        std::cerr << pdb << ": " << C.size() / 3 << " atoms read but " << S_base.get_number_of_embedded_particles()
                  << " matched to the covalent structure" << std::endl;
        return false;
    }
    S = Covalent_structure(S_base, parameters);
    return true;
}

// Sum of the squares of the gradients of all the structures
double squared_norm(const Gradients &gradients) {
    double s = 0;
    for (const auto &g : gradients)
        for (const auto &x : g)
            s += value(x) * value(x);
    return s;
}

template <class EnergyFunction>
double gradient_squared_norm(const std::vector<Conformation> &Cs, const std::vector<Covalent_structure> &Ss) {
    Gradients gradients;
    EnergyFunction()(Cs, Ss, gradients);
    return squared_norm(gradients);
}

// Largest difference between the analytic gradient of EnergyFunction and its central
// differences, of step h angstroms, over all the coordinates; relative to the largest component
// of the gradient (or to 1 kcal/mol/A if it is smaller).
template <class EnergyFunction>
double gradient_error(const std::vector<Conformation> &Cs, const std::vector<Covalent_structure> &Ss, double h = 1e-5) {
    Gradients gradients;
    EnergyFunction()(Cs, Ss, gradients);
    std::vector<Conformation> Cx(Cs);
    double error = 0, largest = 1;
    for (std::size_t k = 0; k < Cs.size(); k++)
        for (std::size_t i = 0; i < Cs[k].size(); i++) {
            Cx[k][i] = Cs[k][i] + h;
            const double e_plus = value(EnergyFunction()(Cx, Ss));
            Cx[k][i] = Cs[k][i] - h;
            const double e_minus = value(EnergyFunction()(Cx, Ss));
            Cx[k][i] = Cs[k][i];
            error = std::max(error, std::abs(value(gradients[k][i]) - (e_plus - e_minus) / (2 * h)));
            largest = std::max(largest, std::abs(value(gradients[k][i])));
        }
    return error / largest;
}

// The conformations moved by up to 0.1 angstrom, deterministically: the impropers of ala5 are almost
// planar, of energy and gradient almost 0
std::vector<Conformation> perturbed(const std::vector<Conformation> &Cs) {
    std::vector<Conformation> Cx(Cs);
    for (Conformation &C : Cx)
        for (std::size_t i = 0; i < C.size(); i++)
            C[i] += 0.1 * std::sin(1.7 * double(i) + 0.3);
    return Cx;
}

// Amber ff14SB, with the settings of sbl-energy-amber
bool check_amber(const std::string &data_dir) {
    Parameters_loader parameters;
    parameters.set_file_name(data_dir + "force-fields/amber-ff14sb.xml");
    parameters.set_parameters_amber();
    parameters.load(false);

    Covalent_structure S, S_dimer;
    Conformation C, C_dimer;
    if (!load(data_dir + "pdb/ala5.pdb", parameters, S, C) || !load(data_dir + "pdb/ala5-dimer.pdb", parameters, S_dimer, C_dimer))
        return false;
    if (C_dimer.size() != 2 * C.size()) {
        std::cerr << "ala5-dimer.pdb is not two copies of ala5.pdb" << std::endl;
        return false;
    }

    // ala5 alone; the dimer as one structure; the dimer as two structures (its two halves)
    const std::vector<Covalent_structure> Ss_ala5(1, S), Ss_dimer(1, S_dimer), Ss_two = {S, S};
    const std::vector<Conformation> Cs_ala5(1, C), Cs_dimer(1, C_dimer);
    const std::vector<Conformation> Cs_two = {Conformation(C_dimer.begin(), C_dimer.begin() + C.size()),
                                  Conformation(C_dimer.begin() + C.size(), C_dimer.end())};

    std::cout << "\n"
              << std::left << std::setw(74) << "Amber ff14SB" << std::right << std::setw(26) << "value"
              << std::setw(26) << "reference" << std::endl;

    // 1. Number of tuples of each visitor
    check_count("ala5: bonds", count<Bonds_visitor>(Cs_ala5, Ss_ala5), 52);
    check_count("ala5: bond angles", count<Bond_angles_visitor>(Cs_ala5, Ss_ala5), 93);
    check_count("ala5: dihedral angles", count<Dihedral_angles_visitor>(Cs_ala5, Ss_ala5), 124);
    check_count("ala5: improper angles", count<Improper_angles_visitor>(Cs_ala5, Ss_ala5), 9);
    check_count("ala5: CMAP pairs", count<Cmap_pairs_visitor>(Cs_ala5, Ss_ala5), 0);
    // B28: each proper dihedral is found from either end, and a missing one is reported as such
    {
        long found = 0;
        auto bond = [&](unsigned p, unsigned q) { return S.get_bond_rep(p, q).second; };
        for (auto it = S.dihedral_angles_begin(); it != S.dihedral_angles_end(); ++it) {
            const auto &t = *it;
            found += S.get_torsion_angle_rep(bond(t.atom_1, t.atom_2), bond(t.atom_2, t.atom_3), bond(t.atom_3, t.atom_4)).first;
            found += S.get_torsion_angle_rep(bond(t.atom_4, t.atom_3), bond(t.atom_3, t.atom_2), bond(t.atom_2, t.atom_1)).first;
        }
        check_count("ala5: dihedrals found from either end", found, 2 * 124);
        check_count("ala5: missing bond reported", S.get_bond_rep(0, 52).first, 0);
    }
    check_count("ala5: unbonded pairs", count<Pairs_visitor>(Cs_ala5, Ss_ala5), 1326);
    check_count("dimer: unbonded pairs", count<Pairs_visitor>(Cs_dimer, Ss_dimer), 5461);
    check_count("two structures: bonds", count<Bonds_visitor>(Cs_two, Ss_two), 104);
    check_count("two structures: dihedral angles", count<Dihedral_angles_visitor>(Cs_two, Ss_two), 248);
    check_count("two structures: unbonded pairs", count<Pairs_visitor>(Cs_two, Ss_two), 5461);
    check_count("two structures: pairs between structures", count<Inter_visitor>(Cs_two, Ss_two), 2809);

    // 2. Energy of each term (kcal/mol)
    check_value("ala5: bonds", value(Bonds()(Cs_ala5, Ss_ala5)), 120.77176834091436);
    check_value("ala5: bond angles", value(Angles()(Cs_ala5, Ss_ala5)), 50.875464273773204);
    check_value("ala5: proper torsions", value(Torsions()(Cs_ala5, Ss_ala5)), 26.852476305190553);
    check_value("ala5: improper torsions", value(Impropers()(Cs_ala5, Ss_ala5)), 6.6193260593325911e-05);
    check_value("ala5: Lennard-Jones", value(LJ()(Cs_ala5, Ss_ala5)), 75.156608542270916);
    check_value("ala5: Coulomb", value(Coulomb()(Cs_ala5, Ss_ala5)), -14.142557129513655);
    check_value("ala5: total", value(Energy()(Cs_ala5, Ss_ala5)), 259.51382652589598);
    check_value("dimer: total", value(Energy()(Cs_dimer, Ss_dimer)), 570.46625995523561);
    check_value("two structures: total", value(Energy()(Cs_two, Ss_two)), 570.46625995523596);
    check_value("two structures: Lennard-Jones between them", value(Inter_LJ()(Cs_two, Ss_two)), -2.698903158866095);
    check_value("two structures: Coulomb between them", value(Inter_Coulomb()(Cs_two, Ss_two)), 54.137510062309154);
    // The LJ and Coulomb term in one pass: the sums of the stored LJ and Coulomb values
    check_value("ala5: LJ and Coulomb term", value(LJ_and_Coulomb()(Cs_ala5, Ss_ala5)), 75.156608542270916 + -14.142557129513655);
    check_value("two structures: LJ and Coulomb term between them", value(Inter_LJ_and_Coulomb()(Cs_two, Ss_two)), -2.698903158866095 + 54.137510062309154);

    // 3. Distance threshold of 8 angstroms on the dimer
    const Threshold_visitor threshold_8(8.);
    check_count("dimer, threshold 8 A: pairs", count(Cs_dimer, Ss_dimer, threshold_8), 2496);
    check_value("dimer, threshold 8 A: LJ + Coulomb", value(Non_bonded_threshold(threshold_8)(Cs_dimer, Ss_dimer)), 223.19422406714395);
    check_value("dimer, threshold 8 A: LJ and Coulomb term", value(LJ_and_Coulomb_threshold(threshold_8)(Cs_dimer, Ss_dimer)), 223.19422406714358);
    check_count("two structures, threshold 8 A: pairs", count(Cs_two, Ss_two, threshold_8), 2496);

    // 4. Gradients: squared norm, and largest relative error against central differences
    check_value("ala5: |gradient|^2 bonds", gradient_squared_norm<Bonds>(Cs_ala5, Ss_ala5), 408947.51525122346);
    check_value("ala5: |gradient|^2 bond angles", gradient_squared_norm<Angles>(Cs_ala5, Ss_ala5), 49315.120572922693);
    check_value("ala5: |gradient|^2 proper torsions", gradient_squared_norm<Torsions>(Cs_ala5, Ss_ala5), 76.25833752181768);
    check_value("ala5: |gradient|^2 improper torsions", gradient_squared_norm<Impropers>(Cs_ala5, Ss_ala5), 0.051102428166851434);
    check_value("ala5: |gradient|^2 Lennard-Jones", gradient_squared_norm<LJ>(Cs_ala5, Ss_ala5), 78603.807127854467);
    check_value("ala5: |gradient|^2 Coulomb", gradient_squared_norm<Coulomb>(Cs_ala5, Ss_ala5), 2905.9604940170348);
    check_value("two structures: |gradient|^2 total", gradient_squared_norm<Energy>(Cs_two, Ss_two), 1278852.188366062);
    check_value("two structures: |gradient|^2 LJ between them", gradient_squared_norm<Inter_LJ>(Cs_two, Ss_two), 0.45023281412508726);
    check_value("two structures: |gradient|^2 Coulomb between them", gradient_squared_norm<Inter_Coulomb>(Cs_two, Ss_two), 392.45929535507304);

    check_below("ala5: gradient vs central differences, bonds", gradient_error<Bonds>(Cs_ala5, Ss_ala5), 1e-7);
    check_below("ala5: gradient vs central differences, bond angles", gradient_error<Angles>(Cs_ala5, Ss_ala5), 1e-7);
    check_below("ala5: gradient vs central differences, improper torsions", gradient_error<Impropers>(Cs_ala5, Ss_ala5), 1e-7);
    check_value("ala5 perturbed: improper torsions", value(Impropers()(perturbed(Cs_ala5), Ss_ala5)), 9.7418224668222972);
    check_below("ala5 perturbed: gradient vs central differences, improper torsions", gradient_error<Impropers>(perturbed(Cs_ala5), Ss_ala5), 1e-7);
    check_below("ala5: gradient vs central differences, proper torsions", gradient_error<Torsions>(Cs_ala5, Ss_ala5), 1e-7);
    check_below("ala5: gradient vs central differences, Lennard-Jones", gradient_error<LJ>(Cs_ala5, Ss_ala5), 1e-7);
    check_below("ala5: gradient vs central differences, Coulomb", gradient_error<Coulomb>(Cs_ala5, Ss_ala5), 1e-7);
    check_below("ala5: gradient vs central differences, LJ and Coulomb term", gradient_error<LJ_and_Coulomb>(Cs_ala5, Ss_ala5), 1e-7);
    check_value("ala5: |gradient|^2 LJ and Coulomb term = LJ, Coulomb", gradient_squared_norm<LJ_and_Coulomb>(Cs_ala5, Ss_ala5), gradient_squared_norm<Non_bonded>(Cs_ala5, Ss_ala5));
    check_below("two structures: gradient vs central differences, LJ and Coulomb term between them", gradient_error<Inter_LJ_and_Coulomb>(Cs_two, Ss_two), 1e-7);
    check_below("two structures: gradient vs central differences, total", gradient_error<Energy>(Cs_two, Ss_two), 1e-7);
    check_below("two structures: gradient vs central differences, LJ between them", gradient_error<Inter_LJ>(Cs_two, Ss_two), 1e-7);
    check_below("two structures: gradient vs central differences, Coulomb between them", gradient_error<Inter_Coulomb>(Cs_two, Ss_two), 1e-7);
    return true;
}

// CHARMM 36 (OpenMM's charmm36.xml), with the settings of sbl-energy-charmm (set_parameters_charmm:
// the 1-3 pairs are excluded), and Urey-Bradley and CMAP in the total
bool check_charmm(const std::string &data_dir) {
    Parameters_loader parameters;
    parameters.set_file_name(data_dir + "force-fields/charmm36.xml");
    parameters.set_parameters_charmm();
    parameters.load(false);

    Covalent_structure S;
    Conformation C;
    if (!load(data_dir + "pdb/ala5.pdb", parameters, S, C))
        return false;
    const std::vector<Covalent_structure> Ss(1, S);
    const std::vector<Conformation> Cs(1, C);

    std::cout << "\n"
              << std::left << std::setw(74) << "CHARMM 36" << std::right << std::setw(26) << "value"
              << std::setw(26) << "reference" << std::endl;

    check_value("ala5: bonds", value(Bonds()(Cs, Ss)), 99.15349420026719);
    check_value("ala5: bond angles", value(Angles()(Cs, Ss)), 42.302610285932708);
    check_value("ala5: Urey-Bradley", value(Urey_Bradley()(Cs, Ss)), 18.693372059912104);
    check_value("ala5: proper torsions", value(Torsions()(Cs, Ss)), 15.415898809438612);
    check_count("ala5: improper angles", count<Improper_angles_visitor>(Cs, Ss), 8);
    check_count("ala5: CMAP pairs", count<Cmap_pairs_visitor>(Cs, Ss), 3);
    check_value("ala5: improper torsions", value(Impropers()(Cs, Ss)), 0.00010035771429541661);
    check_value("ala5: CMAP", value(Cmap()(Cs, Ss)), -3.3715733222488282);
    check_value("ala5: Lennard-Jones", value(LJ()(Cs, Ss)), 52.933209463698624);
    check_value("ala5: Coulomb", value(Coulomb()(Cs, Ss)), 59.013618009940814);
    check_value("ala5: LJ and Coulomb term", value(LJ_and_Coulomb()(Cs, Ss)), 111.94682747363949);
    check_value("ala5: total, Urey-Bradley and CMAP included", value(Energy_charmm()(Cs, Ss)), 284.14072986465567);

    check_value("ala5: |gradient|^2 bonds", gradient_squared_norm<Bonds>(Cs, Ss), 245206.22293751044);
    check_value("ala5: |gradient|^2 bond angles", gradient_squared_norm<Angles>(Cs, Ss), 42205.640031341456);
    check_value("ala5: |gradient|^2 Urey-Bradley", gradient_squared_norm<Urey_Bradley>(Cs, Ss), 12782.715578282825);
    check_value("ala5: |gradient|^2 proper torsions", gradient_squared_norm<Torsions>(Cs, Ss), 71.973831981061792);
    check_value("ala5: |gradient|^2 improper torsions", gradient_squared_norm<Impropers>(Cs, Ss), 0.11074674469495688);
    check_value("ala5: |gradient|^2 Lennard-Jones", gradient_squared_norm<LJ>(Cs, Ss), 49667.893932644583);
    check_value("ala5: |gradient|^2 Coulomb", gradient_squared_norm<Coulomb>(Cs, Ss), 3958.0703026474039);

    check_below("ala5: gradient vs central differences, bonds", gradient_error<Bonds>(Cs, Ss), 1e-7);
    check_below("ala5: gradient vs central differences, bond angles", gradient_error<Angles>(Cs, Ss), 1e-7);
    check_below("ala5: gradient vs central differences, Urey-Bradley", gradient_error<Urey_Bradley>(Cs, Ss), 1e-7);
    check_below("ala5: gradient vs central differences, proper torsions", gradient_error<Torsions>(Cs, Ss), 1e-7);
    check_below("ala5: gradient vs central differences, improper torsions", gradient_error<Impropers>(Cs, Ss), 1e-7);
    check_value("ala5 perturbed: improper torsions", value(Impropers()(perturbed(Cs), Ss)), 5.4378230032295267);
    check_below("ala5 perturbed: gradient vs central differences, improper torsions", gradient_error<Impropers>(perturbed(Cs), Ss), 1e-7);
    check_value("ala5: |gradient|^2 CMAP", gradient_squared_norm<Cmap>(Cs, Ss), 25.838237044551477);
    check_below("ala5: gradient vs central differences, CMAP", gradient_error<Cmap>(Cs, Ss), 1e-7);
    check_value("ala5 perturbed: CMAP", value(Cmap()(perturbed(Cs), Ss)), -2.8132343497482282);
    check_below("ala5 perturbed: gradient vs central differences, CMAP", gradient_error<Cmap>(perturbed(Cs), Ss), 1e-7);
    check_below("ala5: gradient vs central differences, Lennard-Jones", gradient_error<LJ>(Cs, Ss), 1e-7);
    check_below("ala5: gradient vs central differences, Coulomb", gradient_error<Coulomb>(Cs, Ss), 1e-7);
    check_below("ala5: gradient vs central differences, LJ and Coulomb term", gradient_error<LJ_and_Coulomb>(Cs, Ss), 1e-7);
    return true;
}

// Amber ff19SB (amber-ff19sb.xml = OpenMM's amber19/protein.ff19SB.xml), with the settings of
// sbl-energy-amber: the same terms as ff14SB, plus CMAP (one grid per amino acid)
bool check_amber_ff19sb(const std::string &data_dir) {
    Parameters_loader parameters;
    parameters.set_file_name(data_dir + "force-fields/amber-ff19sb.xml");
    parameters.set_parameters_amber();
    parameters.load(false);

    Covalent_structure S;
    Conformation C;
    if (!load(data_dir + "pdb/ala5.pdb", parameters, S, C))
        return false;
    const std::vector<Covalent_structure> Ss(1, S);
    const std::vector<Conformation> Cs(1, C);

    std::cout << "\n"
              << std::left << std::setw(74) << "Amber ff19SB" << std::right << std::setw(26) << "value"
              << std::setw(26) << "reference" << std::endl;

    check_count("ala5: improper angles", count<Improper_angles_visitor>(Cs, Ss), 9);
    check_count("ala5: CMAP pairs", count<Cmap_pairs_visitor>(Cs, Ss), 3);
    check_value("ala5: bonds", value(Bonds()(Cs, Ss)), 120.77176834091436);
    check_value("ala5: bond angles", value(Angles()(Cs, Ss)), 50.875464273773204);
    check_value("ala5: proper torsions", value(Torsions()(Cs, Ss)), 4.7322377353443033);
    check_value("ala5: improper torsions", value(Impropers()(Cs, Ss)), 6.6425796535560995e-05);
    check_value("ala5: CMAP", value(Cmap()(Cs, Ss)), 1.8047514865462855);
    check_value("ala5: Lennard-Jones", value(LJ()(Cs, Ss)), 75.156608542270916);
    check_value("ala5: Coulomb", value(Coulomb()(Cs, Ss)), -14.142557129513655);
    check_value("ala5: total", value(Energy()(Cs, Ss)), 239.19833967513199);
    check_value("ala5: |gradient|^2 CMAP", gradient_squared_norm<Cmap>(Cs, Ss), 26.989669892027827);
    check_below("ala5: gradient vs central differences, CMAP", gradient_error<Cmap>(Cs, Ss), 1e-7);
    check_below("ala5 perturbed: gradient vs central differences, total", gradient_error<Energy>(perturbed(Cs), Ss), 1e-7);
    return true;
}

int main(int argc, char **argv) {
    const std::string force_field = argc < 3 ? "" : argv[2];
    if (force_field != "amber" && force_field != "amber-ff19sb" && force_field != "charmm") {
        std::cerr << "usage: " << argv[0] << " data_dir amber|amber-ff19sb|charmm" << std::endl;
        return 1;
    }
    const std::string data_dir = std::string(argv[1]) + "/";

    std::cout << std::setprecision(17);
    if (!(force_field == "amber" ? check_amber(data_dir) : force_field == "charmm" ? check_charmm(data_dir)
                                                                                   : check_amber_ff19sb(data_dir)))
        return 1;

    std::cout << "\n"
              << (n_failures == 0 ? "all checks passed" : std::to_string(n_failures) + " check(s) failed") << std::endl;
    return n_failures == 0 ? 0 : 1;
}
