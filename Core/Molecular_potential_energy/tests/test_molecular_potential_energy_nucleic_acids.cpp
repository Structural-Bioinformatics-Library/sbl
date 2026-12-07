// Nucleic acids with Amber: the energy of each term of a DNA and of an RNA, against OpenMM.
//
// usage: test_molecular_potential_energy_nucleic_acids.exe data_dir
//
// data_dir holds force-fields/amber14-all.xml of OpenMM (ff14SB for proteins, OL15 for DNA, OL3 for RNA and Lipid17, read through
// its <Include>), and the structures, prepared with OpenMM by sbl-pdb-fix-atomic-completeness.py
// --ff-file amber14-all.xml:
// - pdb/1bna-amber14.pdb: the DNA dodecamer of 1BNA, two strands of 12 nucleotides;
// - pdb/2koc-amber14.pdb: the RNA hairpin of 2KOC (model 1, 14 nucleotides), without the phosphate of its 5' end,
//   which no residue of Amber has.
// The reference values are those of OpenMM 8.6.1 (sbl-compare-energies-openmm.py --as-is, 13 November 2026):
// the covalent structures of the nucleotides (atoms, bonds, 5' and 3' ends) are those of the residues of Amber.
// Returns 1 if a check fails.

#include <cmath>
#include <iomanip>
#include <iostream>
#include <set>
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

// The types of the program sbl-energy-amber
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

typedef T_Bonded_particles_visitor<Covalent_structure> Bonds_visitor;
typedef T_Bond_angles_visitor<Covalent_structure> Bond_angles_visitor;
typedef T_Dihedral_angles_visitor<Covalent_structure> Dihedral_angles_visitor;
typedef T_Improper_angles_visitor<Covalent_structure> Improper_angles_visitor;
typedef T_Unbonded_particles_visitor<Covalent_structure> Pairs_visitor;

typedef T_Molecular_potential_energy_contribution<Bonds_visitor, T_Molecular_potential_energy_bond_length_term_harmonic<Conformation, Covalent_structure>> Bonds;
typedef T_Molecular_potential_energy_contribution<Bond_angles_visitor, T_Molecular_potential_energy_bond_angle_term_harmonic<Conformation, Covalent_structure>> Angles;
typedef T_Molecular_potential_energy_contribution<Dihedral_angles_visitor, T_Molecular_potential_energy_torsion_angle_term_periodic<Conformation, Covalent_structure>> Torsions;
typedef T_Molecular_potential_energy_contribution<Improper_angles_visitor, T_Molecular_potential_energy_improper_angle_term<Conformation, Covalent_structure>> Impropers;
typedef T_Molecular_potential_energy_contribution<Pairs_visitor, T_Molecular_potential_energy_Lennard_Jones_term<Conformation, Covalent_structure>> LJ;
typedef T_Molecular_potential_energy_contribution<Pairs_visitor, T_Molecular_potential_energy_electrostatic_term<Conformation, Covalent_structure>> Coulomb;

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

template <class Quantity>
double value(const Quantity &q) { return Unit_system_traits::value(q); }

template <class Visitor>
long count(const std::vector<Conformation> &Cs, const std::vector<Covalent_structure> &Ss) {
    return std::lround(value(T_Molecular_potential_energy_contribution<Visitor, Count_term>()(Cs, Ss)));
}

static int n_failures = 0;

void report(bool ok, const std::string &what, double v, double reference) {
    std::cout << (ok ? "ok    " : "FAIL  ") << std::left << std::setw(56) << what << std::right << std::setw(22) << v << std::setw(22) << reference << std::endl;
    if (!ok)
        n_failures++;
}

void check(bool ok, const std::string &what) { report(ok, what, ok, 1); }

// OpenMM prints 6 decimals: 1e-4 kcal/mol, or 1e-7 relative
void check_openmm(const std::string &what, double v, double reference) {
    report(std::abs(v - reference) <= std::max(1e-4, 1e-7 * std::abs(reference)), what, v, reference);
}

// The values of OpenMM: numbers of particles, bonds, angles, dihedrals (all those of the bond graph) and impropers;
// energies of the bonds, angles, propers, impropers, Lennard-Jones and Coulomb terms (kcal/mol)
struct Reference {
    std::string file;
    std::string first_residue, last_residue; // the names of the ends of the first chain
    long particles, bonds, angles, dihedrals, impropers;
    double e_bonds, e_angles, e_propers, e_impropers, e_lj, e_coulomb;
};

void check_structure(const std::string &data_dir, const Parameters_loader &parameters, const Reference &r) {
    const std::string pdb = data_dir + r.file;
    std::cout << "\n-- " << r.file << std::endl;

    Covalent_structure_loader covalent_loader;
    covalent_loader.set_loaded_file_paths({pdb});
    covalent_loader.set_loaded_hydrogens(true);
    covalent_loader.load(false, std::cout);
    Conformations_loader conformations_loader;
    conformations_loader.get_molecular_system_loader().set_loaded_file_paths({pdb});
    conformations_loader.get_molecular_system_loader().set_loaded_hydrogens(true);
    conformations_loader.load(false, std::cout);
    if (covalent_loader.get_molecular_covalent_structures().empty() || conformations_loader.get_conformations().empty()) {
        check(false, "loaded");
        return;
    }
    const Covalent_structure_base &S_base = covalent_loader.get_molecular_covalent_structures()[0];
    const Conformation &C = conformations_loader.get_conformations()[0][0];

    // The covalent structure: every atom of the file is a particle, and every particle has an atom (no particle of
    // the builder missing from the residues of Amber); the ends of the chains are named as in Amber (DC5, DG3...)
    check(S_base.get_number_of_embedded_particles() == C.size() / 3, "every atom of the file matched to a particle");
    check(S_base.get_number_of_particles() == S_base.get_number_of_embedded_particles(), "every particle embedded (no particle without atom)");
    std::set<std::string> residue_names;
    for (auto v : boost::make_iterator_range(boost::vertices(S_base.get_graph())))
        residue_names.insert(S_base.get_graph()[v].res_name);
    check(residue_names.count(r.first_residue) && residue_names.count(r.last_residue), "ends named " + r.first_residue + " and " + r.last_residue);

    // The parameterized covalent structure throws if the force field does not cover a particle or a tuple
    const std::vector<Covalent_structure> Ss(1, Covalent_structure(S_base, parameters));
    const std::vector<Conformation> Cs(1, C);

    report(long(C.size() / 3) == r.particles, "particles", C.size() / 3, r.particles);
    report(count<Bonds_visitor>(Cs, Ss) == r.bonds, "bonds", count<Bonds_visitor>(Cs, Ss), r.bonds);
    report(count<Bond_angles_visitor>(Cs, Ss) == r.angles, "bond angles", count<Bond_angles_visitor>(Cs, Ss), r.angles);
    report(count<Dihedral_angles_visitor>(Cs, Ss) == r.dihedrals, "dihedral angles", count<Dihedral_angles_visitor>(Cs, Ss), r.dihedrals);
    report(count<Improper_angles_visitor>(Cs, Ss) == r.impropers, "improper angles", count<Improper_angles_visitor>(Cs, Ss), r.impropers);

    check_openmm("bonds (kcal/mol)", value(Bonds()(Cs, Ss)), r.e_bonds);
    check_openmm("bond angles", value(Angles()(Cs, Ss)), r.e_angles);
    check_openmm("proper torsions", value(Torsions()(Cs, Ss)), r.e_propers);
    check_openmm("improper torsions", value(Impropers()(Cs, Ss)), r.e_impropers);
    check_openmm("Lennard-Jones", value(LJ()(Cs, Ss)), r.e_lj);
    check_openmm("Coulomb", value(Coulomb()(Cs, Ss)), r.e_coulomb);
}

int main(int argc, char **argv) {
    if (argc < 2) {
        std::cerr << "usage: " << argv[0] << " data_dir" << std::endl;
        return 1;
    }
    const std::string data_dir = std::string(argv[1]) + "/";
    std::cout << std::setprecision(12);

    // Amber, with the settings of sbl-energy-amber; the file includes ff14SB, OL15, OL3 and Lipid17
    Parameters_loader parameters;
    parameters.set_file_name(data_dir + "force-fields/amber14-all.xml");
    parameters.set_parameters_amber();
    parameters.load(false);

    check_structure(data_dir, parameters, {"pdb/1bna-amber14.pdb", "DC5", "DG3", 758, 816, 1476, 2156, 140,
                                           86.010676, 192.237625, 618.730043, 1.910278, -109.040285, 622.244122});
    check_structure(data_dir, parameters, {"pdb/2koc-amber14.pdb", "G5", "C3", 447, 480, 857, 1280, 83,
                                           20.183786, 55.068782, 330.298215, 0.383572, -62.351120, -746.550175});

    std::cout << "\n"
              << (n_failures == 0 ? "all checks passed" : std::to_string(n_failures) + " check(s) failed") << std::endl;
    return n_failures == 0 ? 0 : 1;
}
