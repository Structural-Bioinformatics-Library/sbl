// Energy and gradient of several covalent structures, each with its own conformation: checks
// against the computation on one structure. Until 22 October 2026, this was the example
// example_molecular_potential_energy_multiple_structures_amber.
//
// usage: test_molecular_potential_energy_multiple_structures.exe ala5.pdb ala5-dimer.pdb amber-ff14sb.xml
//
// ala5-dimer.pdb holds ala5 (chain X) and its copy translated by (0, 0, 7) angstroms (chain Y), in
// the same atom order. Returns 1 if a check fails.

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

typedef SBL::CSB::MCS_HIT                 Covalent_structure_base;
typedef SBL::CSB::MCS_loader_biomols_HIT  Covalent_structure_loader;

typedef std::vector<double>                                               Conformation;
typedef SBL::CSB::T_Conformation_builder_cartesian_default<Conformation>  Conformation_builder;
typedef SBL::IO::T_Conformation_loader<Conformation_builder>              Conformations_loader;

typedef SBL::Models::T_Unit_system_traits_AKMA<double>                    UST_base;
typedef SBL::Models::T_Unit_system_traits_for_potential_energy<UST_base>  Unit_system_traits;

typedef SBL::IO::T_Potential_energy_parameters_loader<Covalent_structure_base, Unit_system_traits, double>  Parameters_loader;
typedef SBL::CSB::T_Molecular_covalent_structure_FF_parameterized_builder<Covalent_structure_base, Parameters_loader> Build_structure_parameters;
typedef Build_structure_parameters::Covalent_structure           Covalent_structure;

// Terms
typedef SBL::CSB::T_Molecular_potential_energy_bonded_contribution<Conformation, Covalent_structure>       Bonded;
typedef SBL::CSB::T_Molecular_potential_energy_Lennard_Jones_term<Conformation, Covalent_structure>        LJ_term;
typedef SBL::CSB::T_Molecular_potential_energy_electrostatic_term<Conformation, Covalent_structure>        Coulomb_term;

// Visitors over the pairs of particles
typedef SBL::CSB::T_Unbonded_particles_visitor<Covalent_structure>                                                     Pairs_visitor;
typedef SBL::CSB::T_Unbonded_particles_with_threshold_visitor<Covalent_structure, Conformation>                        Pairs_threshold_visitor;
typedef SBL::CSB::T_Unbonded_particles_visitor<Covalent_structure, false>                                              Inter_visitor;
typedef SBL::CSB::T_Unbonded_particles_with_threshold_visitor<Covalent_structure, Conformation, false>                 Inter_threshold_visitor;
typedef Pairs_visitor::Particle_handles_pair                                                                           Particle_handles_pair;

// Contributions and energies
typedef SBL::CSB::T_Molecular_potential_energy_contribution<Pairs_visitor, LJ_term>                                    LJ;
typedef SBL::CSB::T_Molecular_potential_energy_contribution<Pairs_visitor, Coulomb_term>                               Coulomb;
typedef SBL::CSB::T_Molecular_potential_energy_contribution<Pairs_threshold_visitor, LJ_term, Coulomb_term>            Non_bonded_threshold;
typedef SBL::CSB::T_Molecular_potential_energy_contribution<Inter_visitor, LJ_term>                                    Inter_LJ;
typedef SBL::CSB::T_Molecular_potential_energy_contribution<Inter_visitor, Coulomb_term>                               Inter_Coulomb;
typedef SBL::CSB::T_Molecular_potential_energy_contribution<Inter_threshold_visitor, LJ_term, Coulomb_term>            Inter_threshold;
typedef SBL::CSB::T_Molecular_potential_energy<Bonded, LJ, Coulomb>                                                    Energy;
typedef SBL::CSB::T_Molecular_potential_energy<Inter_LJ, Inter_Coulomb>                                                Inter_energy;

// Gradients: one per structure, given by the energies, energy(Cs, Ss, gradients)
typedef Energy::Molar_energy_gradients                                                                                 Gradients;

template <class Quantity>
double value(const Quantity& e) { return Unit_system_traits::value(e); }

// One conformation or one covalent structure, as the vector the energies take (a copy).
template <class T>
std::vector<T> one(const T& x) { return std::vector<T>(1, x); }

static int n_failures = 0;

void check(const std::string& what, double v, double reference)
{
  const bool ok = std::abs(v - reference) <= std::max(1e-6, 1e-9 * std::abs(reference));
  std::cout << (ok ? "ok    " : "FAIL  ") << std::left << std::setw(48) << what << std::right
            << std::setw(18) << v << std::setw(18) << reference << std::endl;
  if(!ok)
    n_failures++;
}

// Loads the covalent structure and the first conformation of a PDB file; false if they do not match.
bool load(const std::string& pdb, const Parameters_loader &parameters, Covalent_structure& S, Conformation& C)
{
  Covalent_structure_loader covalent_loader;
  covalent_loader.set_loaded_file_paths({pdb});
  covalent_loader.set_loaded_hydrogens(true);
  covalent_loader.load(false, std::cout);
  if(covalent_loader.get_molecular_covalent_structures().empty()) {
    std::cerr << pdb << ": covalent structure not built" << std::endl;
    return false;
  }

  Conformations_loader conformations_loader;
  conformations_loader.get_molecular_system_loader().set_loaded_file_paths({pdb});
  conformations_loader.get_molecular_system_loader().set_loaded_hydrogens(true);
  conformations_loader.load(false, std::cout);
  if(conformations_loader.get_conformations().empty() || conformations_loader.get_conformations()[0].empty()) {
    std::cerr << pdb << ": no conformation loaded" << std::endl;
    return false;
  }

  const Covalent_structure_base& S_base = covalent_loader.get_molecular_covalent_structures()[0];
  C = conformations_loader.get_conformations()[0][0];
  if(S_base.get_number_of_embedded_particles() != C.size() / 3) {
    std::cerr << pdb << ": " << C.size() / 3 << " atoms read but " << S_base.get_number_of_embedded_particles()
              << " matched to the covalent structure" << std::endl;
    return false;
  }
  S = Covalent_structure(S_base, parameters);
  return true;
}

Conformation translated(const Conformation& C, double dx, double dy, double dz)
{
  Conformation T(C);
  for(std::size_t i = 0; i + 2 < T.size(); i += 3) {
    T[i] += dx;
    T[i + 1] += dy;
    T[i + 2] += dz;
  }
  return T;
}

// Largest difference between the analytic gradients of EnergyFunction and its central differences,
// of step h angstroms, over all the coordinates of all the structures.
template <class EnergyFunction>
double gradient_error(const std::vector<Conformation>& Cs, const std::vector<Covalent_structure>& Ss, double h = 1e-5)
{
  Gradients gradients;
  EnergyFunction()(Cs, Ss, gradients);
  std::vector<Conformation> Cx(Cs);
  double error = 0;
  for(std::size_t k = 0; k < Cs.size(); k++)
    for(std::size_t i = 0; i < Cs[k].size(); i++) {
      Cx[k][i] = Cs[k][i] + h;
      const double e_plus = value(EnergyFunction()(Cx, Ss));
      Cx[k][i] = Cs[k][i] - h;
      const double e_minus = value(EnergyFunction()(Cx, Ss));
      Cx[k][i] = Cs[k][i];
      error = std::max(error, std::abs(value(gradients[k][i]) - (e_plus - e_minus) / (2 * h)));
    }
  return error;
}

// LJ + Coulomb between structures by explicit loops over their pairs.
double inter_reference(const std::vector<Conformation>& Cs, const std::vector<Covalent_structure>& Ss)
{
  LJ_term lj;
  Coulomb_term qq;
  double e = 0;
  for(unsigned i = 0; i < Ss.size(); i++)
    for(unsigned j = i + 1; j < Ss.size(); j++)
      for(unsigned p = 0; p < Ss[i].get_number_of_particles(); p++)
        for(unsigned q = 0; q < Ss[j].get_number_of_particles(); q++) {
          const Particle_handles_pair h({i, p}, {j, q});
          LJ_term::Molar_energy_quantity e_pair = 0;  // the terms add their energy to it
          lj(Cs, Ss, h, e_pair);
          qq(Cs, Ss, h, e_pair);
          e += value(e_pair);
        }
  return e;
}

int main(int argc, char** argv)
{
  if(argc < 4) {
    std::cerr << "usage: " << argv[0] << " ala5.pdb ala5-dimer.pdb amber-ff14sb.xml" << std::endl;
    return 1;
  }

  Parameters_loader parameters;
  parameters.set_file_name(argv[3]);
  parameters.set_parameters_amber();
  parameters.load(false);

  // Each structure is built from the loaded force field, with its own parameter tables
  Covalent_structure S, S_dimer;
  Conformation C, C_dimer;
  if(!load(argv[1], parameters, S, C) || !load(argv[2], parameters, S_dimer, C_dimer))
    return 1;
  if(C_dimer.size() != 2 * C.size()) {
    std::cerr << argv[2] << " is not two copies of " << argv[1] << std::endl;
    return 1;
  }

  std::cout << std::setprecision(10);
  std::cout << "\n      " << std::left << std::setw(48) << "check" << std::right << std::setw(18) << "value"
            << std::setw(18) << "reference" << std::endl;

  // 1. Two structures, ala5 and its copy: the two halves of the dimer conformation, so that both
  //    computations read the same coordinates.
  const std::vector<Covalent_structure> Ss = {S, S};
  const std::vector<Conformation> Cs = {Conformation(C_dimer.begin(), C_dimer.begin() + C.size()),
                                        Conformation(C_dimer.begin() + C.size(), C_dimer.end())};

  check("bonded = sum over the structures", value(Bonded()(Cs, Ss)),
        value(Bonded()(one(Cs[0]), one(S))) + value(Bonded()(one(Cs[1]), one(S))));
  check("inter LJ = LJ(dimer) - LJ(copies)", value(Inter_LJ()(Cs, Ss)),
        value(LJ()(one(C_dimer), one(S_dimer))) - value(LJ()(one(Cs[0]), one(S))) - value(LJ()(one(Cs[1]), one(S))));
  check("inter Coulomb = Coulomb(dimer) - Coulomb(copies)", value(Inter_Coulomb()(Cs, Ss)),
        value(Coulomb()(one(C_dimer), one(S_dimer))) - value(Coulomb()(one(Cs[0]), one(S))) - value(Coulomb()(one(Cs[1]), one(S))));
  check("LJ, two structures = LJ(dimer)", value(LJ()(Cs, Ss)), value(LJ()(one(C_dimer), one(S_dimer))));
  check("total, two structures = total(dimer)", value(Energy()(Cs, Ss)), value(Energy()(one(C_dimer), one(S_dimer))));

  // 2. Threshold visitor (the threshold is a distance): the dimer as one structure and as
  //    two structures
  const std::vector<Covalent_structure> Ss_dimer(1, S_dimer);
  const std::vector<Conformation> Cs_dimer(1, C_dimer);
  for(double cutoff : {4., 6., 8., 12.}) {
    const Non_bonded_threshold non_bonded(Pairs_threshold_visitor{cutoff});
    const double e_one = value(non_bonded(Cs_dimer, Ss_dimer));
    check("threshold " + std::to_string((int)cutoff) + " A, two structures = dimer", value(non_bonded(Cs, Ss)), e_one);
  }

  // 3. Between structures, with an empty structure among them
  const std::vector<Covalent_structure> Ss4 = {S, Covalent_structure(), S, S};
  const std::vector<Conformation> Cs4 = {C, Conformation(), translated(C, 0, 0, 7), translated(C, 0, 9, 14)};
  check("4 structures: inter visitor = explicit loops",
        value(Inter_LJ()(Cs4, Ss4)) + value(Inter_Coulomb()(Cs4, Ss4)), inter_reference(Cs4, Ss4));
  check("4 structures: all pairs = per structure + inter",
        value(LJ()(Cs4, Ss4)) + value(Coulomb()(Cs4, Ss4)),
        value(LJ()(one(Cs4[0]), one(S))) + value(Coulomb()(one(Cs4[0]), one(S))) +
        value(LJ()(one(Cs4[2]), one(S))) + value(Coulomb()(one(Cs4[2]), one(S))) +
        value(LJ()(one(Cs4[3]), one(S))) + value(Coulomb()(one(Cs4[3]), one(S))) + inter_reference(Cs4, Ss4));

  //    The same with the threshold visitor between structures only: all the pairs without threshold
  //    or with a threshold beyond the largest distance, and with a threshold, the pairs of all the
  //    structures = those of each structure + those between them
  check("4 structures: inter threshold visitor, no threshold = explicit loops",
        value(Inter_threshold(Inter_threshold_visitor{0})(Cs4, Ss4)), inter_reference(Cs4, Ss4));
  check("4 structures: inter threshold visitor, 100 A = explicit loops",
        value(Inter_threshold(Inter_threshold_visitor{100})(Cs4, Ss4)), inter_reference(Cs4, Ss4));
  for(double cutoff : {6., 8.}) {
    const Non_bonded_threshold non_bonded(Pairs_threshold_visitor{cutoff});
    double sum = value(Inter_threshold(Inter_threshold_visitor{cutoff})(Cs4, Ss4));
    for(std::size_t k : {0, 2, 3})
      sum += value(non_bonded(one(Cs4[k]), one(S)));
    check("4 structures, threshold " + std::to_string((int)cutoff) + " A: all = per structure + inter", value(non_bonded(Cs4, Ss4)), sum);
  }

  // 4. Gradients, one per structure. The dimer as two structures has the gradient of the dimer
  //    as one structure, cut in two.
  {
    Gradients gradients_two, gradients_one;
    Energy()(Cs, Ss, gradients_two);
    Energy()(Cs_dimer, Ss_dimer, gradients_one);
    double difference = 0, largest = 0;
    for(std::size_t i = 0; i < gradients_one[0].size(); i++) {
      const std::size_t k = i < C.size() ? 0 : 1, j = i < C.size() ? i : i - C.size();
      difference = std::max(difference, std::abs(value(gradients_two[k][j]) - value(gradients_one[0][i])));
      largest = std::max(largest, std::abs(value(gradients_one[0][i])));
    }
    check("gradient, two structures = dimer (max difference)", difference / largest, 0);
  }
  //    Analytic = central differences (step 1e-5 A), with an empty structure among the four
  check("gradient = central differences, 4 structures", gradient_error<Energy>(Cs4, Ss4), 0);
  check("inter gradient = central differences, 4 structures", gradient_error<Inter_energy>(Cs4, Ss4), 0);

  std::cout << "\n" << (n_failures == 0 ? "all checks passed" : std::to_string(n_failures) + " check(s) failed") << std::endl;
  return n_failures == 0 ? 0 : 1;
}
