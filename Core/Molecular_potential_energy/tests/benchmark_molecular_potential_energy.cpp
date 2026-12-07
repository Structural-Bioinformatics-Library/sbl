// Timing of the Amber energy and of its gradient: best time of 7 runs, in milliseconds. Not a test
// (no reference value, no CTest): run it before and after a change, on the same machine.
//
// usage: benchmark_molecular_potential_energy.exe structure.pdb amber-ff14sb.xml
//
// The measures of doc/notes/molecular_potential_energy.md (section 5.12) are on 62 copies of ala5,
// written by benchmark_make_copies.py:
//   python3 benchmark_make_copies.py ../data/pdb/ala5.pdb ala5x62.pdb
//   benchmark_molecular_potential_energy.exe ala5x62.pdb ../data/force-fields/amber-ff14sb.xml
// Each line gives the energy, which must not change with the code.

#include <algorithm>
#include <chrono>
#include <cstdio>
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

// The types of sbl-energy-amber
typedef SBL::CSB::MCS_HIT                                                 Covalent_structure_base;
typedef SBL::CSB::MCS_loader_biomols_HIT                                  Covalent_structure_loader;
typedef std::vector<double>                                               Conformation;
typedef SBL::CSB::T_Conformation_builder_cartesian_default<Conformation>  Conformation_builder;
typedef SBL::IO::T_Conformation_loader<Conformation_builder>              Conformations_loader;
typedef SBL::Models::T_Unit_system_traits_AKMA<double>                    UST_base;
typedef SBL::Models::T_Unit_system_traits_for_potential_energy<UST_base>  Unit_system_traits;

typedef SBL::IO::T_Potential_energy_parameters_loader<Covalent_structure_base, Unit_system_traits, double>  Parameters_loader;
typedef SBL::CSB::T_Molecular_covalent_structure_FF_parameterized_builder<Covalent_structure_base, Parameters_loader> Build_structure_parameters;
typedef Build_structure_parameters::Covalent_structure           Covalent_structure;

using namespace SBL::CSB;

typedef T_Unbonded_particles_visitor<Covalent_structure>                                        Pairs_visitor;
typedef T_Unbonded_particles_with_threshold_visitor<Covalent_structure, Conformation>            Threshold_visitor;
typedef T_Molecular_potential_energy_bonded_contribution<Conformation, Covalent_structure> Bonded;
typedef T_Molecular_potential_energy_Lennard_Jones_term<Conformation, Covalent_structure>      LJ_term;
typedef T_Molecular_potential_energy_electrostatic_term<Conformation, Covalent_structure>      Coulomb_term;
typedef T_Molecular_potential_energy_LJ_and_Coulomb_term<Conformation, Covalent_structure>     LJ_and_Coulomb_term;
typedef T_Molecular_potential_energy_contribution<Threshold_visitor, LJ_and_Coulomb_term>        Non_bonded_threshold;

typedef T_Molecular_potential_energy<Bonded, T_Molecular_potential_energy_contribution<Pairs_visitor, LJ_term, Coulomb_term>> Energy_two_terms;
typedef T_Molecular_potential_energy<Bonded, T_Molecular_potential_energy_contribution<Pairs_visitor, LJ_and_Coulomb_term>>  Energy;
typedef T_Molecular_potential_energy<Bonded, Non_bonded_threshold>                                                            Energy_threshold;

// Best time of 7 runs of f, in milliseconds
template <class Function>
double best_time(Function f)
{
  double best = 1e300;
  for(int k = 0; k < 7; k++) {
    const auto start = std::chrono::steady_clock::now();
    f();
    best = std::min(best, std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - start).count());
  }
  return best;
}

int main(int argc, char** argv)
{
  if(argc < 3) {
    std::cerr << "usage: " << argv[0] << " structure.pdb amber-ff14sb.xml" << std::endl;
    return 1;
  }

  Parameters_loader parameters;
  parameters.set_file_name(argv[2]);
  parameters.set_parameters_amber();
  parameters.load(false);

  Covalent_structure_loader covalent_loader;
  covalent_loader.set_loaded_file_paths({argv[1]});
  covalent_loader.set_loaded_hydrogens(true);
  covalent_loader.load(false, std::cout);
  Conformations_loader conformations_loader;
  conformations_loader.get_molecular_system_loader().set_loaded_file_paths({argv[1]});
  conformations_loader.get_molecular_system_loader().set_loaded_hydrogens(true);
  conformations_loader.load(false, std::cout);
  if(covalent_loader.get_molecular_covalent_structures().empty() || conformations_loader.get_conformations().empty() || conformations_loader.get_conformations()[0].empty()) {
    std::cerr << argv[1] << ": no structure or no conformation loaded" << std::endl;
    return 1;
  }

  const auto start = std::chrono::steady_clock::now();
  const std::vector<Covalent_structure> Ss = {Covalent_structure(covalent_loader.get_molecular_covalent_structures()[0], parameters)};
  const double build_time = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - start).count();

  const std::vector<Conformation> Cs(1, conformations_loader.get_conformations()[0][0]);
  const std::size_t n = Ss[0].get_number_of_embedded_particles();
  if(Cs[0].size() != 3 * n) {
    std::cerr << argv[1] << ": the conformation has " << Cs[0].size() / 3 << " atoms, the structure " << n << " placed particles" << std::endl;
    return 1;
  }
  std::printf("%zu particles, %zu pairs\n", n, n * (n - 1) / 2);

  Energy_two_terms energy_two_terms;
  Energy energy;
  Energy_threshold energy_threshold(Bonded(), Non_bonded_threshold(Threshold_visitor(0.)));
  Energy::Molar_energy_gradients gradients;
  double e_two_terms = 0, e = 0, e_threshold = 0, e_gradient = 0;
  const double t_two_terms = best_time([&] { e_two_terms = Unit_system_traits::value(energy_two_terms(Cs, Ss)); });
  const double t = best_time([&] { e = Unit_system_traits::value(energy(Cs, Ss)); });
  const double t_threshold = best_time([&] { e_threshold = Unit_system_traits::value(energy_threshold(Cs, Ss)); });
  const double t_gradient = best_time([&] { e_gradient = Unit_system_traits::value(energy(Cs, Ss, gradients)); });
  double gradient_squared_norm = 0;
  for(const auto& g : gradients)
    for(const auto& x : g)
      gradient_squared_norm += Unit_system_traits::value(x) * Unit_system_traits::value(x);

  std::printf("Parameterized structure (one build)  %8.1f ms\n", build_time);
  std::printf("energy, LJ and Coulomb as two terms   %8.1f ms  E = %.10g\n", t_two_terms, e_two_terms);
  std::printf("energy, LJ_and_Coulomb term           %8.1f ms  E = %.10g\n", t, e);
  std::printf("energy, threshold visitor at 0        %8.1f ms  E = %.10g\n", t_threshold, e_threshold);
  std::printf("energy and gradient                   %8.1f ms  E = %.10g  |gradient|^2 = %.10g\n", t_gradient, e_gradient, gradient_squared_norm);
  return 0;
}
