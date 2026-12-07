//! \sbl_add_program_to_Applications{sbl-energy-amber.exe, Computes the potential energy of a list of conformations using the Amber force field, Molecular_potential_energy}

// sbl-energy-amber.exe -s structure.pdb --ff amber-ff14sb.xml [-c list-of-pdb-files.txt] [-t threshold [coulomb_threshold]] [--counts] [--time]
// The energy of each term, for each conformation: see Energy_program.hpp.

#include <SBL/CSB/Force_field_Amber.hpp>

#include "Energy_program.hpp"

int main(int argc, char *argv[]) {
    return run_energy_program<SBL::CSB::T_Force_field_Amber<>>(argc, argv);
}
