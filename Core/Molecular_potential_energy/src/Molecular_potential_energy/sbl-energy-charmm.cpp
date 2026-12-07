//! \sbl_add_program_to_Applications{sbl-energy-charmm.exe, Computes the potential energy of a list of conformations using the CHARMM force field, Molecular_potential_energy}

// sbl-energy-charmm.exe -s structure.pdb --ff charmm36.xml [-c list-of-pdb-files.txt] [-t threshold [coulomb_threshold]] [--counts] [--time]
// The energy of each term, for each conformation: see Energy_program.hpp.

#include <SBL/CSB/Force_field_CHARMM.hpp>

#include "Energy_program.hpp"

int main(int argc, char *argv[]) {
    return run_energy_program<SBL::CSB::T_Force_field_CHARMM<>>(argc, argv);
}
