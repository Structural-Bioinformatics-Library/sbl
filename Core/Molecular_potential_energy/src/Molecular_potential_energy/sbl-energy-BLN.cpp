//! \sbl_add_program_to_Applications{sbl-energy-BLN.exe, Computes the potential energy of a list of conformations using the BLN force field, Molecular_potential_energy}

// sbl-energy-BLN.exe -C conformations.txt --ff bln69.xml [--counts] [--time]
// The energy of each term, for each conformation: see Energy_program.hpp.

#include <SBL/CSB/Force_field_BLN.hpp>

#include "Energy_program.hpp"

int main(int argc, char *argv[]) {
    return run_energy_program<SBL::CSB::T_Force_field_BLN<>>(argc, argv);
}
