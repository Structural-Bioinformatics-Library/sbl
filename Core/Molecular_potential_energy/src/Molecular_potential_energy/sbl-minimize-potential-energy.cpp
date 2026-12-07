//! \sbl_add_program_to_Applications{sbl-minimize-potential-energy.exe, Minimizes the potential energy of a protein with the Amber or CHARMM force field, Molecular_potential_energy}

// sbl-minimize-potential-energy.exe -s protein.pdb --ff amber|charmm -p parameters.xml [-t threshold [coulomb_threshold]] [--rms-gradient g]
//                  [--max-evaluations n] [-o prefix] [--trajectory-every k] [--print-every k]
// The energy minimized with L-BFGS: see Minimization_program.hpp.

#include <SBL/CSB/Force_field_Amber.hpp>
#include <SBL/CSB/Force_field_CHARMM.hpp>

#include "Minimization_program.hpp"

int main(int argc, char *argv[]) {
    const Minimization_options options = parse_minimization_command_line(argc, argv);
    if (options.force_field == "amber")
        return run_minimization<SBL::CSB::T_Force_field_Amber<>>(options);
    if (options.force_field == "charmm")
        return run_minimization<SBL::CSB::T_Force_field_CHARMM<>>(options);
    std::cerr << "--ff " << options.force_field << ": unknown force field (amber or charmm)" << std::endl;
    return EXIT_FAILURE;
}
