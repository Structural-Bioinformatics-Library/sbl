// Copyright (c) 2008-2014 Inria Sophia Antipolis - Méditerranée (France).
// All rights reserved.
//
// This file is part of the STRUCTURAL BIOINFORMATICS LIBRARY (SBL, see http://sbl.inria.fr).
// Inria freely grants, for the duration of the copyright, the worldwide non-exclusive right
// to use this file for non-commercial research purposes only.
// This file remains at your institution and is not published, distributed,
// or otherwise transferred or made available to other than institution employees
// and students involved in research under your supervision.
//
// NO COMMERCIAL USE, EXPLOITATION NOR DISTRIBUTION IS AUTHORIZED BY THIS LICENSE.
// PLEASE CONTACT Inria IF SUCH USE IS DESIRED (sbl-contact@inria.fr).
//
// This file is provided "as is" and user undertakes to use the file on its own and entire liability.
// Any express or implied warranties, including, but not limited to, the implied warranties of merchantability
// and fitness for a particular purpose are disclaimed.
//
// You should have received a copy of the license along with SBL (see LICENSE.txt).
// If not, see <http://sbl.inria.fr/license>
//
// Author(s)     : Frédéric Cazals <frederic.cazals@inria.fr>
//                 Tom Dreyfus <tom.dreyfus@inria.fr>
//
//

#ifndef _SBL_CSB_COVALENT_STRUCTURE_BUILDER_FOR_BLN69_HPP_
#define _SBL_CSB_COVALENT_STRUCTURE_BUILDER_FOR_BLN69_HPP_

/** \file Covalent_structure_builder_for_BLN69.hpp
   \brief Functor building the covalent structure of BLN69.
   \author Frederic Cazals and Tom Dreyfus and Nelson Feyeux
   \details
   <b>Namespace</b>: SBL::CSB\n
*/

#include <string>

namespace SBL::CSB {

    /**
       \sbl_add_package_main_class{Molecular_potential_energy, T_Covalent_structure_builder_for_BLN69,

       Builds the covalent structure of BLN69.,

       \details A chain of 69 beads\, B (hydrophobic)\, L (hydrophilic) or N (neutral)\, bonded to the next one. The beads
       are named "B"\, "L" and "N": the force field (bln69.xml) types them as the residues B\, L and N\, whose atom is
       B\, L or N. The i-th bead has the coordinates 3i\, 3i+1 and 3i+2 of the conformation.

       \tparam CovalentStructure The covalent structure\, as defined in the package \sbl_ref_package{Molecular_covalent_structure}
       }
    */
    template <class CovalentStructure>
    class T_Covalent_structure_builder_for_BLN69 {
    public:
        //! The sequence of BLN69
        static std::string sequence() {
            return "BBBBBBBBBNNNLBLBLBLBNNNBBBBBBBBBNNNLBLBLBLBNNNBBBBBBBBBNNNLBLBLBLBLBL";
        }

        void operator()(CovalentStructure &S) const {
            const std::string beads = sequence();
            for (unsigned i = 0; i < beads.size(); i++) {
                typename CovalentStructure::Particle_rep p = S.add_particle(std::string(1, beads[i]));
                // A particle without position is not embedded, and is skipped by all the visitors (bug B26)
                S.set_particle_linear_position(p, i);
                if (i > 0)
                    S.add_bond(i - 1, i);
            }
        }
    };

} // namespace SBL::CSB

#endif // _SBL_CSB_COVALENT_STRUCTURE_BUILDER_FOR_BLN69_HPP_
