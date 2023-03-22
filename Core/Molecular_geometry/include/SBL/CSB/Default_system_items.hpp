#pragma once

#include "Molecular_model.h"
#include "Molecular_chain.h"
#include "Molecular_residue.h"
#include "Molecular_atom.h"
#include "Molecular_secondary_structure_element.h"
#include "Molecular_SS_bond.h"

namespace SBL {
/** A default all-atom system items gathering wrappers
 * (needed to break the cyclic dependency)
 * that allow to define a model, chain, residue and atom type
 * from the types Molecular_model, Molecular_chain, Molecular_residue and Molecular_atom respectively.
 */
    struct Default_system_items{
        template <class System,class Point>
        struct Model_wrapper{
            typedef Molecular_model<System>         Type;
        };

        template <class System,class Point>
        struct Chain_wrapper{
            typedef Molecular_chain<System>         Type;
        };

        template <class System,class Point>
        struct Secondary_structure_element_wrapper{
            typedef Molecular_secondary_structure_element<System>         Type;
        };

        template <class System,class Point>
        struct SS_bond_wrapper{
            typedef Molecular_SS_bond<System>         Type;
        };

        template <class System,class Point>
        struct Residue_wrapper{
            typedef Molecular_residue<System>       Type;
        };

        template <class System,class Point>
        struct Atom_wrapper{
            typedef Molecular_atom<System,Point>  Type;
        };
    };
}// namespace SBL
