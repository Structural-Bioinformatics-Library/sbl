#pragma once

namespace SBL {
    namespace IO {
        //! Enumeration of the different policies for the occupancy of an atom.
        //
        enum Occ_pol
        {
            // TODO : remove OP_ALL and say why not needed
            OP_ALL = 1, //  all kind of occupancy is accepted
            // TODO : If no occupancy factor in the pdb file set occupancy to 1.
            // TODO : Veridy that there is no alterante
            OP_FORBIDDEN = 2,// there is no occupancy, no used
            OP_NONE = 3, // accept only if there is no occupancy.
            OP_MAX = 4, // accept only atoms with their maximal occupancy
            OP_MIN = 5, // accept only atoms with their minimal occupancy
            OP_LIST = 6 // not used
        };
    } // namespace IO
} // namespace SBL
