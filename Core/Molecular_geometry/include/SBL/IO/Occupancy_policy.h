#pragma once

namespace SBL {
    namespace IO {
        //TODO: should occupancy policy be CSB or IO namespace ?
        //! Enumeration of the different policies for the occupancy of an atom.
        //
        enum Occ_pol
        {
            OP_ALL = 1, //  all kind of occupancy is accepted
            OP_FORBIDDEN = 2,// there is no occupancy, no used
            OP_NONE = 3, // accept only if there is no occupancy.
            OP_MAX = 4, // accept only atoms with their maximal occupancy
            OP_MIN = 5, // accept only atoms with their minimal occupancy
            OP_LIST = 6 // not used
        };
    } // namespace IO
} // namespace SBL
