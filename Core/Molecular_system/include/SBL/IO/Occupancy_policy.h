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
      OP_FORBIDDEN = 2,// there is no occupancy, no used
      OP_NONE = 3, // accept only if there is no occupancy.
      // Accept only alternate atoms with their maximal occupancy,
      // if several values are at the maximal occupancy take the alternate with the minimal b factor
      // if several values with the minimal b factor, take the first value
      OP_MAX = 4,
      // Accept only alternate atoms with their minimal occupancy,
      // if several values are at the maximal occupancy take the alternate with the minimal b factor
      // if several values with the minimal b factor, take the first value
      OP_MIN = 5,
      OP_LIST = 6 // not used
    };
  } // namespace IO
} // namespace SBL
