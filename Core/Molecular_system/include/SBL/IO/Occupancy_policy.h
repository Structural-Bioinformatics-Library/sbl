#pragma once

namespace SBL {
  namespace IO {
    //! Enumeration of the different policies for the occupancy of an atom.
    // It involves occupancy factors, alternate locations and b factor limit
    enum Occ_pol
    {
      // Do not discard atoms based on occupancy factor
      OP_ALL = 1,
      // Accept only if there is no occupancy
      OP_NONE = 2,
      // Accept only alternate atoms with their maximal occupancy,
      // if several values are at the maximal occupancy take the alternate with the minimal b factor
      // if several values with the minimal b factor, take the first value
      OP_MAX = 3,
      // Accept only alternate atoms with their minimal occupancy,
      // if several values are at the maximal occupancy take the alternate with the minimal b factor
      // if several values with the minimal b factor, take the first value
      OP_MIN = 4,
      // Not used, nor considered
      OP_LIST = 5
    };
  } // namespace IO
} // namespace SBL
