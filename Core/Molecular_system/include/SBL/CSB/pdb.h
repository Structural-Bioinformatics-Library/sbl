#pragma once

#include <sstream>

#include <boost/format.hpp>

namespace SBL {
  namespace PDB {
    template<class PDB_Atom>
    std::string
    get_atom_pdb_reduced_format(const PDB_Atom& atom)
    {
      std::stringstream buf(std::stringstream::out);
      buf <<  boost::format("%5d %4s%c%3s %c%4d%c")
          % atom.atom_serial_number()
          % atom.atom_name().c_str()
          % atom.alternate_location()
          % atom.residue_name().c_str()
          % atom.chain_identifier()
          % atom.residue_sequence_number()
          % atom.insertion_code();
      return buf.str();
    }
  } // namepsace PDB
}// namepsace SBL
