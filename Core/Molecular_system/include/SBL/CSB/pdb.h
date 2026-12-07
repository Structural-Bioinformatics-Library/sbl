#pragma once

#include <sstream>

#include <boost/format.hpp>

#define NO_CHARGE 66

namespace SBL {
  namespace PDB {
    // xyz: in case one would like to use coordinats from the conformation -- if any
      template<class PDB_Atom>
      std::string      get_atom_pdb_format(const PDB_Atom& atom, double* xyz=NULL)
      {
	double x, y, z;
	
	if (xyz == NULL){x = atom.x(); y = atom.y(); z = atom.z();}
	else            {x = xyz[0]; y= xyz[1]; z = xyz[2];}

        std::stringstream buf(std::stringstream::out);
        buf << ( !atom.is_hetatm() ? "ATOM  ":"HETATM" );
        buf <<  boost::format("%5d %4s%c%3s %c%4d%c   %8.3f%8.3f%8.3f%6.2f%6.2f          %2s")
            % atom.atom_serial_number()
            % atom.atom_name().c_str()
            % atom.alternate_location()
            % atom.residue_name().c_str()
            % atom.chain_identifier()
            % atom.residue_sequence_number()
            % atom.insertion_code()
            % x
            % y
            % z
            % atom.occupancy()
            % atom.temperature_factor()
            % atom.element().c_str();
        if (atom.charge()==NO_CHARGE)   buf << "  ";
        else buf << boost::format("% 2i") % atom.charge();
        return buf.str();
      }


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
