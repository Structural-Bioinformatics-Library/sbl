// Copyright (c) 2008-2026 Inria Sophia Antipolis - Méditerranée (France).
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
// Author(s)     : Sikao Guo
// Contact       : sbl-contact@inria.fr

#ifndef _SBL_STRUCTURAL_MOTIFS_CHIMERAX_ALIGNMENT_SCRIPT_HPP_
#define _SBL_STRUCTURAL_MOTIFS_CHIMERAX_ALIGNMENT_SCRIPT_HPP_

#include <fstream>
#include <iostream>
#include <string>
#include <utility>
#include <vector>

#include <SBL/IO/ChimeraX_viewer.hpp>

namespace SBL
{
  namespace Modules
  {

    //! \brief Viewer(s) of the alignment scripts of Structural_motifs: "pymol" (default), "chimerax" or "both".
    //! \details Set with the option --motif-viewer (registered by the pairwise structural alignment module).
    inline std::string& structural_motifs_script_viewer(void)
    {
      static std::string viewer = "pymol";
      return viewer;
    }

    //! True if the viewer value is pymol, chimerax or both.
    inline bool structural_motifs_valid_script_viewer(void)
    {
      const std::string& v = structural_motifs_script_viewer();
      return v == "pymol" || v == "chimerax" || v == "both";
    }

    //! PyMOL scripts are written for pymol and both, and for unknown values (with a warning, once).
    inline bool structural_motifs_write_pymol(void)
    {
      if(!structural_motifs_valid_script_viewer())
        {
          static bool warned = false;
          if(!warned)
            std::cerr << "Warning: unknown --motif-viewer '" << structural_motifs_script_viewer()
                      << "' (expected pymol, chimerax or both); writing PyMOL scripts" << std::endl;
          warned = true;
          return true;
        }
      return structural_motifs_script_viewer() != "chimerax";
    }

    inline bool structural_motifs_write_chimerax(void)
    {
      return structural_motifs_script_viewer() == "chimerax" || structural_motifs_script_viewer() == "both";
    }

    //! \brief Writes a ChimeraX script showing a structural alignment (open it in ChimeraX with: open file.py).
    //! \details The two structures are opened and restricted to their chains; structure 1 is superposed
    //! onto structure 2 using the CA atoms of the aligned residue pairs (in alignment order), as PyMOL's
    //! pair_fit does in the PyMOL script. The aligned residues and their CA atoms are named motif_A,
    //! motif_B, CA_A and CA_B; structure 1 is wheat, structure 2 gray, CA_A red and CA_B blue spheres.
    template <class ResidueNumber>
    inline void write_chimerax_alignment_script(const std::string& filename,
                                                const std::string& file_one, const std::string& chain_one,
                                                const std::string& file_two, const std::string& chain_two,
                                                const std::vector<std::pair<ResidueNumber, ResidueNumber> >& pairs)
    {
      typedef SBL::IO::ChimeraX_viewer Viewer;
      std::ofstream out(filename.c_str());
      out << "# ChimeraX script written by the Structural Bioinformatics Library (SBL), Structural_motifs.\n"
          << "# Open it in UCSF ChimeraX with:  open <this_file>.py\n"
          << "from chimerax.core.commands import run, register_selector\n"
          << "from chimerax.core.objects import Objects\n"
          << "from chimerax.atomic import Atoms\n"
          << "from chimerax.std_commands.align import align\n\n"
          << "def _open(path, chain):\n"
          << "    m = run(session, 'open \"%s\"' % path, log=False)[0]\n"
          << "    run(session, 'delete #%s & ~/%s' % (m.id_string, chain), log=False)\n"
          << "    return m\n\n"
          << "m1 = _open('" << Viewer::python_escape(file_one) << "', '" << Viewer::python_escape(chain_one) << "')\n"
          << "m2 = _open('" << Viewer::python_escape(file_two) << "', '" << Viewer::python_escape(chain_two) << "')\n"
          << "pairs = [";
      for(std::size_t i = 0; i < pairs.size(); i++)
        out << (i == 0 ? "" : ", ") << "(" << pairs[i].first << ", " << pairs[i].second << ")";
      out << "]\n\n"
          << "def _residues(m, chain):\n"
          << "    return {r.number: r for r in m.residues if r.chain_id == chain}\n\n"
          << "r1 = _residues(m1, '" << Viewer::python_escape(chain_one) << "')\n"
          << "r2 = _residues(m2, '" << Viewer::python_escape(chain_two) << "')\n"
          << "motif_a, motif_b, ca_a, ca_b = [], [], [], []\n"
          << "for n1, n2 in pairs:\n"
          << "    a, b = r1.get(n1), r2.get(n2)\n"
          << "    if a is None or b is None:\n"
          << "        continue\n"
          << "    motif_a.extend(a.atoms); motif_b.extend(b.atoms)\n"
          << "    ca1, ca2 = a.find_atom('CA'), b.find_atom('CA')\n"
          << "    if ca1 is not None and ca2 is not None:\n"
          << "        ca_a.append(ca1); ca_b.append(ca2)\n"
          << "ca_a, ca_b = Atoms(ca_a), Atoms(ca_b)\n"
          << "if len(ca_a) >= 3:\n"
          << "    align(session, ca_a, to_atoms=ca_b, move='structures')\n"
          << "for name, atoms in (('motif_A', motif_a), ('motif_B', motif_b), ('CA_A', ca_a), ('CA_B', ca_b)):\n"
          << "    register_selector(name, Objects(atoms=Atoms(atoms)), session.logger, user=True)\n"
          << "spec = '#%s,%s' % (m1.id_string, m2.id_string)\n"
          << "run(session, 'hide %s atoms; cartoon %s' % (spec, spec), log=False)\n"
          << "run(session, 'color #%s wheat target c; color #%s gray target c' % (m1.id_string, m2.id_string), log=False)\n"
          << "if len(ca_a):\n"
          << "    run(session, 'show CA_A | CA_B atoms; style CA_A | CA_B sphere; color CA_A #993333; color CA_B #3380cc', log=False)\n"
          << "run(session, 'view', log=False)\n";
    }

  }//end namespace Modules
}//end namespace SBL

#endif
