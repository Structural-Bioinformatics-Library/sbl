#pragma once

#include <SBL/CSB/Molecular_system.h>
#include <SBL/IO/ChimeraX_viewer.hpp>
#include <sstream>

namespace SBL {
  namespace IO {

    template <class Dummy, class System>
    class Molecular_view<T_VMD_viewer<Dummy>, SBL::CSB::Molecular_residue<System> >
    {
    public:
      inline Molecular_view(T_VMD_viewer<Dummy>& viewer, const SBL::CSB::Molecular_residue<System>& res)
      {
	std::ostringstream selection;
	selection << "(chain " << res.chain_identifier() << " and resid " << res.residue_sequence_number() << ")";
	viewer << "set sblisexisting [info exist sblresidueselect]; if {$sblisexisting} then {append sblresidueselect \" or " << selection.str() << "\"} else {set sblresidueselect \"" << selection.str() << "\"}\n";
      }
    };

    template <class Dummy, class System>
    class Molecular_view<T_PyMOL_viewer<Dummy>, SBL::CSB::Molecular_residue<System> >
    {
    public:
      inline Molecular_view(T_PyMOL_viewer<Dummy>& viewer, const SBL::CSB::Molecular_residue<System>& res)
      {
	viewer << "if ('selection' in locals() or 'selection' in globals()) and selection != None:\n";
	viewer << "   selection = selection + \" or (chain " << res.chain_identifier() << " and resid " << res.residue_sequence_number() << ")\"\n";

	viewer << "else:\n";
	viewer << "   selection = \"(chain " << res.chain_identifier() << " and resid " << res.residue_sequence_number() << ")\"\n";
      }
    };    

    template <class Dummy, class System>
    class Molecular_view<T_ChimeraX_viewer<Dummy>, SBL::CSB::Molecular_residue<System> >
    {
    public:
      inline Molecular_view(T_ChimeraX_viewer<Dummy>& viewer, const SBL::CSB::Molecular_residue<System>& res)
      {
        viewer.add_to_selection(res.chain_identifier(), res.residue_sequence_number(), ' ');
      }
    };

  }//end namespace IO
}//end namespace SBL
