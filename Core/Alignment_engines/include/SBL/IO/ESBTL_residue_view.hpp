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
#ifndef _SBL_IO_ESBTL_RESIDUE_VIEW_HPP_
#define _SBL_IO_ESBTL_RESIDUE_VIEW_HPP_

#include <ESBTL/molecular_system.h>

namespace SBL
{
  namespace IO
  {

    template <class Dummy, class System>
    class Molecular_view<T_VMD_viewer<Dummy>, ESBTL::Molecular_residue<System> >
    {
    public:
      inline Molecular_view(T_VMD_viewer<Dummy>& viewer, const ESBTL::Molecular_residue<System>& res)
      {
	std::ostringstream selection;
	selection << "(chain " << res.chain_identifier() << " and resid " << res.residue_sequence_number() << ")";
	viewer << "set sblisexisting [info exist sblresidueselect]; if {$sblisexisting} then {append sblresidueselect \" or " << selection.str() << "\"} else {set sblresidueselect \"" << selection.str() << "\"}\n";
      }
    };

    template <class Dummy, class System>
    class Molecular_view<T_PyMOL_viewer<Dummy>, ESBTL::Molecular_residue<System> >
    {
    public:
      inline Molecular_view(T_PyMOL_viewer<Dummy>& viewer, const ESBTL::Molecular_residue<System>& res)
      {
	viewer << "if ('selection' in locals() or 'selection' in globals()) and selection != None:\n";
	viewer << "   selection = selection + \" or (chain " << res.chain_identifier() << " and resid " << res.residue_sequence_number() << ")\"\n";

	viewer << "else:\n";
	viewer << "   selection = \"(chain " << res.chain_identifier() << " and resid " << res.residue_sequence_number() << ")\"\n";
      }
    };    

  }//end namespace IO

}//end namespace SBL


#endif
