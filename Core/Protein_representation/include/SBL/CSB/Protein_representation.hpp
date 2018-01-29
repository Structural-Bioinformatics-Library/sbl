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
//                 Romain Tetley <romain.tetley@inria.fr>
//                
//                

#ifndef _SBL_CSB_PROTEIN_REPRESENTATION_HPP_
#define _SBL_CSB_PROTEIN_REPRESENTATION_HPP_

#ifndef _ESBTL_DEFAULT_H_
#define _ESBTL_DEFAULT_H_
#include <ESBTL/default.h>
#endif

#ifndef _ESBTL_CGAL_EPIC_KERNEL_WITH_ATOM_H_
#define _ESBTL_CGAL_EPIC_KERNEL_WITH_ATOM_H_
#include <ESBTL/CGAL/EPIC_kernel_with_atom.h>
#endif

/** \file Pin_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    get_particles(const Bond_rep& b) const
    {
      return this->m_structure.get_particles(b);
    };

  }//end namespace CSB
}//end namespace SBL

#endif
