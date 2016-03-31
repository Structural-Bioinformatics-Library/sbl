// Copyright (c) 2008-2016 Inria Sophia Antipolis - Méditerranée (France).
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
// Author(s)     : Frédéric Cazals
//                 Tom Dreyfus
//                 Simon Marillet
//                 Romain Tetley
// Contact       : sbl-contact@inria.fr
//                
//                
#ifndef _APURVA_SPECIALIZED_STRUCTURE_ACCESSOR_HPP_
#define _APURVA_SPECIALIZED_STRUCTURE_ACCESSOR_HPP_

/**
   \file Specialized_structure_accessor.hpp
   \brief Partial template specialization for accessing properties of a structure (res id of a residue, SSE iterators)
   \author Frederic Cazals and Tom Dreyfus and Simon Marillet and Romain Tetley
   \details
   <b>Namespace</b>: None\n

   <b>Dependency level</b>: 0\n
 
   <b>Dependency list</b> : None\n
 
   <b>External Dependency list</b> : None
*/

template <class StructureType>
class T_Specialized_structure_accessor
{
public:
  typedef int                       Residue_rep;
  typedef int                       Residue_index;
private:
  const StructureType* m_structure;
public:
  inline T_Specialized_structure_accessor(const StructureType& structure): m_structure(&structure) {}
  template <class OutputIterator>
  inline OutputIterator sse_resid_starts(OutputIterator out)const{return out;}
  template <class OutputIterator>
  inline OutputIterator sse_resid_ends(OutputIterator out)const{return out;}
  inline Residue_index index(Residue_rep rep)const{return rep;}
};

#endif

