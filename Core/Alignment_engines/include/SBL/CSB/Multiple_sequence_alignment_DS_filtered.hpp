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
// Author(s)     : Frédéric Cazals
// Contact       : sbl-contact@inria.fr
//
//
#ifndef _SBL_CSB_MULTIPLE_SEQUENCE_ALIGNMENT_DS_EXTRA_FILTER_HPP_
#define _SBL_CSB_MULTIPLE_SEQUENCE_ALIGNMENT_DS_EXTRA_FILTER_HPP_

#include <iostream>

#include <map>
#include <vector>
#include <array>
#include <regex>
#include <boost/algorithm/string.hpp>

#include <fstream>

#include <SBL/CSB/Multiple_sequence_alignment_DS.hpp>


namespace SBL
{
  namespace CSB
  {
/**
   \sbl_add_package_main_class{Alignment_engines,T_Multiple_sequence_alignment_DS_filtered,
   Data structure to handle MSA equipped with an additional functor stating whether a position is valid,
   \details Class which inherits from T_Multiple_sequence_alignment_DS and add an extra filtering on columns
      of the MSA. This filtering is provided by  and instance of the class SeqUnitPresenceFilter,
      which is expected to provide a functor ()(unsigned seq_index, unsigned chain_index).
    \tparam SeqName the sequence name eg  a string
    \tparam UnitRep the type used to represent a unit eg a character
    \tparam Score the number type used to represent a score
    \tparam SeqUnitPresenceFilter functor providing the function  used to filter out positions in the MSA
}
*/
    template <class SeqName, class UnitRep, class Score, class SeqUnitPresenceFilter>
    class T_Multiple_sequence_alignment_DS_filtered : 
      public T_Multiple_sequence_alignment_DS<SeqName, UnitRep, Score> {

    public:
      typedef T_Multiple_sequence_alignment_DS<SeqName, UnitRep, Score> Base;
      typedef SeqUnitPresenceFilter  Seq_unit_presence_filter;

    protected:
      Seq_unit_presence_filter* m_unit_filter;

      public:
      T_Multiple_sequence_alignment_DS_filtered() : m_unit_filter(NULL) {}
      
      // Call before the next function to use an extra filter
      void set_unit_filter(Seq_unit_presence_filter* unit_filter){m_unit_filter = unit_filter;}
      void compute_nb_missing_residue_per_position();
      
      Seq_unit_presence_filter* get_resid_struct_filter() {return m_unit_filter;}
    };//end class

 
  template<class SeqName, class UnitRep, class Score, class SeqUnitPresenceFilter> 
    void T_Multiple_sequence_alignment_DS_filtered<SeqName, UnitRep, Score, SeqUnitPresenceFilter>::
    compute_nb_missing_residue_per_position()
    {
      unsigned i, j, missing_at_j;
      Base::m_nb_missing_residue_per_position.resize(Base::get_alignment_length());
      
      for (j=0 ; j < Base::get_alignment_length() ; j++ ){// j: alignment index, not resid!
	missing_at_j=0;

	// parse all sequences and count missing residues at position j of the MSA
	for(i=0; i<Base::m_MSA.size(); i++){
	  bool missing_in_seq = Base::m_MSA[i][j] == Base::m_alignment_blank_unit;
	  bool missing_in_struct = (m_unit_filter != NULL && m_unit_filter->is_missing(i, Base::m_alignment_idx_to_chain_idx[i][j]));
	  missing_at_j += missing_in_seq || missing_in_struct;
	}
	// std::cerr << "debug-msa " << " " << j << " missing " << missing_at_j << "\n";
	Base::m_nb_missing_residue_per_position[j] = missing_at_j;
      }//end all pos
    }
  
 } // end namespace CSB
} // end namespace SBL

#endif
