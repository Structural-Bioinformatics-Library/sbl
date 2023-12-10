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

    /*
      Class which inherits from T_Multiple_sequence_alignment_DS and add an extra filtering on columns
      of the MSA. This filtering is provided by  and instance of the class SeqUnitPresenceFilter,
      which is expected to provide a functor ()(unsigned seq_index, unsigned msa_col_index)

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
 
    };//end class

 
  template<class SeqName, class UnitRep, class Score, class SeqUnitPresenceFilter> 
    void T_Multiple_sequence_alignment_DS_filtered<SeqName, UnitRep, Score, SeqUnitPresenceFilter>::
    compute_nb_missing_residue_per_position()
    {
      Base::m_nb_missing_residue_per_position.resize(Base::get_alignment_length());
      for (unsigned j=0 ; j < Base::get_alignment_length() ; j++ ){// j: alignment index, not resid!
	unsigned missing2=0;
	// parse all seqs
	for(unsigned i=0; i<Base::m_MSA.size(); i++){
	  typename Base::Alignment_index_to_chain_index& r = Base::m_alignment_idx_to_chain_idx[i];
	  // r[j] in chain i: yes/keep or not/discard ?
	  unsigned chain_i_resid_j = r[j]+1;
	  bool missing = false;
	  if (m_unit_filter != NULL && !m_unit_filter->operator()(i, chain_i_resid_j))
	    missing = true;
	  if (Base::m_MSA[i][j] == Base::m_alignment_blank_unit || missing)
            missing2++;
	}//end seqs
	
	// missing2: filtered by the 2 filters 
        Base::m_nb_missing_residue_per_position[j] = missing2;
      }
    }

 } // end namespace CSB
} // end namespace SBL

#endif
