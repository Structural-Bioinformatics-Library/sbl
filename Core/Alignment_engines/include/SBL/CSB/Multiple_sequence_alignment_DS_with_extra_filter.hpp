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
#ifndef _SBL_CSB_MULTIPLE_SEQUENCE_ALIGNMENT_DS_HPP_
#define _SBL_CSB_MULTIPLE_SEQUENCE_ALIGNMENT_DS_HPP_

#include <iostream>

#include <map>
#include <vector>
#include <array>
#include <regex>
#include <boost/algorithm/string.hpp>

#include <fstream>

#include <SBL/CSB/Multiple_sequence_alignment_DS.hpp>


// todo: check const for functions and arguments
namespace SBL
{
  namespace CSB
  {

    template <class PCR> class T_Spectrus_PCR_resindex_maps;
    
    template <class SeqName, class UnitRep, class Score, class SeqUnitIsPresentFilter>    
    class T_Multiple_sequence_alignment_DS_PCR;

    // Filter from indices
    //i===============================================================================
    template <class PCR>
    class T_Unit_index_filter{
    protected:
  
  typedef PCR Polypeptide_chain_representation;
  // record the reside INDICES in chain_i
  std::vector< std::set<unsigned>* > m_sets; // one set per chain

public:
      T_Unit_index_filter(std::vector<PCR*>& chains) : m_sets(chains.size()){
	// One set for the ids of each chain
	for(unsigned i=0; i<chains.size(); i++)
	  m_sets[i] = new std::set<unsigned>;

	for(auto pcr : chains){
	  unsigned n = pcr->get_number_of_residues();
      
	  // todo: record resindex
	  typename PCR::Calpha_const_iterator ca_itb = pcr->calphas_begin(), ca_ite = pcr->calphas_end();
	  for ( ; ca_itb != ca_ite; ca_itb++){
	    // Point_xyz_with_atom p(pcr->get_x(*ca_itb), pcr->get_y(*ca_itb), pcr->get_z(*ca_itb), &(*ca_itb));//coords of CA
	    // Calphas.push_back(p);
	    std::cout << "1";
	  }
	}// end chains
      }// constructor
  
      ~T_Unit_index_filter(){
	for(unsigned i=0; i<m_sets.size(); i++)
	  delete m_sets[i];
      }

      bool operator()(unsigned i, unsigned j){
	assert(i <=  m_sets.size());
	return m_sets[i]->find(j) != m_sets[i]->end();
      }

    };

    // Filter from indices
    //i===============================================================================
    
    template <class SeqName, class UnitRep, class Score, class PCR>
    class T_Multiple_sequence_alignment_DS_PCR : 
      public T_Multiple_sequence_alignment_DS<SeqName, UnitRep, Score, PCR> {

      public:
      typename       T_Unit_index_filter<PCR> Unit_index_filter;

    protected:
      Seq_unit_presence_filter* m_extra_filter;

      public:

      

      void  compute_nb_missing_residue_per_position();
      

      // Call before the next function to use an extra filter
      void set_extra_filter(std::vector<PCR*>& pcrs);
 
    };//end class

 
  template<class SeqName, class UnitRep, class Score, class PCR> 
    void T_Multiple_sequence_alignment_DS<SeqName, UnitRep, Score, PCR>::
    compute_nb_missing_residue_per_position()
    {
      m_nb_missing_residue_per_position.resize(get_alignment_length());
      for (unsigned j=0 ; j < get_alignment_length() ; j++ ){
	// Here, we also filter using the Unit_presence_functor
	unsigned missing2=0;
	for(unsigned i=0; i<m_MSA.size(); i++){
	  Alignment_index_to_chain_index& r = m_alignment_idx_to_chain_idx[i];
	  // r[j] in chain i: yes/keep or not/discard ?
	  unsigned ij_chain_index = r[j];
	  bool missing = false;
	  if (m_extra_filter != NULL && !m_extra_filter->operator()(i, ij_chain_index))
	    missing = true;
	  if (m_MSA[i][j] == m_alignment_blank_unit || missing)
            missing2++;
	}//end seqs
	
	// missing2: filtered by the 2 filters 
        m_nb_missing_residue_per_position[j] = missing2;
      }
    }

 } // end namespace CSB
} // end namespace SBL

#endif
