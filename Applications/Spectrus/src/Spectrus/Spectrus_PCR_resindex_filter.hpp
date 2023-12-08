
#ifndef _SBL_SPECTRUS_PCR_RESINDEX_FILTER_HPP_
#define _SBL_SPECTRUS_PCR_RESINDEX_FILTER_HPP_

#include <iostream>
#include <set>
 
// Classe used as filter in T_Multiple_sequence_alignment_DS
//   template <class SeqName, class UnitRep, class Score, class SeqUnitIsPresentFilter = Dummy_unit_presence_filter>     class T_Multiple_sequence_alignment_DS

template <class PCR>
class T_Spectrus_PCR_resindex_filter{
  protected:
  
  typedef PCR Polypeptide_chain_representation;
  // record the reside INDICES in chain_i
  std::vector< std::set<unsigned>* > m_sets; // one set per chain

public:
  T_Spectrus_PCR_resindex_filter(std::vector<PCR*>& chains) : m_sets(chains.size()){
    // One set for the ids of each chain
    for(unsigned i=0; i<chains.size(); i++)
      m_sets[i] = new std::set<unsigned>;

    for(auto pcr : chains){
      unsigned n = pcr->get_number_of_residues();
      
      // Calpha_const_iterator::value_type : atoms which are CA
      typename PCR::Calpha_const_iterator ca_itb = pcr->calphas_begin(), ca_ite = pcr->calphas_end();
      for ( ; ca_itb != ca_ite; ca_itb++){
	unsigned resid = (*ca_itb).residue_sequence_number();
	// Point_xyz_with_atom p(pcr->get_x(*ca_itb), pcr->get_y(*ca_itb), pcr->get_z(*ca_itb), &(*ca_itb));//coords of CA
	// Calphas.push_back(p);
	std::cout << "1";
      }
    }// end chains
  }
  
  ~T_Spectrus_PCR_resindex_filter(){
    for(unsigned i=0; i<m_sets.size(); i++)
      delete m_sets[i];
  }

  bool operator()(unsigned i, unsigned j){
    assert(i <=  m_sets.size());
    return m_sets[i]->find(j) != m_sets[i]->end();
  }

};


#endif
