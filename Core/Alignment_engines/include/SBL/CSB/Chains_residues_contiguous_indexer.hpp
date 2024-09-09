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
//
//

#ifndef _SBL_CHAINS_RESSEQNUMS_CONTIGUOUS_INDEXER_HPP_
#define _SBL_CHAINS_RESSEQNUMS_CONTIGUOUS_INDEXER_HPP_

#include <SBL/CSB/Residues_coding_converters.hpp>

namespace SBL
{
  namespace CSB
  {

/**
\sbl_add_package_main_class{Alignment_engines,T_Chains_residues_contiguous_indexer,Data structure to handle the contiguous indices of residues/un
its in a chain even in the presence of missing residues/units.,

     \details  
     Data structure to handle the contiguous indices of residues/units in a chain even in the presence of missing residues/units.
     It uses two notions: first\, the notion of residue_index defined as the residue_sequence_number minus the min value on the sequence;
     second\, the notion of contiguous index defined as the index in 0..N with N the number of residues in the structure. 
     The space reserved for each chain is thus resseqnum_max-resseqnum_min+1\, which is expected to be the sequence length.
     Locations corresponding to missing residues are padded      with X for the sequence and std::numeric_limits<unsigned>::max()

    \tparam PCRep stands for Polypeptide chain representation.
}
*/

template <class PCRep> 
class T_Chains_residues_contiguous_indexer{

  protected:
  typedef PCRep    Polypeptide_chain_representation;
  
  typedef std::vector<unsigned> Chain_res_set_num_to_contig_index;
  std::vector< Chain_res_set_num_to_contig_index > m_residmm_to_contig_index;
  
  std::vector<int> m_resseqnum_min; // recall that resids can be < 0, whence type int
  std::vector<int> m_resseqnum_max;
  
  std::vector<std::string> m_sequences;

public:
  T_Chains_residues_contiguous_indexer(const PCRep& chain) {
    std::vector<const PCRep*> chains;
    chains.push_back(&chain);
    process(chains);
  }
  
  T_Chains_residues_contiguous_indexer(std::vector<const PCRep*>& chains){process(chains);}
  
  // resid-1 in general ... but also hangles the cases where the min is <= 0
  unsigned resseqn_index(unsigned i, int resseqn){
    assert(resseqn - m_resseqnum_min[i] >= 0);
    return resseqn - m_resseqnum_min[i];
  }

  void process(std::vector<const PCRep*>& chains) {
    m_residmm_to_contig_index.resize(chains.size());
    m_sequences.resize(chains.size());
    m_resseqnum_min.resize(chains.size());
    m_resseqnum_max.resize(chains.size());
    
    // new
    for(unsigned i=0; i< chains.size(); i++){
      auto pcr = chains[i];
      
      int resseqn_min = pcr->get_first_residue().residue_sequence_number();
      int resseqn_max = pcr->get_last_residue().residue_sequence_number();
      m_resseqnum_min[i] = resseqn_min;
      m_resseqnum_max[i] = resseqn_max;

      // true/false for each (resseqn-1)
      Chain_res_set_num_to_contig_index& residmm  = m_residmm_to_contig_index[i]; 
      std::string&                       sequence = m_sequences[i];
      residmm.resize(resseqn_max-resseqn_min+1);
      sequence.resize(resseqn_max-resseqn_min+1);
      
      // Calpha_const_iterator::value_type : atoms which are CA
      int resseqn, resseqn_prev=m_resseqnum_min[i], contig_index=0;
      typename PCRep::Calpha_const_iterator ca_itb = pcr->calphas_begin(), ca_ite = pcr->calphas_end();
      unsigned num_ca = 0;
      for ( ; ca_itb != ca_ite; ca_itb++){
	resseqn = ca_itb->residue_sequence_number();
	// https://proteopedia.org/wiki/index.php/Unusual_sequence_numbering
	sequence[resseqn_index(i, resseqn)] = SBL::CSB::Three_letters_to_one_letter_aa_code::convert( ca_itb->residue_name() );
	residmm[resseqn_index(i, resseqn)] = contig_index++;

	// gap: update seq with X and resid2resinde
	if (resseqn-resseqn_prev > 1){
	  // resseqn_prev and resseqn taken care of
	  for(int j=resseqn_prev+1; j<resseqn; j++){
	    sequence[resseqn_index(i, j)] = 'X'; // not in the structure, but exists in the sequence !!!
	    residmm[resseqn_index(i, j)] = std::numeric_limits<unsigned>::max();
	  }
	}//gap
	resseqn_prev = resseqn;
	num_ca++;
      }//CA of chain i
      std::cerr << "Processed chain with " << num_ca << " CAs\n";
    }//chain i
    
    // for fun
    //std::cout << "All sequences:\n";
    //for(auto s : m_sequences)       std::cout << s << "\n";
    // std::cout << "\n";
  }
  
  
  // NB: chain_i_index_j is a sequence index in the MSA: need to be offsetted by the min_resseqn of the chain
  bool is_missing(unsigned chain_i, unsigned seq_index){
    // we are inquiring about a resseqn that is beyond the last one seen in the structure
    // may happens for a MSA other structures have this req_index
    if (seq_index >= m_residmm_to_contig_index[chain_i].size()) return true;
    
    return m_residmm_to_contig_index[chain_i][seq_index] == std::numeric_limits<unsigned>::max();
  }

  // NB: resseqn can be <1
  unsigned get_contig_index(unsigned chain_i, int resseqn){
    assert(m_sequences.size() == 1);
    assert(resseqn <= m_resseqnum_max[chain_i]);
    assert(m_residmm_to_contig_index[chain_i][resseqn_index(chain_i, resseqn)] != std::numeric_limits<unsigned>::max());
    
    return m_residmm_to_contig_index[chain_i][resseqn_index(chain_i, resseqn)];
  }

  // Used by Spectrus in single structure mode. since we use the MSA class, we need to provide
  // the sequence -- to fill all tables
  std::string get_seq_of_chain(unsigned chain_i) const {
    assert(chain_i <= m_sequences.size());
    return m_sequences[chain_i];
  }
};


  }//end namespace GT
}//end namespace CSB

#endif
