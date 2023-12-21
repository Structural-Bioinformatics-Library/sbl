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

#ifndef _SBL_CHAINS_RESIDS_CONTIGUOUS_INDEXER_HPP_
#define _SBL_CHAINS_RESIDS_CONTIGUOUS_INDEXER_HPP_

#include <SBL/CSB/Residues_coding_converters.hpp>

namespace SBL
{
  namespace CSB
  {

/**
\sbl_add_package_main_class{pack-name, class-name,one-sentence,
    \details paragraph
    \tparam param-one
    \tparam param-two
}
*/
/**
\sbl_add_package_main_class{Alignment_engines,T_Chains_residues_contiguous_indexer,Data structure to handle the contiguous indices of residues/units in a chain even in the presence of missing residues/units.,
     \details  Data structure to handle the contiguous indices of residues/units in a chain even in the presence of missing residues/units.
    \tparam PCRep stands for Polypeptide chain representation.
}
*/

template <class PCRep> 
class T_Chains_residues_contiguous_indexer{

  protected:
  typedef PCRep    Polypeptide_chain_representation;
  
  // NB: cannot use a vector since pcr->get_last_residue().residue_sequence_number() is not informative:
  // we do not know how many resids are present in the sequence after the last one present in the structure !!!
  typedef std::vector<unsigned> Chain_res_set_num_to_contig_index;
  
  // residue seq index minus one to a contiguous index
  std::vector< Chain_res_set_num_to_contig_index > m_residm1_to_contig_index;
  
  std::vector<unsigned> m_resids_min;
  std::vector<std::string> m_sequences;

public:
  T_Chains_residues_contiguous_indexer(const PCRep& chain) {
    std::vector<const PCRep*> chains;
    chains.push_back(&chain);
    process(chains);
  }
  
  T_Chains_residues_contiguous_indexer(std::vector<const PCRep*>& chains){process(chains);}
    
  void process(std::vector<const PCRep*>& chains) {
    m_residm1_to_contig_index.resize(chains.size());
    m_sequences.resize(chains.size());
    m_resids_min.resize(chains.size());
    
    // new
    for(unsigned i=0; i< chains.size(); i++){
      auto pcr = chains[i];
      
      unsigned resid_min = pcr->get_first_residue().residue_sequence_number();
      unsigned resid_max = pcr->get_last_residue().residue_sequence_number();

      // true/false for each (resid-1)
      Chain_res_set_num_to_contig_index& present = m_residm1_to_contig_index[i]; present.resize(resid_max);      
      
      // a.a. symbol or - for each (resid-1)
      std::string& seq = m_sequences[i]; seq.resize(resid_max);
      m_resids_min[0] = resid_min;
      
      // Calpha_const_iterator::value_type : atoms which are CA
      unsigned resid, resid_prev=0, contig_index=0;
      typename PCRep::Calpha_const_iterator ca_itb = pcr->calphas_begin(), ca_ite = pcr->calphas_end();
      for ( ; ca_itb != ca_ite; ca_itb++){
	resid = ca_itb->residue_sequence_number();
	seq[resid-1] = SBL::CSB::Three_letters_to_one_letter_aa_code::convert( ca_itb->residue_name() );
	present[resid-1] = contig_index++;
	
	// gap: update seq and resid2resinde
	if (resid-resid_prev > 1){
	  // resid_prev and resid taken care of
	  for(unsigned j=resid_prev+1; j<resid; j++){
	    seq[j-1] = 'X'; // not in the structure, but exists in the sequence !!!
	    present[j-1] = std::numeric_limits<unsigned>::max();
	  }
	}//gap
	resid_prev = resid;
      }//CA of chain i
    }//chain i
    
    // for fun
    //std::cout << "All sequences:\n";
    //for(auto s : m_sequences)       std::cout << s << "\n";
    // std::cout << "\n";
  }
  
  
  // NB: chain_i_index_j is a sequence index in the MSA: need to be offsetted by the min_resid of the chain
  bool is_missing(unsigned chain_i, unsigned seq_index){
    // we are inquiring about a resid that is beyond the last one seen in the structure
    // may happens for a MSA other structures have this req_index
    if (seq_index >= m_residm1_to_contig_index[chain_i].size()) return true;
    return m_residm1_to_contig_index[chain_i][seq_index] == std::numeric_limits<unsigned>::max();
  }

  unsigned get_contig_index(unsigned chain_i, unsigned resid){
    assert(m_sequences.size() == 1);
    assert(resid <= m_residm1_to_contig_index[chain_i].size());
    assert(m_residm1_to_contig_index[chain_i][resid-1] != std::numeric_limits<unsigned>::max());
    return m_residm1_to_contig_index[chain_i][resid-1];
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
