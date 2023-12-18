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
//                 Edoardo Sarti  <edoardo.sarti@inria.fr>
//
//

#ifndef _SBL_RESID_RESINDEX_FILTER_HPP_
#define _SBL_RESID_RESINDEX_FILTER_HPP_

namespace SBL
{
  namespace CSB
  {

// Classe used as filter in T_Multiple_sequence_alignment_DS_filtered
//   template <class SeqName, class UnitRep, class Score, class SeqUnitIsPresentFilter = Dummy_unit_presence_filter>     class T_Multiple_sequence_alignment_DS
//i===============================================================================

// Chains_structural_fitlers
template <class PCRep> 
class T_Chains_resids_presence_mapper{

  protected:
  typedef PCRep    Polypeptide_chain_representation;
  
  //typedef std::vector<bool> Boolvec;
  typedef std::vector<unsigned> Present_resid_to_its_index;

  std::vector< Present_resid_to_its_index > m_residm1;
  std::vector<unsigned> m_resids_min;
  std::vector<std::string> m_sequences;

public:
  
  T_Chains_resids_presence_mapper(std::vector<PCRep*>& chains) {
    m_residm1.resize(chains.size());
    m_sequences.resize(chains.size());
    m_resids_min.resize(chains.size());
    
    // new
    for(unsigned i=0; i< chains.size(); i++){
      auto pcr = chains[i];
      
      unsigned resid_min = pcr->get_first_residue().residue_sequence_number();
      unsigned resid_max =  pcr->get_last_residue().residue_sequence_number();

      // true/false for each (resid-1)
      Present_resid_to_its_index& present = m_residm1[i]; present.resize(resid_max);      
      
      // a.a. symbol or - for each (resid-1)
      std::string& seq = m_sequences[i]; seq.resize(resid_max);
      m_resids_min[0] = resid_min;
      
      // Calpha_const_iterator::value_type : atoms which are CA
      unsigned resid, resid_prev=0, index_present=0;
      typename PCRep::Calpha_const_iterator ca_itb = pcr->calphas_begin(), ca_ite = pcr->calphas_end();
      for ( ; ca_itb != ca_ite; ca_itb++){
	resid = ca_itb->residue_sequence_number();
	seq[resid-1] = 'A'; // todo graph correct letter
	present[resid-1] = index_present;
	
	// gap: update seq and resid2resinde
	if (resid-resid_prev > 1){
	  // resid_prev and resid taken care of
	  for(unsigned j=resid_prev+1; j<resid; j++){
	    seq[j-1] = '-';
	    present[j-1] = std::numeric_limits<unsigned>::max();
	  }
	}//gap
	resid_prev = resid;
      }//CA of chain i
    }//chain i
      // Point_xyz_with_atom p(pcr->get_x(*ca_itb), pcr->get_y(*ca_itb), pcr->get_z(*ca_itb), &(*ca_itb));//coords of CA
      // m_maps_resid2CA[i]->insert( std::make_pair(resid, p) );
  }
  
  
  // NB: chain_i_index_j is a sequence index in the MSA: need to be offsetted by the min_resid of the chain
  bool operator()(unsigned chain_i, unsigned seq_index){
    return m_residm1[chain_i][seq_index] != std::numeric_limits<unsigned>::max();
  }

  std::string get_my_unique_chain_seq() const {
    assert(m_sequences.size() == 1);
    return m_sequences[0];
  }
};


  }//end namespace GT
}//end namespace CSB

#endif
