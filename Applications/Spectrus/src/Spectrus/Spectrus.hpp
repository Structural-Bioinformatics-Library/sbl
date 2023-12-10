// Copyright (c) 2008-2018 Inria Sophia Antipolis - Méditerranée (France).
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
//                 Edoardo Sarti  <edoardo.sarti@inria.fr>
//
//

#ifndef _SBL_SPECTRUS_HPP_
#define _SBL_SPECTRUS_HPP_

#include <iostream>
#include <sstream>
#include <cmath>

#include <eigen3/Eigen/Core>
#include <eigen3/Eigen/Sparse>
#include <eigen3/Eigen/LU> // for determinant
#include <eigen3/Eigen/SVD>
#include <boost/program_options.hpp>

#include <boost/random.hpp>
#include <boost/random/normal_distribution.hpp>

// xfc todo: move these files
#include "Spectrus_utilities.hpp"
#include "Elastic_network_model.hpp"
#include "Cluster_engine_spectral_clustering.hpp"
#include "prefactor.hpp"


// Spectrus modes are: Multiple_Seq_Alignment; Diffusion_maps; Elastic_network_mode
enum Spectrus_mode {Spectrus_DM, Spectrus_ENM, Spectrus_FLUCT, Spectrus_MSA};
const char* Spectrus_mode_str[] = {"Spectrus_DM", "Spectrus_ENM", "Spectrus_FLUCT", "Spectrus_MSA"};

// data class to hold the result of a k-mean run
template<class K_means_score>
class T_Spectrus_scores : public K_means_score
{
  protected:
    double m_norm_dist_ratio;

  public:
    T_Spectrus_scores() : K_means_score(), m_norm_dist_ratio(0.){}
    T_Spectrus_scores(K_means_score k_means_score, double norm_dist_ratio) : K_means_score(k_means_score), m_norm_dist_ratio(norm_dist_ratio){}
    T_Spectrus_scores(unsigned k, double stdev, double dist_ratio, double BIC, double norm_dist_ratio) : K_means_score(k,stdev,dist_ratio,BIC), m_norm_dist_ratio(norm_dist_ratio) {}

    //void set_scores(unsigned ak, double stdev, double distance_ratio, double BIC, double norm_dist_ratio){
	//  K_means_score::set_scores(ak, stdev, distance_ratio, BIC); m_norm_dist_ratio = norm_dist_ratio;}

    double get_norm_dist_ratio(){ return m_norm_dist_ratio;}

    void set_norm_dist_ratio(double norm_dist_ratio){ m_norm_dist_ratio = norm_dist_ratio;}
};


// xfc NB: the algo works with a set of contiguous indices corresponding to the Calphas found in the structure, which means:
// * single structure: indices contiguous even if gaps in the structure
// * multiple structures (MSA or FLUCT modes): contiguous corresponding to valide positions in the MSA
// NB: num of such residues / Calphas is m_dim_nvi
template <class SpectrusTraitsClass>
class T_Spectrus
{
  // Types
  public:
  typedef T_Spectrus<SpectrusTraitsClass> Self;
  typedef typename SpectrusTraitsClass::AA_Polypeptide_chain_representation Polypeptide_chain_representation;
  typedef typename Polypeptide_chain_representation::Residues_iterator Residues_iterator;
  typedef typename SpectrusTraitsClass::Multiple_sequence_alignment Multiple_sequence_alignment;
  typedef typename Multiple_sequence_alignment::Seq_unit_presence_filter Seq_unit_presence_filter;
  
  typedef typename Polypeptide_chain_representation::Point_3 Point_3;
  typedef typename Polypeptide_chain_representation::Atom Atom;
  typedef typename Polypeptide_chain_representation::Residue Residue;
  typedef SBL::CSB::T_Point_xyz_with_atom<Atom> Point_xyz_with_atom;
  
  // For contact map construction
  typedef SBL::CSB::T_Atoms_contacts_finder<Polypeptide_chain_representation> Atoms_contact_finder;

  typedef SBL::CSB::T_Elastic_network_model<Polypeptide_chain_representation> Elastic_network_model;
  typedef typename Elastic_network_model::Matrix_fluctuations Matrix_fluctuations;
  typedef typename Elastic_network_model::Vector Vector_ENM;
  typedef typename Elastic_network_model::Spring_constants_order_vec Spring_constants_order_vec;

  typedef std::list<unsigned> Domain_type;
  typedef T_Spectral_clustering<SC_graph_type> Spectral_clust;

  // For k-means used in spectal clustering: all score including stdev of distances,
  // ave ratio of distances to first 2 cluster centers
  typedef Spectral_clust::K_means_scores K_means_scores; // Used to be Scores
  typedef T_Spectrus_scores<K_means_scores> Spectrus_scores;

  // todo: define types: either local, or imported from the traits class
  // Eigen types are locally defined
  // from Point_cloud_rigid_registration_3.hpp
  typedef Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic> Matrix_generic;
  typedef Eigen::Matrix<double, Eigen::Dynamic, 1> Vector; 
  typedef Eigen::Matrix<unsigned, Eigen::Dynamic, Eigen::Dynamic> Matrix_int;

  // Sparce matrix
  typedef Eigen::SparseMatrix<double> Matrix_sparse;
  typedef Eigen::Triplet<double> Triplet_matrix_elem;
  
  // To access C alphas by their indices
  typedef std::vector<Point_xyz_with_atom> Calphas_vector;
  typedef std::vector<Calphas_vector>    Calpha_vectors;
  
  private:
  // parameters
  // TODO : getters and setters for the parameters

  // where to put the output files
  std::string m_result_dir = "";

  // number of time to run k_means for each k to find the best clustering
  unsigned m_number_k_means_repeats = 10;

  // Distance threshold used to build the contact map
  double m_cm_dist_threshold = 8;

  // max k to perform k-means
  unsigned m_min_k = 2;
  unsigned m_max_k = 10;

  // all pairs of residues that have a max distance higher than m_similarity_dist_threshold
  // have a similarity set to 0
  double m_similarity_dist_threshold = 10.;

  Spectrus_mode  m_spectrus_mode = Spectrus_mode::Spectrus_MSA;

  // Whether the elastic network model must use a dssp file to get info about h-bonds
  bool m_use_dssp = false;
  std::string m_dssp_fname = "";

  bool m_use_SB = false;
  std::string m_SB_fname = "";

  // PDB and chain id -- when mode != MSA
  char m_chain_id = 'A';
  
  // Eigensolver
  bool m_use_BDCSVD = true;

  // Verbosity
  bool m_verbose = false;

  //Data structures
  unsigned m_dim_nvi = 0; // dim  : num valid indices in MSA
  
  Calpha_vectors m_Calphas_vectors;
  // xfc: used in ENM mode only; todo:use ./Core/Alignment_engines/include/SBL/CSB/Multiple_sequence_alignment_DS.hpp
  std::vector<unsigned> m_valid_alignment_idx_to_chain_idx;
  std::vector<unsigned> m_chain_idx_to_valid_alignment_idx;
  
  // m_msa is only used if mode = MSA
  Multiple_sequence_alignment* m_msa = nullptr;

  std::vector<std::string>& m_pdb_ids;
  std::vector<Polypeptide_chain_representation*>& m_pcr_vec;
  
  // This vector is filled with the pair of residues that never coexist or coexist only once
  // it's currently useless, but could be used to implement a strategy to deal with such pairs of residues
  std::vector<std::pair<unsigned,unsigned>> m_residues_never_coexist;

  // These object are only valid if mode = ENM
  Atoms_contact_finder* m_contacts_finder = nullptr;
  Elastic_network_model* m_elastic_network_model = nullptr;
  SBL::CSB::ENM_stiffness_mode m_stiffness_mode = SBL::CSB::ENM_weights_max;
  SBL::CSB::NCOV_mode m_ncov_mode = SBL::CSB::NCOV_soft;

  double m_stiffness_COV = 10.;
  double m_stiffness_HBOND = 5.;
  double m_stiffness_NCOV = 1.;
  double m_stiffness_SB  = 10;
  double m_stiffness_SS  = 10;

  // Matrices for the clustering process
  Matrix_sparse m_fluctuations;
  Matrix_sparse m_sim_DM_weight_matrix;
  Matrix_generic m_Calpha_max_dist_matrix;//ENM: only one dist; MSA: largest dist on all pairs of structures
  SC_graph_type m_g;


  public :

  // Public interface: if no mode is provided, default to MSA
  T_Spectrus(std::vector<std::string>& pdb_ids, std::vector<Polypeptide_chain_representation*>& pcr_vec, 
	     std::string result_dir) :
    m_pdb_ids(pdb_ids),
    m_pcr_vec(pcr_vec),
    m_result_dir(result_dir)
  {}

  T_Spectrus(Polypeptide_chain_representation* pcr, std::string result_dir) :
    m_result_dir(result_dir)
  { m_pcr_vec.push_back(pcr);  }

  ~T_Spectrus(){
    if (m_contacts_finder != nullptr){
      delete m_contacts_finder;
      m_contacts_finder = nullptr;
    }
    if (m_elastic_network_model != nullptr){
      delete m_elastic_network_model;
      m_elastic_network_model = nullptr;
    }
  }

  void set_spectrus_mode(Spectrus_mode s_mode) {m_spectrus_mode = s_mode;}
  void set_stiffness_mode(SBL::CSB::ENM_stiffness_mode s_mode) {m_stiffness_mode = s_mode; }
  void set_ncov_mode(SBL::CSB::NCOV_mode n_mode) {m_ncov_mode  = n_mode; }

  void msa_input_is_valid() const;
  void set_msa(Multiple_sequence_alignment* msa) {m_msa = msa; this->msa_input_is_valid(); }

  void set_non_covalent_stiffness(double non_covalent_stiffness){m_stiffness_NCOV = non_covalent_stiffness;}
  void set_covalent_stiffness(double covalent_stiffness){m_stiffness_COV = covalent_stiffness;}
  void set_hbond_stiffness(double h_bond_stiffness){m_stiffness_HBOND = h_bond_stiffness;}
  void set_use_dssp(bool use_dssp){m_use_dssp = use_dssp;}
  void set_dssp_fname(std::string dssp_fname){m_dssp_fname = dssp_fname;}
  // void set_chain_id(char chain_id){m_chain_id = chain_id;} // obsolete
  // matrices of distances between pairs of Calpha
  void set_contact_map_dist_threshold(double cm_dist_threshold ){m_cm_dist_threshold = cm_dist_threshold;}
  
  void set_use_BDCSVD(bool use_BDCSVD){m_use_BDCSVD = use_BDCSVD;}
  void set_verbose (bool verbose ){m_verbose = verbose ;}

  // Building the models
  //ii-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=
  void collect_Calphas();  

  // ENM model
  void build_ENM(Polypeptide_chain_representation*);
  void compute_Calpha_distance_matrix_ENM(); // max over 1 pair since only 1 structure !
  void compute_fluctuation_matrix_ENM();

  // MSA
  void compute_Calpha_distance_matrix_MSA(); // max over the set of structures passed
  void compute_fluctuation_matrix_MSA();
  void compute_similarity_matrix_from_fluctuations(Matrix_sparse& DM_weights);
 

  // Generic functions
  //depends on the num of pairs found; (i,j) \gets 1 ... value changed to fluctuation later
  void initialize_sparse_fluctuation_matrix(); // Matrix_sparse&);

  void set_similarity_distance_threshold(double distance_threshold){m_similarity_dist_threshold = distance_threshold;}
  void build_diffusion_map_graph_from_similarities();

  // Clustering
  //ii-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=
  void set_min_k(unsigned min_k){m_min_k = min_k;}
  void set_max_k(unsigned max_k){m_max_k = max_k;}

 // compute a normalized score from a k-mean score by dividing the dist_ratio by a prefactor
  Spectrus_scores get_normalized_spectrus_score(K_means_scores s, unsigned k, unsigned n){
    return Spectrus_scores(s, s.get_dist_ratio() / prefactor::get_value(k,n));}

  void save_scores(std::vector<Spectrus_scores>&,std::string);
  void save_clustering(unsigned, std::vector<std::size_t>&);
  void permute_cluster_id(unsigned, std::vector<std::size_t>&);

  // Main
  //ii-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=
  // Generic functions to dump a matrix
  void dump_matrix(Matrix_generic&, std::string );
  void dump_matrix(Matrix_sparse&, std::string );

  void doit_all();

};

//i===============================================================================
// Implementation
//i===============================================================================


template <class SpectrusTraitsClass>
void T_Spectrus<SpectrusTraitsClass>::collect_Calphas(){
  // xfc todo: use to collect Calpha
  Residues_iterator rib =  m_pcr_vec[0]->residues_begin(), rie = m_pcr_vec[0]->residues_end();
  for(; rib != rie; rib++){
    unsigned resid = rib->residue_sequence_number();
  }

  
  // single structure: last aa index given by chain->get_last_residue().residue_sequence_number();
  if (m_spectrus_mode == Spectrus_mode::Spectrus_ENM || m_spectrus_mode == Spectrus_mode::Spectrus_DM){
      m_dim_nvi = m_pcr_vec[0]->get_number_of_residues();

      unsigned resid_last  = m_pcr_vec[0]->get_last_residue().residue_sequence_number();
      m_valid_alignment_idx_to_chain_idx.reserve(m_dim_nvi);
      m_chain_idx_to_valid_alignment_idx.reserve(m_dim_nvi);
      
      std::cout << "Mode EM/ENM: " << m_dim_nvi << " residues\n";
    }
    else{
      m_dim_nvi = m_msa->get_valid_length();
      std::cout << "Mode MSA: valid alignment length is " << m_dim_nvi << " residues\n";
    }
  m_Calphas_vectors.resize(m_pcr_vec.size());
  
  // process all chains
  unsigned chain_index = 0;
  for (Polypeptide_chain_representation *pcr : m_pcr_vec){
    Calphas_vector& Calphas = m_Calphas_vectors[chain_index];
    Calphas.reserve( m_dim_nvi );

    unsigned valid_index = 0;
    typename Polypeptide_chain_representation::Calpha_const_iterator ca_itb = pcr->calphas_begin(), ca_ite = pcr->calphas_end();
    for ( ; ca_itb != ca_ite; ca_itb++){
      //coords of CA
      Point_xyz_with_atom p(pcr->get_x(*ca_itb), pcr->get_y(*ca_itb), pcr->get_z(*ca_itb), &(*ca_itb));
      Calphas.push_back(p);
    }
    chain_index++;
  }
}




// ENM
//i===============================================================================

// ENM mode: for 2 Calphas: only one distance available
template <class SpectrusTraitsClass>
void T_Spectrus<SpectrusTraitsClass>::compute_Calpha_distance_matrix_ENM()
{

  // a single structure: therefore, the max distance matrix is just a distance matrix
  m_Calpha_max_dist_matrix = Matrix_generic::Zero(m_dim_nvi,m_dim_nvi);
  Calphas_vector& Calphas = m_Calphas_vectors[0];
  Polypeptide_chain_representation* pcr = m_pcr_vec[0];

  // remember that we work with contiguous indices in 0..m_dim_nvi-1
  for (unsigned i = 0; i < m_dim_nvi; ++i)
    for (unsigned j = i; j < m_dim_nvi; ++j){
      
      const Atom *atom_i = Calphas[i].get_atom();
      const Atom *atom_j = Calphas[j].get_atom();
      
      double distance = sqrt(CGAL::squared_distance(pcr->get_coordinates(*atom_i), pcr->get_coordinates(*atom_j)));
      assert( ! std::isnan(distance) );

      m_Calpha_max_dist_matrix(i,j) = distance;
    }
}

template <class SpectrusTraitsClass>
void T_Spectrus<SpectrusTraitsClass>::build_ENM(Polypeptide_chain_representation* chain){
  // Step 1 : Atom contact map
  m_contacts_finder = new Atoms_contact_finder(*chain, m_cm_dist_threshold);
  if (m_use_dssp)
    m_contacts_finder->collect_hbond_contacts_from_DSSP_file(m_dssp_fname, m_chain_id);

  // Step 2: build ENM
  // Spring constants
  Spring_constants_order_vec stiffnesses;

  // COV and NCOV
  stiffnesses.push_back(std::make_pair(SBL::CSB::CT_COV, m_stiffness_COV));
  stiffnesses.push_back(std::make_pair(SBL::CSB::CT_NCOV, m_stiffness_NCOV));

  // H bonds
  if (m_use_dssp)
    stiffnesses.push_back(std::make_pair(SBL::CSB::CT_HBOND, m_stiffness_HBOND));

  // Salt bridges
  if (m_use_SB)
	stiffnesses.push_back(std::make_pair(SBL::CSB::CT_SB, m_stiffness_SB));

  // return
  m_elastic_network_model = new Elastic_network_model(*chain, m_contacts_finder->get_contacts(), stiffnesses, m_stiffness_mode, m_ncov_mode);
  m_elastic_network_model->set_verbose(m_verbose);
}


// 1 chain
template <class SpectrusTraitsClass>
void T_Spectrus<SpectrusTraitsClass>::compute_fluctuation_matrix_ENM()
{
  initialize_sparse_fluctuation_matrix(); // m_fluctuations);
  
  // Route as in Spectrus:
  // 1. Find contact maps: external
  // 2. Build ENM, from which we get the fluctuation matrix
  // 3. Build similarity matrix passed to spectral clustering

  build_ENM(m_pcr_vec[0]);
  m_elastic_network_model->fill_ENM_Hessian_from_contacts();
  m_elastic_network_model->dump_Hessian();

  // should go into compute_distance_fluctuation_matrix() ?
  m_elastic_network_model->compute_normal_modes(m_use_BDCSVD);
  // std::cout << "End compute_normal_modes" << std::endl;
  m_elastic_network_model->compute_atomic_fluctuations(m_fluctuations);
  // std::cout << "End compute_atomic_fluctuations" << std::endl;
}





// MSA
//i===============================================================================

template <class SpectrusTraitsClass>
void  T_Spectrus<SpectrusTraitsClass>::msa_input_is_valid() const
{
  if (m_spectrus_mode == Spectrus_mode::Spectrus_MSA &&  m_pcr_vec.size() != m_msa->get_nb_sequences()){
    std::cerr << "number of polypeptide structure is not equal to number of sequence in multiple sequence alignment.\n#structures: " << m_pcr_vec.size() << "\n#sequences: " << m_msa->get_nb_sequences() << std::endl;
	std::cerr << "Exiting"; exit(0);
  }
}

// MSA mode
// For 2 Calphas: only one distance available
// the maximum distance beween those residues over all structures
template <class SpectrusTraitsClass>
void T_Spectrus<SpectrusTraitsClass>::compute_Calpha_distance_matrix_MSA()
{
  m_Calpha_max_dist_matrix = Matrix_generic::Zero(m_dim_nvi,m_dim_nvi);
  unsigned num_pairs=0;
  // inspect all pairs of Calpha in the alignment, on a per-structure basis
  for (unsigned i = 0; i < m_dim_nvi; ++i)
    for (unsigned j = i+1; j < m_dim_nvi; ++j){
      bool ij_set = false;
      for (unsigned chain_index = 0; chain_index<m_msa->get_nb_sequences();++chain_index){
        Calphas_vector& Calphas = m_Calphas_vectors[chain_index];
        Polypeptide_chain_representation* pcr = m_pcr_vec[chain_index];
	

	// need to check existence in the alignment in case a small num of - would be tolerated in a column of the MSA
	if (m_msa->unit_exists_from_vai(chain_index, i) && m_msa->unit_exists_from_vai(chain_index, j)){
          const Atom *atom_i = Calphas[m_msa->valid_alignment_index_to_sequence_index(chain_index,i)].get_atom();
          const Atom *atom_j = Calphas[m_msa->valid_alignment_index_to_sequence_index(chain_index,j)].get_atom();
	  
          double distance = sqrt(CGAL::squared_distance(pcr->get_coordinates(*atom_i), pcr->get_coordinates(*atom_j)));
          assert( ! std::isnan(distance) );
	  
	  if (!ij_set) {num_pairs++; ij_set = true;}
	  
          if (distance > m_Calpha_max_dist_matrix(i,j)){
            m_Calpha_max_dist_matrix(i,j) = distance;
          }
        }
      }//loop on chains
    }// loo on j
  std::cout << boost::format("MSA Calpha_dist upper triangular matrix of dim %d and with  with binom(n,2) = %d entries\n") % m_dim_nvi % num_pairs;
}


// Compute the standard deviation of the distance of each pair of residues over
// all structures given. m_fluctuation must already have the correct size.
// NB: in MSA mode, the num of entries in m_fluctuations is the number of pairs
// of  Calpha for which the max distance is less than the threshold
// Also: m_dim_nvi is the alignment length
template <class SpectrusTraitsClass>
void T_Spectrus<SpectrusTraitsClass>::compute_fluctuation_matrix_MSA()
{
  initialize_sparse_fluctuation_matrix(); // m_fluctuations);
  
  // Iterating over all non null entries
  unsigned num_pairs=0;
  for (int k=0; k<m_fluctuations.outerSize(); ++k)
    for (Matrix_sparse::InnerIterator it(m_fluctuations,k); it; ++it){
      unsigned i = it.row(), j = it.col(); // (i,j) \in [0, m_dim_nvi-1] x [0, m_dim_nvi-1]
      num_pairs++;

      // For each chain: see whether the distance (i,j) is available
      unsigned num_pairs_ij = 0;
      double sum = 0., sum2 = 0.;
      for (unsigned chain_index = 0; chain_index<m_msa->get_nb_sequences();++chain_index){
        Calphas_vector& Calphas = m_Calphas_vectors[chain_index];
        Polypeptide_chain_representation* pcr = m_pcr_vec[chain_index];

	// NB: validity_size>0: a position can be valid and still harbour - for some sequences
	if (m_msa->unit_exists_from_vai(chain_index, i) && m_msa->unit_exists_from_vai(chain_index, j)){
	  // xfc  bug: Calpha is not a seq index but a contiguous_aa_index
          const Atom *atom_i = Calphas[m_msa->valid_alignment_index_to_sequence_index(chain_index,i)].get_atom();
          const Atom *atom_j = Calphas[m_msa->valid_alignment_index_to_sequence_index(chain_index,j)].get_atom();

          double square_distance = CGAL::squared_distance(pcr->get_coordinates(*atom_i), pcr->get_coordinates(*atom_j));
          assert( ! std::isnan(square_distance) );
	  
          num_pairs_ij++;
          sum += sqrt(square_distance);
          sum2 += square_distance;
        }
      }

      // check for pairs of residues that never coexist and need to be considered when computing fluctuations
      if (num_pairs_ij == 0){
        m_residues_never_coexist.push_back(std::make_pair(i,j));
        std::cerr << "residues "<<i<<" and "<<j<<" are never in the same chains. Unable to compute their distance fluctuations\n";
        std::cerr << "they correspond to residues " << m_msa->valid_alignment_index_to_sequence_index(0,i) << " and "
        << m_msa->valid_alignment_index_to_sequence_index(0,j) << " in chain " << m_msa->get_sequence_name(0) << "\n" << std::endl;
      }
      assert(num_pairs_ij != 0);
      if (num_pairs_ij == 1){
        m_residues_never_coexist.push_back(std::make_pair(i,j));
        std::cerr << "residues "<<i<<" and "<<j<<" only once in the same chains. Unable to compute their distance fluctuations\n";
        std::cerr << "they correspond to residues " << m_msa->valid_alignment_index_to_sequence_index(0,i) << " and "
        << m_msa->valid_alignment_index_to_sequence_index(0,j) << " in chain " << m_msa->get_sequence_name(0) << "\n" << std::endl;
      }
      assert(num_pairs_ij != 1);

      // fluct^2 = <d_ij^2> - <d_ij>^2
      double fluctuation = std::sqrt( sum2/num_pairs_ij - pow(sum / num_pairs_ij,2) );
      it.valueRef() = fluctuation;
    }
  unsigned s = m_fluctuations.outerSize();
  std::cout << boost::format("MSA Calpha_dist upper triangular matrix of dim %d and with  with binom(n,2) = %d entries\n") % m_dim_nvi % num_pairs;
  std::cout << boost::format("MSA fluctuations computed: %d pairs out of %dx%s=%d possible ones\n")   % num_pairs % s % s % (s*s);
}

// Generic functions
//i===============================================================================




template <class SpectrusTraitsClass>
void T_Spectrus<SpectrusTraitsClass>::initialize_sparse_fluctuation_matrix()//Matrix_sparse& matrix)
{
  //To efficiently construct an Eigen Sparse Matrix, we need
  //to put triplets (i,j,value) in a vector. cf http://www.eigen.tuxfamily.org/dox/group__TutorialSparse.html#TutorialSparseFilling
  std::vector<Triplet_matrix_elem> sparse_matrix_triplets;
  sparse_matrix_triplets.reserve(m_dim_nvi*m_dim_nvi); // at most m_dim_nvi^2 values
  unsigned num=0, nope=0;
  for (unsigned i = 0; i < m_dim_nvi; ++i)
    for (unsigned j = i+1; j < m_dim_nvi; ++j){
      if (m_Calpha_max_dist_matrix(i,j)  <= m_similarity_dist_threshold){
        sparse_matrix_triplets.push_back(Triplet_matrix_elem(i,j,1.)); num++;
      } else nope++;
    }
  std::cout << boost::format("Spectrus::initialize_sparse_fluctuation_matrix upper triangular used/unused/total/n*n: %d/%d/%d/%d\n") %
    num % nope % (num+nope) % (m_dim_nvi*m_dim_nvi);

  // matrix = Matrix_sparse(m_dim_nvi,m_dim_nvi);
  // matrix.setFromTriplets(sparse_matrix_triplets.begin(), sparse_matrix_triplets.end());
  m_fluctuations = Matrix_sparse(m_dim_nvi,m_dim_nvi);
  m_fluctuations.setFromTriplets(sparse_matrix_triplets.begin(), sparse_matrix_triplets.end());

}


// Compute a matrix of similarity from a matrix of dissimilarity
// by passing each value into a decreasing function
template <class SpectrusTraitsClass>
void T_Spectrus<SpectrusTraitsClass>::
compute_similarity_matrix_from_fluctuations(Matrix_sparse& DM_weights)
{
  // calculate median and mean over all pairs of residues that are closer than m_similarity_dist_threshold
  std::vector<double> mf_flat;
  double sum = 0;
  unsigned number_pairs = 0;

  // outerSize: num rows
  for (int k=0; k<m_fluctuations.outerSize(); ++k)
    for (Matrix_sparse::InnerIterator it(m_fluctuations,k); it; ++it){
      mf_flat.push_back(it.value());
      sum += it.value();
      number_pairs++;
    }

  double mean = sum/number_pairs;

  std::sort(mf_flat.begin(), mf_flat.end());
  double mf_median;
  if (mf_flat.size() % 2 == 0){
    mf_median = (mf_flat[unsigned(mf_flat.size() / 2)] + mf_flat[unsigned(mf_flat.size() / 2 - 1)]) / 2.0;
  }
  else{
    mf_median = mf_flat[unsigned(mf_flat.size() / 2)];
  }

  // fill similarity matrix
  DM_weights = Matrix_sparse(m_fluctuations);
  for (int k=0; k<m_fluctuations.outerSize(); ++k)
    for (Matrix_sparse::InnerIterator it(m_fluctuations,k); it; ++it){
      double similarity = exp(-pow(it.value(), 2) / (2. * pow(mean, 2)));

      if (std::isnan(similarity)){
        std::cerr << "nan : "<<it.row()<<" "<<it.col()<<std::endl;
      }
      assert( ! std::isnan(similarity));
      DM_weights.coeffRef(it.row(),it.col()) = similarity; // to delete if above works
    }

  std::cout << boost::format("T_Spectrus::compute_similarity_matrix_from_fluctuations:: fluctuation mean/median are %.2f/%.2f\n") % mean % mf_median;
}



template <class SpectrusTraitsClass>
void T_Spectrus<SpectrusTraitsClass>::build_diffusion_map_graph_from_similarities()
{
  // add vertices
  std::vector<SCG_vertex> vces(m_dim_nvi);
  for (unsigned i = 0; i < m_dim_nvi; i++)
    vces[i] = add_vertex(m_g);
  // add edges
  for (int k=0; k<m_sim_DM_weight_matrix.outerSize(); ++k)
    for (Matrix_sparse::InnerIterator it(m_sim_DM_weight_matrix,k); it; ++it){
      if (it.row() != it.col()){
        SCG_edge e = add_edge(vces[it.row()], vces[it.col()], m_g).first;
        m_g[e].weight = it.value();
      }
    }
  std::cout << boost::format("End compute_graph with %d vertices and %d edges\n") % num_vertices(m_g) % num_edges(m_g);

}


// Clustering
//ii-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=

template <class SpectrusTraitsClass>
void T_Spectrus<SpectrusTraitsClass>::permute_cluster_id(unsigned k, std::vector<std::size_t>& clusters)
{
  // to ease data analysis, we permute the cluster id in such a way that homologous domains
  // are more likely to have the same cluster id. This is achieved by sorting the clusters
  // by a function of their average position within the sequence and of their length. This causes
  // cluster with the same average position and the same length to have the same index after sorting
  std::vector<size_t> center_of_mass_within_sequence(k);
  std::vector<size_t> cluster_size(k);
  for (size_t i = 0; i < clusters.size(); i++){
    center_of_mass_within_sequence[clusters[i]] += i;
    cluster_size[clusters[i]] += 1;
  }
  // compute a 'key' for each cluster: size * ave_position_in_sequence
  std::vector<std::pair<double,size_t>> to_sort(k);
  for (size_t i = 0; i<k; i++){
    assert( cluster_size[i] != 0 );
    to_sort[i] = std::make_pair(clusters.size() * center_of_mass_within_sequence[i]/cluster_size[i] + cluster_size[i], i);
  }
  std::sort(to_sort.begin(),to_sort.end());
  std::vector<size_t> old_id_to_new_id(k);
  // canonical ordering given by sorted keys
  for(size_t i = 0; i<k; i++)
    old_id_to_new_id[to_sort[i].second] = i;
  // replace the old cluster index by the new one
  for(size_t i =0; i<clusters.size(); i++){
    clusters[i] = old_id_to_new_id[ clusters[i] ];
  }

}

// cluster name: spectrus-cluster-{pdbid-chainid|msa}-k.txt
template <class SpectrusTraitsClass>
void T_Spectrus<SpectrusTraitsClass>::save_clustering(unsigned k, std::vector<std::size_t>& clustering)
{
  // ENM or DM mode: single pdb file processed
  // if (m_msa == nullptr){
  if (m_spectrus_mode == Spectrus_mode::Spectrus_ENM || m_spectrus_mode == Spectrus_mode::Spectrus_DM){
    std::ostringstream file_name_stream;
    if (m_result_dir.size() != 0){
      file_name_stream << m_result_dir << "/";
    }
    assert(m_pdb_ids.size() == 1);
    file_name_stream << "spectrus-clustering-" << m_pdb_ids[0] << "-" << m_chain_id << "-k" << k << ".txt";
    std::ofstream out_clusters(file_name_stream.str());
    bool first_line = true;
    for (std::size_t aa_index : clustering){
      if (first_line) {
        first_line = false;
      }
      else {
        out_clusters << "\n";
      }
      out_clusters << aa_index; // xfc todo: recover seq index from contiguous_ca_index
    }
  }
  // MSA or FLUCT mode
  else {
    for (unsigned chaini = 0; chaini < m_msa->get_nb_sequences(); chaini++){
      std::ostringstream file_name_stream;
      if (m_result_dir.size() != 0){
        file_name_stream << m_result_dir << "/";
      }
      // file_name_stream << "cluster_" << k << "_" << m_msa->get_sequence_name(chaini) << ".txt";
      file_name_stream << "spectrus-clustering-" << m_pdb_ids[chaini] << "-" << m_msa->get_sequence_name(chaini) << "-k" << k << ".txt";
      std::ofstream out_clusters(file_name_stream.str());

      // parse all positions in the sequence/MSA: only dump the aa processed in the clustering ie corresponding to valid positions
      bool first_line = true;
      for (unsigned i=0 ; i < m_msa->get_sequence_length(chaini) ; i++){
        if (first_line)           first_line = false;
        else           out_clusters << "\n";
	
        if (m_msa->is_position_valid(m_msa->sequence_index_to_alignment_index(chaini,i))){
          out_clusters << clustering[ m_msa->sequence_index_to_valid_alignment_index(chaini,i) ];
        }
        else {
          out_clusters << "-";
        }

      }
    }
  }
}

template <class SpectrusTraitsClass>
void T_Spectrus<SpectrusTraitsClass>::save_scores(std::vector<Spectrus_scores>& scores_vec, std::string fname)
{
  // saves a csv file
  std::ostringstream file_name_stream;
  if (m_result_dir.size() != 0){
    file_name_stream << m_result_dir << "/";
  }
  file_name_stream << fname;

  std::cout << "...Spectrus: dumping scores " << file_name_stream.str() << "\n";
  std::ofstream out_scores(file_name_stream.str());
  out_scores << "k,distance_stdev,ave_ratio_distances_NN1_NN2,norm_ave_ratio_distances_NN1_NN2,BIC";
  for (auto& scores : scores_vec){
    out_scores << "\n" << scores.get_k() << "," << scores.get_stdev() << "," << scores.get_dist_ratio()<<"," << scores.get_norm_dist_ratio()<<","<<scores.get_BIC();
  }
  out_scores << std::endl;
}

// Main
//ii-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=

template <class SpectrusTraitsClass>
void T_Spectrus<SpectrusTraitsClass>::dump_matrix(Matrix_generic& m, std::string fname){
  // dumps a matrix in a file, the format can be read in python using np.loadtxt
  std::ostringstream file_name_stream;
    if (m_result_dir.size() != 0){
      file_name_stream << m_result_dir << "/";
    }
    file_name_stream << fname;
    std::ofstream out_matrix(file_name_stream.str());
    for (unsigned i = 0; i< m.rows();i++){
      for (unsigned j = 0; j< m.cols();j++){
        out_matrix << m(i,j) << " ";
      }
      out_matrix << "\n";
    }
}


template <class SpectrusTraitsClass>
void T_Spectrus<SpectrusTraitsClass>::dump_matrix(Matrix_sparse& m,std::string fname ){
  // dumps a sparse matrix in a file, the format can be read in python using np.loadtxt
  std::ostringstream file_name_stream;
    if (m_result_dir.size() != 0){
      file_name_stream << m_result_dir << "/";
    }
    file_name_stream << fname;
    std::ofstream out_matrix(file_name_stream.str());
    for (unsigned i = 0; i< m.rows();i++){
      for (unsigned j = 0; j< m.cols();j++){
        out_matrix << m.coeff(i,j) << " ";
      }
      out_matrix << "\n";
    }
}


  // todo change into workflow
  // call the previous functions
template <class SpectrusTraitsClass>
void T_Spectrus<SpectrusTraitsClass>::doit_all()

  {
    std::cout << "+++ Running spectrus++ in mode " << Spectrus_mode_str[m_spectrus_mode];
    if (m_spectrus_mode != Spectrus_MSA)
      std::cout << boost::format(", with ENM modes sitffness: %s, and ncov: %s\n") %   SBL::CSB::ENM_stiffness_mode_str[m_stiffness_mode] %  SBL::CSB::NCOV_mode_str[m_ncov_mode];
    else
      std::cout << "\n";
    collect_Calphas();

    // Find the dimension of the matrices to compute and
    // compute the max distance between each residues to optimize out the
    // pairs that we will never consider
    switch (m_spectrus_mode){
    case Spectrus_mode::Spectrus_DM:
    case Spectrus_mode::Spectrus_ENM:
      compute_Calpha_distance_matrix_ENM();
      break;
    case Spectrus_mode::Spectrus_MSA:
      compute_Calpha_distance_matrix_MSA();
      break;
    }

    if (m_verbose)
      dump_matrix(m_Calpha_max_dist_matrix, "max distance");

    // Step 1 : Compute a similarity matrix
    // DM mode: sim. matrix is the contact matrix
    if (m_spectrus_mode == Spectrus_mode::Spectrus_DM){
      build_ENM(m_pcr_vec[0]);
      m_elastic_network_model->fill_DM_weights_matrix_from_contacts(m_sim_DM_weight_matrix);
    }
    // ENM or MSA mode: fluctuation matrix computed to obain the similarity matrix
    else {
      // we initialize the sparse matrix to only account for pairs of residue of distance lower
      // than a threshold
      // initialize_sparse_fluctuation_matrix(); // m_fluctuations);

      // ENM case : Fluctuations are derived from the ENM
      if (m_spectrus_mode == Spectrus_mode::Spectrus_ENM)
        compute_fluctuation_matrix_ENM();
      // Multiple polypeptide case : Fluctuation are derived from multiple structures
      else
        compute_fluctuation_matrix_MSA();

      if (m_verbose)
        dump_matrix(m_fluctuations,"fluctuation.txt");

      // Step 3: similarity matrix computed from fluctuations
      compute_similarity_matrix_from_fluctuations(m_sim_DM_weight_matrix);
    }

    if (m_verbose)
      dump_matrix(m_sim_DM_weight_matrix,"similarity.txt");

    // Step 4: spectral clustering for a given value of k: external
    // compute_graph();
    build_diffusion_map_graph_from_similarities();
    Spectral_clust sc(m_g); // preprocess already called in constructor
    // sc.set_verbose(m_verbose);

    // Step 4b: k_means iterations
    std::vector<Spectrus_scores> spectrus_scores_best;
    std::vector<Spectrus_scores> spectrus_scores_all;
    std::cout << "...Spectrus: running  k_means for k = ";
    for (unsigned k = m_min_k; k <= m_max_k; k++){
      std::cout << k << " ";
      std::vector<std::size_t> best_clustering;
      K_means_scores km_scores_best;
      bool best_set = false;
      unsigned repeats_ok = 0;

      // run k_means repeats
      for (unsigned i = 0; i < m_number_k_means_repeats; i++){
        std::vector<std::size_t> clustering;// index of cluster for each data point
        K_means_scores km_scores = sc.run_k_means(k, &clustering);

	// std::cout << boost::format("haha k i empty-clusts: %d %d %d\n") % k % i % km_scores.get_num_empty_clusters();

	// empty clusters => discard clustering
	if (km_scores.get_num_empty_clusters() > 0)
	  continue;

	repeats_ok++;
	spectrus_scores_all.push_back(get_normalized_spectrus_score(km_scores, k, clustering.size()));
	if (!best_set){
	  best_set = true;
	  km_scores_best = km_scores;
	  best_clustering = std::move(clustering);
	  //std::cout << "setting at iter " << i << "\n";
	}
	// possibly update if better clustering just obtained
	else{
	  // NB: in Spectrus_run.py/save_quality_score_plot():
	  // Better clustering: d2/d1 increases
	  //if (km_scores.get_stdev() < km_scores_best.get_stdev()){
	  if (km_scores.get_dist_ratio() > km_scores_best.get_dist_ratio()){//old-score-old
	  //if (km_scores.get_dist_ratio() < km_scores_best.get_dist_ratio()){//new-score-new
	    km_scores_best = km_scores;
	    best_clustering = std::move(clustering);
	    //std::cout << "updating at iter " << i << "\n";
	  }
	}// end update
      }// end repeats
      if (best_set){
	spectrus_scores_best.push_back(get_normalized_spectrus_score(km_scores_best, k, best_clustering.size()));
	// to ease data analysis, we permute the cluster id in such a way that homologous domains
	// are likely to correspond to the same residues
	permute_cluster_id(k, best_clustering);
	assert(best_clustering.size() == m_dim_nvi);
	save_clustering(k, best_clustering);
	best_clustering.clear(); // size reset to 0
      }// best_set
    } // iteration for k
    std::cout << "\n";
    
    save_scores(spectrus_scores_best,"scores-best.csv");                        
    save_scores(spectrus_scores_all,"scores-repeats.csv");                      
    std::cout << "---Spectrus++ done\n";         

    /*
    std::string sfname;
    // best scores
    if (m_spectrus_mode == Spectrus_mode::Spectrus_MSA) sfname = "spectrus-scores-best-MSA.csv";
    else                                                sfname = "spectrus-scores-best-" + m_pdb_id + ".csv";
    save_scores(spectrus_scores_best, sfname + "" + ".csv");
    
    // all scores ie for all repeats
    if (m_spectrus_mode == Spectrus_mode::Spectrus_MSA) sfname = "spectrus-scores-repeats-MSA.csv";
    else                                                sfname = "spectrus-scores-repeats-" + m_pdb_id + ".csv";
    save_scores(spectrus_scores_all, sfname + "");
    */

    std::cout << "---Spectrus++ done\n";
  }


#endif
