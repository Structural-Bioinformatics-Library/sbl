#pragma once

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

#include <SBL/GT/Cluster_engine_spectral_clustering.hpp>
#include <SBL/CSB/Polypeptide_chain_contacts_finder.hpp>

#include "Elastic_network_model.hpp" // todo move
#include "kmeans-prefactors.hpp"


// Spectraldom modes are: Multiple_Seq_Alignment; Diffusion_maps; Elastic_network_mode
enum Spectraldom_mode {Spectraldom_DM, Spectraldom_ENM, Spectraldom_MSA};
const char* Spectraldom_mode_str[] = {"Spectraldom_DM", "Spectraldom_ENM", "Spectraldom_MSA"};

// data class to hold the result of a k-mean run
template<class K_means_score>
class T_Spectraldom_scores : public K_means_score
{
  protected:
    double m_norm_dist_ratio;

  public:
    T_Spectraldom_scores() : K_means_score(), m_norm_dist_ratio(0.){}
    T_Spectraldom_scores(K_means_score k_means_score, double norm_dist_ratio) : K_means_score(k_means_score), m_norm_dist_ratio(norm_dist_ratio){}
    T_Spectraldom_scores(unsigned k, double stdev, double dist_ratio, double BIC, double norm_dist_ratio) : K_means_score(k,stdev,dist_ratio,BIC), m_norm_dist_ratio(norm_dist_ratio) {}

  double get_norm_dist_ratio(){ return m_norm_dist_ratio;}
  //void set_norm_dist_ratio(double norm_dist_ratio){ m_norm_dist_ratio = norm_dist_ratio;}
};


/**
\sbl_add_package_main_class{Spectral_domain_explorer, T_Spectraldom, Algorithm to decompose a structure into quasi-rigid domains,

    \details See the publications for the dtails. It should be noticed that
    the algorithm uses contiguous indices corresponding to the Calphas found in the structure\, which means:
    for a single structure: indices contiguous even if gaps in the structure;
    for multiple structures in MSA_mode: contiguous corresponding to valid positions in the MSA
    NB: the number of such residues/Calphas is m_dim_nvi.

    \tparam SpectraldomTraitsClass : the traits class defining the required types
}
*/

template <class SpectraldomTraitsClass>
class T_Spectraldom
{
  // Types
  public:
  typedef T_Spectraldom<SpectraldomTraitsClass> Self;
  typedef typename SpectraldomTraitsClass::AA_Polypeptide_chain Polypeptide_chain;
  typedef typename Polypeptide_chain::Residues_iterator Residues_iterator;
  typedef typename SpectraldomTraitsClass::Multiple_sequence_alignment Multiple_sequence_alignment;
  typedef typename Multiple_sequence_alignment::Seq_unit_presence_filter Seq_unit_presence_filter;

  typedef typename Polypeptide_chain::Point_3 Point_3;
  typedef typename Polypeptide_chain::Atom Atom;
  typedef typename Polypeptide_chain::Residue Residue;
  typedef SBL::CSB::T_Point_xyz_with_atom<Atom> Point_xyz_with_atom;

  // For contact map construction
  typedef SBL::CSB::T_Polypeptide_chain_contacts_finder<Polypeptide_chain> Atoms_contact_finder;

  typedef SBL::CSB::T_Elastic_network_model<Polypeptide_chain> Elastic_network_model;
  typedef typename Elastic_network_model::Matrix_fluctuations Matrix_fluctuations;
  typedef typename Elastic_network_model::Vector Vector_ENM;
  typedef typename Elastic_network_model::Spring_constants_order_vec Spring_constants_order_vec;

  typedef std::list<unsigned> Domain_type;
  typedef SBL::GT::T_Spectral_clustering<SBL::GT::SC_graph_type> Spectral_clust;

  // For k-means used in spectal clustering: all score including stdev of distances,
  // ave ratio of distances to first 2 cluster centers
  typedef Spectral_clust::K_means_scores K_means_scores; // Used to be Scores
  typedef T_Spectraldom_scores<K_means_scores> Spectraldom_scores;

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

  // number of time to run k_means for each k to find the best clustering
  unsigned m_number_k_means_repeats = 10;


  Spectraldom_mode  m_spectraldom_mode = Spectraldom_mode::Spectraldom_DM;

  // Whether the elastic network model must use a dssp file to get info about h-bonds
  bool m_use_SSE = false;
  std::string m_dssp_fname = "";

  bool m_use_SB = false;
  std::string m_SB_fname = "";

  // chain id: used for HBonds in DSSP files
  // char m_chain_id = 'A';

  // Eigensolver
  bool m_use_BDCSVD = true;


  //Data structures
  unsigned m_dim_nvi = 0; // dim  : num valid indices in MSA

  Calpha_vectors m_Calphas_vectors;
  std::vector<int> m_resseqnum_min; // resid of the first Calpha found in a chain

  // m_msa is only used if mode = MSA
  Multiple_sequence_alignment* m_msa = nullptr;

  std::vector<std::string>& m_pdb_ids;
  std::vector<const Polypeptide_chain*>& m_pcr_vec;

  // This vector is filled with the pair of residues that never coexist or coexist only once
  // it's currently useless, but could be used to implement a strategy to deal with such pairs of residues
  std::vector<std::pair<unsigned,unsigned>> m_residues_never_coexist;

  // These object are only valid if mode = ENM
  Atoms_contact_finder* m_contacts_finder = nullptr;
  Elastic_network_model* m_elastic_network_model = nullptr;

  double m_stiffness_COV = 2.; // 10.;
  double m_stiffness_NCOV = 1.;
  double m_stiffness_HBOND = 0.5;
  double m_stiffness_SB  = 2;
  double m_stiffness_SS  = 2;

  // Matrices for the clustering process
  Matrix_sparse m_fluctuations_vai;
  Matrix_sparse m_sim_DM_weight_matrix;
  Matrix_generic m_Calpha_max_dist_matrix;//ENM: only one dist; MSA: largest dist on all pairs of structures
  SBL::GT::SC_graph_type m_g;

  // where to put the output files
  std::string m_result_dir = "";

public:

  // Distance threshold used to build the contact map
  static double s_dmax_contacts; // m_cm_dist_threshold = 10;
  static bool s_use_SSE;

  // max k to perform k-means
  static unsigned s_min_k; //  = 2;
  static unsigned s_max_k; //  = 10;

  // Verbosity
  static bool s_verbose;

public :

  // Public interface: if no mode is provided, default to MSA
  T_Spectraldom(std::vector<std::string>& pdb_ids, std::vector<const Polypeptide_chain*>& pcr_vec,
	     std::string result_dir) :
    m_pdb_ids(pdb_ids),
    m_pcr_vec(pcr_vec),
    m_result_dir(result_dir)
  {}

  T_Spectraldom(const Polypeptide_chain* pcr, std::string result_dir) :
    m_result_dir(result_dir)
  { m_pcr_vec.push_back(pcr);  }

  ~T_Spectraldom(){
    if (m_contacts_finder != nullptr){
      delete m_contacts_finder;
      m_contacts_finder = nullptr;
    }
    if (m_elastic_network_model != nullptr){
      delete m_elastic_network_model;
      m_elastic_network_model = nullptr;
    }
  }

  std::string get_sequence_name(unsigned chain_i){
	assert(chain_i>=0 && chain_i < m_pcr_vec.size());
	return
	  (boost::format("%s-%s") % m_pdb_ids[chain_i] %  m_pcr_vec[chain_i]->get_chain_id()).str();
  }

  void set_spectraldom_mode(Spectraldom_mode s_mode) {m_spectraldom_mode = s_mode;}

  void msa_input_is_valid() const;
  void set_msa(Multiple_sequence_alignment* msa) {m_msa = msa; this->msa_input_is_valid(); }

  void set_non_covalent_stiffness(double non_covalent_stiffness){m_stiffness_NCOV = non_covalent_stiffness;}
  void set_covalent_stiffness(double covalent_stiffness){m_stiffness_COV = covalent_stiffness;}
  void set_hbond_stiffness(double h_bond_stiffness){m_stiffness_HBOND = h_bond_stiffness;}
  void use_SSE(){Self::s_use_SSE = true;}
  void set_dssp_fname(std::string dssp_fname){Self::s_use_SSE=true; m_dssp_fname = dssp_fname;}
  // void set_chain_id(char chain_id){m_chain_id = chain_id;} // used for HBonds in DSSP files
  // matrices of distances between pairs of Calpha
  // void set_contact_map_dist_threshold(double cm_dist_threshold ){m_cm_dist_threshold = cm_dist_threshold;}

  void set_use_BDCSVD(bool use_BDCSVD){m_use_BDCSVD = use_BDCSVD;}
  // void set_verbose (bool verbose ){m_verbose = verbose ;}

  // Building the models
  //ii-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=
  void collect_Calphas__valid();

  // ENM model
  void build_ENM(const Polypeptide_chain*);
  void compute_Calpha_distance_matrix_ENM(); // max over 1 pair since only 1 structure !
  void compute_fluctuation_matrix_ENM();

  // MSA
  void compute_Calpha_distance_matrix_MSA(); // max over the set of structures passed
  void compute_fluctuation_matrix_MSA();
  void compute_similarity_matrix_from_fluctuations(Matrix_sparse& DM_weights);


  // Generic functions
  //depends on the num of pairs found; (i,j) \gets 1 ... value changed to fluctuation later
  void initialize_sparse_fluctuation_matrix__valid_indices();

  // void set_similarity_distance_threshold(double distance_threshold){m_similarity_dist_threshold = distance_threshold;}
  void build_weighted_graph_from_similarities();

  // Clustering
  //ii-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=
  //void set_min_k(unsigned min_k){m_min_k = min_k;}
  //void set_max_k(unsigned max_k){m_max_k = max_k;}

  // compute a normalized score from a k-mean score by dividing the dist_ratio by a prefactor
  // NB: Eq (2) in the Spectrus paper uses dist_to_second_NN/dist_to_first_NN and therefore a normalization
  // as rho(Q)/rho_ref(Q): the larger the better.
  // Since the ratio dist_to_second_NN/dist_to_first_NN is numerically unstable,
  // we used instead dist_to_first_NN/dist_to_second_NN, with two implications:
  // 1. the smaller the better
  // 2. the normalization becomes rho_ref(Q)/rho(Q)
  Spectraldom_scores get_normalized_spectraldom_score(K_means_scores s, unsigned k, unsigned n){
	unsigned last = prefactor::M_ik_to_k_map.back(); // largest value of k in the table
	assert(k <= last);
	return Spectraldom_scores(s,  prefactor::get_value(k,n) / s.get_dist_ratio_d1_d2() );}

  void dump_scores(std::vector<Spectraldom_scores>&,std::string);
  void dump_clustering(unsigned, std::vector<std::size_t>&);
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

// Static params for the command line
template <class SpectraldomTraitsClass> double T_Spectraldom<SpectraldomTraitsClass>::s_dmax_contacts = 10;
template <class SpectraldomTraitsClass> bool   T_Spectraldom<SpectraldomTraitsClass>::s_use_SSE = false;

template <class SpectraldomTraitsClass> unsigned T_Spectraldom<SpectraldomTraitsClass>::s_min_k = 2;
template <class SpectraldomTraitsClass> unsigned T_Spectraldom<SpectraldomTraitsClass>::s_max_k = 10;

template <class SpectraldomTraitsClass> bool   T_Spectraldom<SpectraldomTraitsClass>::s_verbose = false;

template <class SpectraldomTraitsClass>
void T_Spectraldom<SpectraldomTraitsClass>::collect_Calphas__valid(){

  if (m_spectraldom_mode == Spectraldom_mode::Spectraldom_ENM || m_spectraldom_mode == Spectraldom_mode::Spectraldom_DM){
    m_dim_nvi = m_msa->get_valid_alignment_length();
    std::cout << "Spectraldom mode DM/ENM: valid length and num residues are "
	      << m_dim_nvi << " " << m_pcr_vec[0]->get_number_of_residues() << " residues\n";
  }
  else{
    m_dim_nvi = m_msa->get_valid_alignment_length();
    std::cout << "Spectraldom mode MSA: valid length and alignment length are  "
	      << m_dim_nvi << " " << m_msa->get_alignment_length() << " residues\n";
  }
  m_Calphas_vectors.resize(m_pcr_vec.size());
  m_resseqnum_min.resize(m_pcr_vec.size()); // smallest resid in each chain


  // process all chains
  unsigned chain_i = 0;
  for (const Polypeptide_chain *pcr : m_pcr_vec){
    Calphas_vector& Calphas = m_Calphas_vectors[chain_i];
    Calphas.reserve( m_dim_nvi );
    m_resseqnum_min[chain_i] = pcr->get_first_residue().residue_sequence_number();

    typename Polypeptide_chain::Calpha_const_iterator ca_itb = pcr->calphas_begin(), ca_ite = pcr->calphas_end();
    for ( ; ca_itb != ca_ite; ca_itb++){
      int resseqnum_j = ca_itb->residue_sequence_number();

      // seq_index: resid-1
      // todo: handle insertion codes
      // nb: m_resseqnum_min[chain_i] handles he case resid_min < 1
      unsigned ali_index = m_msa->sequence_index_to_alignment_index(chain_i, resseqnum_j-m_resseqnum_min[chain_i]);
      bool is_valid = m_msa->is_position_valid(ali_index);

      if (is_valid){
	Point_xyz_with_atom p(pcr->get_x(*ca_itb), pcr->get_y(*ca_itb), pcr->get_z(*ca_itb), &(*ca_itb));
	Calphas.push_back(p);
      }
    }
    assert(Calphas.size() == m_dim_nvi);
    chain_i++;
  }
}




// ENM
//i===============================================================================

// ENM mode: for 2 Calphas: only one distance available
template <class SpectraldomTraitsClass>
void T_Spectraldom<SpectraldomTraitsClass>::compute_Calpha_distance_matrix_ENM()
{

  // a single structure: therefore, the max distance matrix is just a distance matrix
  m_Calpha_max_dist_matrix = Matrix_generic::Zero(m_dim_nvi,m_dim_nvi);
  Calphas_vector& Calphas = m_Calphas_vectors[0];
  const Polypeptide_chain* pcr = m_pcr_vec[0];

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

template <class SpectraldomTraitsClass>
void T_Spectraldom<SpectraldomTraitsClass>::build_ENM(const Polypeptide_chain* chain){
  // Step 1 : Atom contact map
  m_contacts_finder = new Atoms_contact_finder(*chain, Self::s_dmax_contacts);
  if (m_dssp_fname  != "")
    m_contacts_finder->collect_hbond_contacts_from_DSSP_file(m_dssp_fname, chain->get_chain_id());
  else if (Self::s_use_SSE)
    m_contacts_finder->collect_SSE_contacts_from_PDB_file(m_pdb_ids[0], chain->get_chain_id());

  // Step 2: build ENM
  // Spring constants
  Spring_constants_order_vec stiffnesses;

  // COV and NCOV
  stiffnesses.push_back(std::make_pair(SBL::CSB::CT_COV, m_stiffness_COV));
  stiffnesses.push_back(std::make_pair(SBL::CSB::CT_NCOV, m_stiffness_NCOV));

  // H bonds
  if (Self::s_use_SSE)
    stiffnesses.push_back(std::make_pair(SBL::CSB::CT_HBOND, m_stiffness_HBOND));

  // Salt bridges
  if (m_use_SB)
	stiffnesses.push_back(std::make_pair(SBL::CSB::CT_SB, m_stiffness_SB));

  // NB: get_contacts() returns pairs of resids in contact
  m_elastic_network_model = new Elastic_network_model(*chain, m_contacts_finder->get_contacts(), stiffnesses);
  m_elastic_network_model->set_verbose(Self::s_verbose);
}


// 1 chain
template <class SpectraldomTraitsClass>
void T_Spectraldom<SpectraldomTraitsClass>::compute_fluctuation_matrix_ENM()
{
  initialize_sparse_fluctuation_matrix__valid_indices();

  // Route as in the original Spectrus:
  // 1. Find contact maps: external
  // 2. Build ENM, from which we get the fluctuation matrix
  // 3. Build similarity matrix passed to spectral clustering

  build_ENM(m_pcr_vec[0]);
  m_elastic_network_model->fill_matrix_ENM_Hessian_from_residue_contacts();
  m_elastic_network_model->dump_Hessian();

  // should go into compute_distance_fluctuation_matrix() ?
  m_elastic_network_model->compute_normal_modes(m_use_BDCSVD);
  // std::cout << "End compute_normal_modes" << std::endl;
  m_elastic_network_model->compute_atomic_fluctuations(m_fluctuations_vai);
  // std::cout << "End compute_atomic_fluctuations" << std::endl;
}





// MSA
//i===============================================================================

template <class SpectraldomTraitsClass>
void  T_Spectraldom<SpectraldomTraitsClass>::msa_input_is_valid() const
{
  if (m_spectraldom_mode == Spectraldom_mode::Spectraldom_MSA &&  m_pcr_vec.size() != m_msa->get_nb_sequences()){
    std::cerr << "number of polypeptide structure is not equal to number of sequence in multiple sequence alignment.\n#structures: " << m_pcr_vec.size() << "\n#sequences: " << m_msa->get_nb_sequences() << std::endl;
	std::cerr << "Exiting"; exit(0);
  }
}

// MSA mode
// For 2 Calphas: only one distance available
// the maximum distance beween those residues over all structures
template <class SpectraldomTraitsClass>
void T_Spectraldom<SpectraldomTraitsClass>::compute_Calpha_distance_matrix_MSA()
{
  m_Calpha_max_dist_matrix = Matrix_generic::Zero(m_dim_nvi,m_dim_nvi);
  unsigned num_pairs=0;
  // inspect all pairs of Calpha in the alignment, on a per-structure basis
  for (unsigned i = 0; i < m_dim_nvi; ++i)
    for (unsigned j = i+1; j < m_dim_nvi; ++j){
      bool ij_set = false;
      for (unsigned chain_i = 0; chain_i<m_msa->get_nb_sequences();++chain_i){
        Calphas_vector& Calphas = m_Calphas_vectors[chain_i];
        const Polypeptide_chain* pcr = m_pcr_vec[chain_i];

	// no need to check: recorded Calphas are valid
	// if (m_msa->unit_exists_from_vai(chain_i, i) && m_msa->unit_exists_from_vai(chain_i, j)){

	const Atom *atom_i = Calphas[i].get_atom();
	const Atom *atom_j = Calphas[j].get_atom();

	double distance = sqrt(CGAL::squared_distance(pcr->get_coordinates(*atom_i), pcr->get_coordinates(*atom_j)));
	assert( ! std::isnan(distance) );

	if (!ij_set) {num_pairs++; ij_set = true;}

	if (distance > m_Calpha_max_dist_matrix(i,j)){
	  m_Calpha_max_dist_matrix(i,j) = distance;
	}
        //}//if valid
      }//loop on chains
    }// loo on j
  // std::cout << boost::format("MSA Calpha_dist upper triangular matrix of dim %d and with  with binom(n,2) = %d entries\n") % m_dim_nvi % num_pairs;
}


// Compute the standard deviation of the distance of each pair of residues over
// all structures given. m_fluctuation must already have the correct size.
// NB: in MSA mode, the num of entries in m_fluctuations_vai is the number of pairs
// of  Calpha for which the max distance is less than the threshold
// Also: m_dim_nvi is the alignment length
template <class SpectraldomTraitsClass>
void T_Spectraldom<SpectraldomTraitsClass>::compute_fluctuation_matrix_MSA()
{
  initialize_sparse_fluctuation_matrix__valid_indices();

  // Iterating over all non null entries
  unsigned num_pairs=0;
  for (int k=0; k<m_fluctuations_vai.outerSize(); ++k)
    for (Matrix_sparse::InnerIterator it(m_fluctuations_vai,k); it; ++it){
      unsigned i = it.row(), j = it.col(); // (i,j) \in [0, m_dim_nvi-1] x [0, m_dim_nvi-1]
      num_pairs++;

      // For each chain: see whether the distance (i,j) is available
      unsigned num_pairs_ij = 0;
      double sum = 0., sum2 = 0.;
      for (unsigned chain_i = 0; chain_i<m_msa->get_nb_sequences();++chain_i){
        Calphas_vector& Calphas = m_Calphas_vectors[chain_i];
        const Polypeptide_chain* pcr = m_pcr_vec[chain_i];

	// NB: validity_size>0: a position can be valid and still harbour - for some sequences
	//if (m_msa->unit_exists_from_vai(chain_i, i) && m_msa->unit_exists_from_vai(chain_i, j)){
	const Atom *atom_i = Calphas[i].get_atom();
	const Atom *atom_j = Calphas[j].get_atom();

	double square_distance = CGAL::squared_distance(pcr->get_coordinates(*atom_i), pcr->get_coordinates(*atom_j));
	assert( ! std::isnan(square_distance) );

	num_pairs_ij++;
	sum += sqrt(square_distance);
	sum2 += square_distance;
        //}//if valid
      }//end for sequences

      // check for pairs of residues that never coexist and need to be considered when computing fluctuations
      if (num_pairs_ij == 0){
        m_residues_never_coexist.push_back(std::make_pair(i,j));
        std::cerr << "residues "<<i<<" and "<<j<<" are never in the same chains. Unable to compute their distance fluctuations\n";
        std::cerr << "they correspond to residues " << m_msa->valid_alignment_index_to_sequence_index(0,i) << " and "
        << m_msa->valid_alignment_index_to_sequence_index(0,j) << " in chain " << this->get_sequence_name(0) << "\n" << std::endl;
      }
      assert(num_pairs_ij != 0);
      if (num_pairs_ij == 1){
        m_residues_never_coexist.push_back(std::make_pair(i,j));
        std::cerr << "residues "<<i<<" and "<<j<<" only once in the same chains. Unable to compute their distance fluctuations\n";
        std::cerr << "they correspond to residues " << m_msa->valid_alignment_index_to_sequence_index(0,i) << " and "
        << m_msa->valid_alignment_index_to_sequence_index(0,j) << " in chain " << this->get_sequence_name(0) << "\n" << std::endl;
      }
      assert(num_pairs_ij != 1);

      // fluct^2 = <d_ij^2> - <d_ij>^2
      double fluctuation = std::sqrt( sum2/num_pairs_ij - pow(sum / num_pairs_ij,2) );
      it.valueRef() = fluctuation;
    }
  unsigned s = m_fluctuations_vai.outerSize();
  std::cout << boost::format("Distance threshold used for contacts dmax=%.2f\n") % Self::s_dmax_contacts;
  std::cout << boost::format("MSA Calpha_dist upper triangular matrix of dim %d and with  with binom(n,2) = %d entries\n") % m_dim_nvi % num_pairs;
  std::cout << boost::format("MSA fluctuations computed: %d pairs out of %dx%s=%d possible ones\n")   % num_pairs % s % s % (s*s);
}

// Generic functions
//i===============================================================================




template <class SpectraldomTraitsClass>
void T_Spectraldom<SpectraldomTraitsClass>::initialize_sparse_fluctuation_matrix__valid_indices()
{
  //To efficiently construct an Eigen Sparse Matrix, we need
  //to put triplets (i,j,value) in a vector. cf http://www.eigen.tuxfamily.org/dox/group__TutorialSparse.html#TutorialSparseFilling
  std::vector<Triplet_matrix_elem> sparse_matrix_triplets;
  sparse_matrix_triplets.reserve(m_dim_nvi*m_dim_nvi); // at most m_dim_nvi^2 values
  unsigned num=0, nope=0;
  for (unsigned i = 0; i < m_dim_nvi; ++i)
    for (unsigned j = i+1; j < m_dim_nvi; j++){ // ++j !!!
      if (m_Calpha_max_dist_matrix(i,j)  <= Self::s_dmax_contacts){
        sparse_matrix_triplets.push_back(Triplet_matrix_elem(i,j,1.)); num++;
      } else nope++;
    }
  std::cout << boost::format("Spectraldom::initialize_sparse_fluctuation_matrix upper triangular used/unused/total/n*n: %d/%d/%d/%d\n") %
    num % nope % (num+nope) % (m_dim_nvi*m_dim_nvi);

  // matrix = Matrix_sparse(m_dim_nvi,m_dim_nvi);
  // matrix.setFromTriplets(sparse_matrix_triplets.begin(), sparse_matrix_triplets.end());
  m_fluctuations_vai = Matrix_sparse(m_dim_nvi,m_dim_nvi);
  m_fluctuations_vai.setFromTriplets(sparse_matrix_triplets.begin(), sparse_matrix_triplets.end());

}


// Compute a matrix of similarity from a matrix of dissimilarity
// by passing each value into a decreasing function
template <class SpectraldomTraitsClass>
void T_Spectraldom<SpectraldomTraitsClass>::
compute_similarity_matrix_from_fluctuations(Matrix_sparse& DM_weights)
{
  // calculate median and mean over all pairs of residues that are closer than m_similarity_dist_threshold
  std::vector<double> mf_flat;
  double sum = 0;
  unsigned number_pairs = 0;

  // outerSize: num rows
  for (int k=0; k<m_fluctuations_vai.outerSize(); ++k)
    for (Matrix_sparse::InnerIterator it(m_fluctuations_vai,k); it; ++it){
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
  DM_weights = Matrix_sparse(m_fluctuations_vai);
  for (int k=0; k<m_fluctuations_vai.outerSize(); ++k)
    for (Matrix_sparse::InnerIterator it(m_fluctuations_vai,k); it; ++it){
      double similarity = exp(-pow(it.value(), 2) / (2. * pow(mean, 2)));

      if (std::isnan(similarity)){
        std::cerr << "nan : "<<it.row()<<" "<<it.col()<<std::endl;
      }
      assert( ! std::isnan(similarity));
      DM_weights.coeffRef(it.row(),it.col()) = similarity; // to delete if above works
    }

  std::cout << boost::format("T_Spectraldom::compute_similarity_matrix_from_fluctuations_vai:: fluctuation mean/median are %.2f/%.2f\n") % mean % mf_median;
}


// NB: weights have been built irrespective of the MSA and valid indices.
// Thus, we now need to retain selected weights only
template <class SpectraldomTraitsClass>
void T_Spectraldom<SpectraldomTraitsClass>::build_weighted_graph_from_similarities()
{
  // add vertices: indices are valid_indices only
  std::vector<SBL::GT::SCG_vertex> vces(m_dim_nvi);
  for (unsigned i = 0; i < m_dim_nvi; i++)
    vces[i] = add_vertex(m_g);
  // add edges
  // NB: recall that ENM manipulates contiguous indices and not residue sequence numbers
  for (int k=0; k<m_sim_DM_weight_matrix.outerSize(); ++k)
    for (Matrix_sparse::InnerIterator it(m_sim_DM_weight_matrix,k); it; ++it){
      unsigned contigi_i = it.row(), contigi_j = it.col();
      if (contigi_i != contigi_j){
	// bug: vces is for valid indices only
	// todo use contigi_to_valid_seq_index ???
        SBL::GT::SCG_edge e = add_edge(vces[contigi_i], vces[contigi_j], m_g).first;
        m_g[e].weight = it.value();
      }
    }
  std::cout << boost::format("End compute_graph with %d vertices and %d edges\n") % num_vertices(m_g) % num_edges(m_g);

}


// Clustering
//ii-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=

template <class SpectraldomTraitsClass>
void T_Spectraldom<SpectraldomTraitsClass>::permute_cluster_id(unsigned k, std::vector<std::size_t>& clusters)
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

// cluster name: spectraldom-cluster-{pdbid-chainid|msa}-k.txt
// Clustering: for each valid index, index of the cluster it belongs to
// NB: there is no point in dumping resid not valid
template <class SpectraldomTraitsClass>
void T_Spectraldom<SpectraldomTraitsClass>::dump_clustering(unsigned k, std::vector<std::size_t>& clustering)
{
  assert( clustering.size() == m_dim_nvi ); // each valid index must be in a cluster

  // ENM or DM mode: single pdb file processed
  // if (m_msa == nullptr){
  if (m_spectraldom_mode == Spectraldom_mode::Spectraldom_ENM || m_spectraldom_mode == Spectraldom_mode::Spectraldom_DM){
    std::ostringstream file_name_stream;
    if (m_result_dir.size() != 0){
      file_name_stream << m_result_dir << "/";
    }
    assert(m_pdb_ids.size() == 1);
    file_name_stream << "spectraldom-clustering-" << m_pdb_ids[0] << "-" << m_pcr_vec[0]->get_chain_id() <<  "-k" << k << ".txt";
    std::ofstream out_clusters(file_name_stream.str());

    // NB: maps are sequences indices: add smallest resid  for that sequence
    out_clusters << "#resid cluster_index\n";
    for(unsigned i=0; i<m_dim_nvi; i++)
      out_clusters <<
	m_resseqnum_min[0] + m_msa->valid_alignment_index_to_sequence_index(0, i) << " " << clustering[i] << "\n";
    out_clusters.close();
  }  // ENM or DM
  // MSA
  else {
    for (unsigned chain_i = 0; chain_i < m_msa->get_nb_sequences(); chain_i++){
      std::ostringstream file_name_stream;
      // std::string pdbid_chainid = "%s_%s" % m_pdb_ids[chain_i] % m_pcr_vec[chain_i]->get_chain_id();
      boost::format fm = boost::format("%s/spectraldom-clustering-%s-%s-k%d.txt") % \
	// m_result_dir % m_pdb_ids[chain_i] %  m_msa->get_sequence_description(chain_i) % k;
	m_result_dir % m_pdb_ids[chain_i] %  m_pcr_vec[chain_i]->get_chain_id() % k;
      std::ofstream out_clusters( fm.str() );

      for(unsigned i=0; i<m_dim_nvi; i++)
	out_clusters <<
	  m_resseqnum_min[chain_i] + m_msa->valid_alignment_index_to_sequence_index(chain_i, i) << " " << clustering[i] << "\n";
    }// chain i
  } // MSA
}

template <class SpectraldomTraitsClass>
void T_Spectraldom<SpectraldomTraitsClass>::dump_scores(std::vector<Spectraldom_scores>& scores_vec, std::string fname)
{
  // saves a csv file
  std::ostringstream file_name_stream;
  if (m_result_dir.size() != 0){
    file_name_stream << m_result_dir << "/";
  }
  file_name_stream << fname;

  std::cout << "...Spectraldom: dumping scores " << file_name_stream.str() << "\n";
  std::ofstream out_scores(file_name_stream.str());
  out_scores << "k,distance_stdev,ave_ratio_distances_NN1_NN2,norm_ave_ratio_distances_NN1_NN2,BIC";
  for (auto& scores : scores_vec){
    out_scores << "\n" << scores.get_k() << "," << scores.get_stdev() << "," << scores.get_dist_ratio_d1_d2()<<"," << scores.get_norm_dist_ratio()<<","<<scores.get_BIC();
  }
  out_scores << std::endl;
}

// Main
//ii-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=

template <class SpectraldomTraitsClass>
void T_Spectraldom<SpectraldomTraitsClass>::dump_matrix(Matrix_generic& m, std::string fname){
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


template <class SpectraldomTraitsClass>
void T_Spectraldom<SpectraldomTraitsClass>::dump_matrix(Matrix_sparse& m,std::string fname ){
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
template <class SpectraldomTraitsClass>
void T_Spectraldom<SpectraldomTraitsClass>::doit_all()

  {
    std::cout << "+++ Running spectraldom in mode " << Spectraldom_mode_str[m_spectraldom_mode] << "\n";

    collect_Calphas__valid();

    // Find the dimension of the matrices to compute and
    // compute the max distance between each residues to optimize out the
    // pairs that we will never consider
    switch (m_spectraldom_mode){
    case Spectraldom_mode::Spectraldom_DM:
    case Spectraldom_mode::Spectraldom_ENM:
      compute_Calpha_distance_matrix_ENM();
      break;
    case Spectraldom_mode::Spectraldom_MSA:
      compute_Calpha_distance_matrix_MSA();
      break;
    }

    if (Self::s_verbose)
      dump_matrix(m_Calpha_max_dist_matrix, "max distance");

    // Step 1 : Compute a similarity matrix
    // DM mode: sim. matrix is the contact matrix of the ENM
    if (m_spectraldom_mode == Spectraldom_mode::Spectraldom_DM){
      build_ENM(m_pcr_vec[0]);
      m_elastic_network_model->fill_matrix_DM_weights_from_residue_contacts(m_sim_DM_weight_matrix);
    }
    // ENM or MSA mode: fluctuation matrix computed to obain the similarity matrix
    else {
      // ENM case : Fluctuations are derived from the ENM
      if (m_spectraldom_mode == Spectraldom_mode::Spectraldom_ENM)
        compute_fluctuation_matrix_ENM();
      // Multiple polypeptide case : Fluctuation are derived from multiple structures
      else
        compute_fluctuation_matrix_MSA();

      if (Self::s_verbose)
        dump_matrix(m_fluctuations_vai,"fluctuation.txt");

      // Step 3: similarity matrix computed from fluctuations
      compute_similarity_matrix_from_fluctuations(m_sim_DM_weight_matrix);
    }

    if (Self::s_verbose)
      dump_matrix(m_sim_DM_weight_matrix,"similarity.txt");

    // Step 4: spectral clustering for a given value of k: external
    // compute_graph();
    build_weighted_graph_from_similarities();
    Spectral_clust sc(m_g); // preprocess already called in constructor

    // Step 4b: k_means iterations
    std::vector<Spectraldom_scores> spectraldom_scores_best;
    std::vector<Spectraldom_scores> spectraldom_scores_all;
    std::cout << "...Spectraldom: running  k_means for k = ";
    for (unsigned k = Self::s_min_k; k <= Self::s_max_k; k++){
      std::cout << k << " ";
      std::vector<std::size_t> best_clustering;
      K_means_scores km_scores_best;
      bool best_set = false;
      unsigned repeats_ok = 0;

      // run k_means repeats
      for (unsigned i = 0; i < m_number_k_means_repeats; i++){
        std::vector<std::size_t> clustering;// index of cluster for each data point
        K_means_scores km_scores = sc.run_k_means(k, &clustering);

	// empty clusters => discard clustering
	if (km_scores.get_num_empty_clusters() > 0)
	  continue;

	repeats_ok++;
	spectraldom_scores_all.push_back(get_normalized_spectraldom_score(km_scores, k, clustering.size()));
	if (!best_set){
	  best_set = true;
	  km_scores_best = km_scores;
	  best_clustering = std::move(clustering);
	  //std::cout << "setting at iter " << i << "\n";
	}
	// possibly update if better clustering just obtained
	else{
	  // NB: in Spectraldom_run.py/dump_quality_score_plot():
	  // Better clustering: d2/d1 increases
	  //if (km_scores.get_stdev() < km_scores_best.get_stdev()){
	  // if (km_scores.get_dist_ratio_d1_d2() > km_scores_best.get_dist_ratio_d1_d2()){//old-score-old
	  if (km_scores.get_dist_ratio_d1_d2() < km_scores_best.get_dist_ratio_d1_d2()){//new-score-new
	    km_scores_best = km_scores;
	    best_clustering = std::move(clustering);
	    //std::cout << "updating at iter " << i << "\n";
	  }
	}// end update
      }// end repeats
      if (best_set){
	spectraldom_scores_best.push_back(get_normalized_spectraldom_score(km_scores_best, k, best_clustering.size()));
	// to ease data analysis, we permute the cluster id in such a way that homologous domains
	// are likely to correspond to the same residues
	permute_cluster_id(k, best_clustering);
	assert(best_clustering.size() == m_dim_nvi);
	dump_clustering(k, best_clustering);
	best_clustering.clear(); // size reset to 0
      }// best_set
    } // iteration for k
    std::cout << "\n";

    dump_scores(spectraldom_scores_best,"scores-best.csv");
    dump_scores(spectraldom_scores_all,"scores-repeats.csv");
    std::cout << "---Spectraldom done\n";
    std::cout << "---Spectraldom done\n";
  }
