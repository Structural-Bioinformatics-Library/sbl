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

// TESTED WITH: ./sbl-spectrus.exe --pdb-file ~/Downloads/1vbw.pdb  -p 4

#ifndef _SBL_SPECTRUS_HPP_
#define _SBL_SPECTRUS_HPP_

#include <iostream>
#include <sstream>
#include <cmath>

#include <eigen3/Eigen/Core>
#include <eigen3/Eigen/LU> // for determinant
#include <eigen3/Eigen/SVD>
#include <boost/program_options.hpp>

#include <boost/random.hpp>
#include <boost/random/normal_distribution.hpp>

#include <SBL/CSB/Atoms_contacts_finder.hpp>
#include <SBL/CSB/Elastic_network_model.hpp>
#include <SBL/CSB/Cluster_engine_spectral_clustering.hpp>
#include <SBL/CSB/Spectral_prefactors.hpp>



enum Spectrus_mode {Spectrus_MSA, Spectrus_ENM_hessian, Spectrus_ENM_fluctuations};

template <class SpectrusTraitsClass>
class T_Spectrus
{
  // Types
  public:
  typedef T_Spectrus<SpectrusTraitsClass> Self;
  typedef typename SpectrusTraitsClass::AA_Polypeptide_chain_representation Polypeptide_chain_representation;
  typedef typename SpectrusTraitsClass::Multiple_sequence_alignment Multiple_sequence_alignment;

  // xfc: see file Polypeptide_chain_representation.hpp
  typedef typename Polypeptide_chain_representation::Kernel_with_atom K;
  typedef typename Polypeptide_chain_representation::Point_3 Point_3;
  typedef typename Polypeptide_chain_representation::Atom Atom;
  typedef typename Polypeptide_chain_representation::Residue Residue;
  typedef SBL::CSB::T_Point_xyz_with_atom<Atom> Point_xyz_with_atom;

  // For contact map construction
  typedef SBL::CSB::T_Atoms_contacts_finder<Polypeptide_chain_representation> Atoms_contact_finder;
  typedef T_Elastic_network_model<Polypeptide_chain_representation> Elastic_network_model;
  typedef typename Elastic_network_model::Matrix_fluctuations Matrix_fluctuations;
  typedef typename Elastic_network_model::Vector Vector_ENM;
  typedef typename Elastic_network_model::Spring_constants_order_vec Spring_constants_order_vec;

  typedef std::list<unsigned> Domain_type;
  typedef T_Spectral_clustering<SC_graph_type> Spectral_clust;
  typedef Spectral_clust::K_means_scores Scores;

  // todo: define types: either local, or imported from the traits class
  // Eigen types are locally defined
  // from Point_cloud_rigid_registration_3.hpp
  typedef Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic> Matrix_generic;
  typedef Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic> Matrix_similarity;
  typedef Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic> Matrix_sample;
  typedef Eigen::Matrix<double, Eigen::Dynamic, 1> Vector; // xfc
  typedef Eigen::Matrix<unsigned, Eigen::Dynamic, Eigen::Dynamic> Matrix_int;

  private:
  // parameters
  // TODO : getters and setters for the parameters

  // where to put the output files
  std::string m_result_dir = "";

  // number of time to run k_means for each k to find the best clustering
  unsigned m_number_replication_k_means = 10;

  // Distance threshold used to build the contact map
  double m_cm_dist_threshold = 7.5;

  // max k to perform k-means
  unsigned m_max_k = 20;

  // all pairs of residues that have a max distance higher than m_distance_threshold
  // have a similarity set to 0
  unsigned m_distance_threshold = 100;

  // todo remove Hessian_ENM
  // bool Hessian_ENM; // False by default since we use the Hessian from Normal modes
  Spectrus_mode  m_mode;

  // Private declarations
  // std::vector<Polypeptide_chain_representation &> &m_pcr_vec; // nb:
  // Multiple_sequence_alignment &m_msa;

  Multiple_sequence_alignment* m_msa = nullptr;
  std::vector<Polypeptide_chain_representation*>& m_pcr_vec;

  std::vector<std::pair<unsigned,unsigned>> m_residues_never_coexist;

  // These object are only valid if mode = ENM
  Atoms_contact_finder* m_contacts_finder = nullptr;
  Elastic_network_model* m_elastic_network_model = nullptr;

  Matrix_fluctuations m_fluctuation;
  Matrix_similarity m_similarity;
  Matrix_generic m_max_distance_matrix;
  SC_graph_type m_g;


  public :

  // Public interface: no ENM here
  T_Spectrus(std::vector<Polypeptide_chain_representation*>& pcr_vec, Multiple_sequence_alignment* msa,std::string result_dir) : 
    m_result_dir(result_dir),
    m_mode(Spectrus_mode::Spectrus_MSA),
    m_msa(msa),
    m_pcr_vec(pcr_vec)
  {
    if (!input_is_valid()) exit(0);
  }

  T_Spectrus(std::vector<Polypeptide_chain_representation*>& pcr_vec, Spectrus_mode amode,std::string result_dir) : 
    m_result_dir(result_dir),
    m_mode(amode),
    m_msa(NULL),
    m_pcr_vec(pcr_vec)
  {
    if (!input_is_valid()) exit(0);
  }

  T_Spectrus(Polypeptide_chain_representation* pcr, Spectrus_mode amode,std::string result_dir) : 
    m_result_dir(result_dir),
    m_msa(NULL),
    m_mode(amode)
  {
    m_pcr_vec.push_back(pcr);
  }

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
  
  bool input_is_valid() const;
  void build_ENM(Polypeptide_chain_representation*);
  void compute_fluctuation_matrix_ENM(Matrix_fluctuations&,Matrix_generic&);
  void compute_fluctuation_matrix_no_ENM(Matrix_fluctuations&);

  void save_scores(std::vector<Scores>&);
  void save_clusters(unsigned, std::vector<std::size_t>&);

  void dump_matrix(Matrix_generic, std::string );

  void compute_similarity_matrix(const Matrix_fluctuations &mf);

  void compute_graph(const Matrix_generic &m_matrix);

  void set_distance_threshold(unsigned distance_threshold){m_distance_threshold = distance_threshold;}

  // todo change into workflow
  // call the previous functions
  void doit_all()
  {
    // Step 1 : Compute a similarity matrix
    if (m_mode == Spectrus_mode::Spectrus_ENM_hessian)//Spectrus_mode {Spectrus_MSA, Spectrus_ENM_hessian, Spectrus_ENM_fluctuations
    {
      build_ENM(m_pcr_vec[0]);
      unsigned dim = m_pcr_vec[0]->get_number_of_residues();
      m_similarity = Matrix_generic::Zero(dim, dim);
      m_max_distance_matrix = Matrix_generic::Zero(dim, dim);
      // in the Hessian ENM case, we take the contact matrix as the similarity
      // matrix that is given to spectral clustering
      m_elastic_network_model->compute_contact_matrix(m_similarity);
      m_elastic_network_model->compute_distance_matrix(m_max_distance_matrix);

    }
    else {
      // When Hessian_ENM is false we compute a fluctuation matrix
      // todo call function compute_atomic_fluctuations(Matrix_fluctuations& F)

      if (m_mode == Spectrus_mode::Spectrus_ENM_fluctuations)
      {
        unsigned dim = m_pcr_vec[0]->get_number_of_residues();
        m_fluctuation = Matrix_fluctuations::Zero(dim,dim);
        m_max_distance_matrix = Matrix_generic::Zero(dim, dim);
        // ENM case : Fluctuations are derived from the ENM
        compute_fluctuation_matrix_ENM(m_fluctuation,m_max_distance_matrix);
      }
      else
      {
        unsigned dim = m_msa->get_valid_alignment_length();
        m_fluctuation = Matrix_fluctuations::Zero(dim,dim);
        // Multiple polypeptide case : Fluctuation are derived from multiple structures
        compute_fluctuation_matrix_no_ENM(m_fluctuation);
      }
      // Step 3: similarity matrix from fluctuations
      compute_similarity_matrix(m_fluctuation);
      std::cout << "End compute_similarity_matrix" << std::endl;
    }
    dump_matrix(m_fluctuation,"fluctuation.txt");

    dump_matrix(m_similarity,"similarity.txt");

    // Step 4: spectral clustering for a given value of k: external
    compute_graph(m_similarity);

    std::cout << "End compute_graph" << std::endl;
    Spectral_clust sc(m_g);
    //sc.preprocess(); preprocess already called in constructor

    std::vector<Scores> scores_vec;
    
    std::cout << "Performing k_means" << std::endl;
    for (unsigned k = 2; k <= m_max_k; k++){
      std::cout << "k = " << k << std::endl;
      std::vector<std::size_t> best_clusters;
      Scores best_score = sc.k_means(k, &best_clusters);

      for (unsigned i = 0; i< m_number_replication_k_means-1; i++){
        std::vector<std::size_t> clusters;
        Scores scores = sc.k_means(k, &clusters);
        if (scores.get_dist_ratio() > best_score.get_dist_ratio()){
          best_score = scores;
          best_clusters = std::move(clusters);
        }
      }
      
      scores_vec.push_back(best_score);
      save_clusters(k,best_clusters);
      best_clusters.clear();
    }
    save_scores(scores_vec);
  }
};

template <class SpectrusTraitsClass>
void T_Spectrus<SpectrusTraitsClass>::dump_matrix(Matrix_generic m,std::string fname ){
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
void T_Spectrus<SpectrusTraitsClass>::save_clusters(unsigned k, std::vector<std::size_t>& clusters)
{
  if (m_msa == nullptr){

    std::ostringstream file_name_stream;
    if (m_result_dir.size() != 0){
      file_name_stream << m_result_dir << "/";
    }
    file_name_stream << "cluster_" << k << ".txt";
    std::ofstream out_clusters(file_name_stream.str());
    bool first_line = true;
    for (std::size_t clust : clusters){
      if (first_line) {
        first_line = false;
      }
      else {
        out_clusters << "\n";
      }
      out_clusters << clust;
    }

  }
  else {
    for (unsigned chaini = 0; chaini < m_msa->get_nb_sequences(); chaini++){
      std::ostringstream file_name_stream;
      if (m_result_dir.size() != 0){
        file_name_stream << m_result_dir << "/";
      }
      file_name_stream << "cluster_" << k << "_" << m_msa->get_sequence_name(chaini) << ".txt";
      std::ofstream out_clusters(file_name_stream.str());

      bool first_line = true;
      for (unsigned i=0 ; i < m_msa->get_sequence_length(chaini) ; i++){
        if (first_line) {
          first_line = false;
        }
        else {
          out_clusters << "\n";
        }
        if (m_msa->is_position_valid(m_msa->sequence_index_to_alignment_index(chaini,i))){
          out_clusters << clusters[m_msa->sequence_index_to_valid_alignment_index(chaini,i)];
        }
        else {
          out_clusters << "-";
        }
        
      }
    }
  }
}

template <class SpectrusTraitsClass>
void T_Spectrus<SpectrusTraitsClass>::save_scores(std::vector<T_Spectrus<SpectrusTraitsClass>::Scores>& scores_vec)
{
  std::ostringstream file_name_stream;
  if (m_result_dir.size() != 0){
    file_name_stream << m_result_dir << "/";
  }
  file_name_stream << "scores.csv";

  std::ofstream out_scores(file_name_stream.str());
  out_scores << "k,distance_stdev,ave_ratio_distances_NN1_NN2";
  for (T_Spectrus<SpectrusTraitsClass>::Scores scores : scores_vec){
    out_scores << "\n" << scores.get_k() << "," << scores.get_stdev() << "," << scores.get_dist_ratio();
  }
  out_scores << std::endl;
}

// 1 chain
template <class SpectrusTraitsClass>
void T_Spectrus<SpectrusTraitsClass>::compute_fluctuation_matrix_ENM(Matrix_fluctuations& fluctuation,Matrix_generic& distance)
{
  // Route as in Spectrus:
  // 1. Find contact maps: external
  // 2. Build ENM, from which we get the fluctuation matrix
  // 3. Build similarity matrix passed to spectral clustering

  build_ENM(m_pcr_vec[0]);

  std::cout << "Begin T_Elastic_network_model" << std::endl;
  m_elastic_network_model->fill_Hessian_from_contacts();
  std::cout << "End fill_Hessian_from_contacts" << std::endl;

  m_elastic_network_model->compute_normal_modes(); // should go into compute_distance_fluctuation_matrix() ?
  std::cout << "End compute_normal_modes" << std::endl;
  m_elastic_network_model->compute_atomic_fluctuations(fluctuation);
  std::cout << "End compute_atomic_fluctuations" << std::endl;

  m_elastic_network_model->compute_distance_matrix(distance);
}

template <class SpectrusTraitsClass>
bool T_Spectrus<SpectrusTraitsClass>::input_is_valid() const
{
  if (
    m_mode == Spectrus_mode::Spectrus_MSA && 
    m_pcr_vec.size() != m_msa->get_nb_sequences()){
    std::cerr << "number of polypeptide structure is not equal to number of sequence in multiple sequence alignment" << std::endl;
    return false;
  }
  return true;
}

// Compute a matrix of similarity from a matrix of dissimilarity
// by passing each value into a decreasing function
template <class SpectrusTraitsClass>
void T_Spectrus<SpectrusTraitsClass>::compute_similarity_matrix(const Matrix_fluctuations &mf)
{
  // calculate median and mean over all pairs of residues that are closer than m_distance_threshold
  std::vector<double> mf_flat;
  double sum = 0;
  unsigned number_pair_close_residues = 0;
  for (unsigned i = 0; i < mf.rows(); i++) {
    for (unsigned j = i+1; j < mf.cols(); j++) {
      if (m_max_distance_matrix(i,j) <= m_distance_threshold){
        mf_flat.push_back(mf(i,j));
        sum += mf(i,j);
        number_pair_close_residues++;
      }
    }
  }
  double mean = sum/number_pair_close_residues;

  std::cout << "mean : "<<mean << std::endl;
  //Vector_ENM mf_flat = Eigen::Map<const Vector_ENM>(mf.data(), mf.size());
  // Vector mf_flat = mf.reshaped().eval();
  std::sort(mf_flat.begin(), mf_flat.end());
  double mf_median;
  if (mf_flat.size() % 2 == 0)
  {
    mf_median = (mf_flat[unsigned(mf_flat.size() / 2)] + mf_flat[unsigned(mf_flat.size() / 2 - 1)]) / 2.0;
  }
  else
  {
    mf_median = mf_flat[unsigned(mf_flat.size() / 2)];
  }

  // fill laplacian matrix
  // std::cout << "MF_MEDIAN " << mf_median << std::endl;
  m_similarity = Matrix_similarity::Zero(mf.rows(), mf.cols());
  for (unsigned i = 0; i < mf.rows(); i++)
  {
    for (unsigned j = i; j < mf.cols(); j++)
    {
      if (m_max_distance_matrix(i,j) > m_distance_threshold){
        m_similarity(i, j) = 0.;
      }
      else {
        m_similarity(i, j) = exp(-pow(mf(i, j), 2) / (2. * pow(mean, 2)));
      }

      if (std::isnan(m_similarity(i, j))){
        std::cerr << "nan : "<<i<<" "<<j<<std::endl;
      }
      assert( ! std::isnan(m_similarity(i, j)));
      // std::cout << "MF " << i << " " << j << " " << mf(i,j) << std::endl;
      // std::cout << "LAPLACIAN " << i << " " << j << " " << m_similarity(i,j) << std::endl;
    }
  }
}

template <class SpectrusTraitsClass>
void T_Spectrus<SpectrusTraitsClass>::build_ENM(Polypeptide_chain_representation* chain){
  // Step 1
  m_contacts_finder = new Atoms_contact_finder(*chain, m_cm_dist_threshold);
  // Step 2: build ENM
  // Spring constants
  Spring_constants_order_vec stiffnesses;
  stiffnesses.push_back(std::make_pair(SBL::CSB::CT_COV, 0)); // 2.
  stiffnesses.push_back(std::make_pair(SBL::CSB::CT_NCOV, 1.));

  // return
  m_elastic_network_model = new Elastic_network_model(*chain, m_contacts_finder->get_contacts(), stiffnesses);
}
  

template <class SpectrusTraitsClass>
void T_Spectrus<SpectrusTraitsClass>::compute_graph(const Matrix_generic &m_matrix)
{
  // WARNING: this builds a CLIQUE due to the form of the similarity matrix!!

  unsigned dim = m_matrix.rows();

  // add vertices
  std::vector<SCG_vertex> vces(dim);
  for (unsigned i = 0; i < dim; i++)
  {
    vces[i] = add_vertex(m_g);
  }

  // add edges
  SCG_edge e;
  for (unsigned i = 0; i < dim; i++)
  {
    for (unsigned j = i + 1; j < dim; j++)
    {
      e = add_edge(vces[i], vces[j], m_g).first;
      //std::cout << "EDGE " << i << " " << j << " MATRIX " << m_matrix(i, j) << std::endl;
      m_g[e].weight = m_matrix(i, j); // the lower the weight, the more important the link!!
    }
  }
}

// Compute the standard deviation of the distance of each pair of residues over
// all structures given
template <class SpectrusTraitsClass>
void T_Spectrus<SpectrusTraitsClass>::compute_fluctuation_matrix_no_ENM(Matrix_fluctuations& matrix_fluctuations)
{
  unsigned dim = m_msa->get_valid_alignment_length();
  m_max_distance_matrix = Matrix_generic::Zero(dim,dim);
  Matrix_generic sum = Matrix_generic::Zero(dim, dim);
  Matrix_generic sum_squared = Matrix_generic::Zero(dim, dim);
  Matrix_int nb_observation = Matrix_int::Zero(dim, dim);

  for (unsigned chain_index = 0; chain_index<m_msa->get_nb_sequences();++chain_index)
  {
    Polypeptide_chain_representation *pcr = m_pcr_vec[chain_index];

    std::vector<Point_xyz_with_atom> C_alphas;
    std::map<int, unsigned> Resid_to_serial;
    
    C_alphas.reserve(pcr->get_number_of_residues()); // set the capacity ... not the size !
    unsigned counter = 0;
    for (typename Polypeptide_chain_representation::Calpha_const_iterator it = pcr->calphas_begin(); it != pcr->calphas_end(); it++)
    {
      // Coordinates and pointer to the atom
      Point_xyz_with_atom p(pcr->get_x(*it), pcr->get_y(*it), pcr->get_z(*it), &(*it));
      C_alphas.push_back(p);
      Resid_to_serial.insert(std::pair<int,unsigned>(p.get_atom()->residue_sequence_number(), counter));
      counter++;
    }

    assert(C_alphas.capacity() == C_alphas.size());
    if (C_alphas.size() != m_msa->get_sequence_length(chain_index)){
      std::cerr << "Sequence given "<<chain_index<<" : "<< m_msa->get_sequence_name(chain_index)<<" different than the sequence in pdb";
    }
    assert(C_alphas.size() == m_msa->get_sequence_length(chain_index));

    for (unsigned i = 0; i < dim; ++i)
      for (unsigned j = i; j < dim; ++j)
        if (
          m_msa->unit_exist(chain_index,m_msa->sequence_index_to_alignment_index(chain_index,m_msa->valid_alignment_index_to_sequence_index(chain_index,i))) && 
          m_msa->unit_exist(chain_index, m_msa->sequence_index_to_alignment_index(chain_index,m_msa->valid_alignment_index_to_sequence_index(chain_index,j))))
        {
          const Atom *atom_i = C_alphas[m_msa->valid_alignment_index_to_sequence_index(chain_index,i)].get_atom();
          const Atom *atom_j = C_alphas[m_msa->valid_alignment_index_to_sequence_index(chain_index,j)].get_atom();

          double distance = CGAL::squared_distance(pcr->get_coordinates(*atom_i), pcr->get_coordinates(*atom_j));
	  assert( ! std::isnan(distance) );
	  
          nb_observation(i, j)++;
          sum(i, j) += distance;
          sum_squared(i, j) += distance * distance;
          if (distance > m_max_distance_matrix(i,j)){
            m_max_distance_matrix(i,j) = distance;
          }
        }
        else {
          std::cerr << "stop" << std::endl;
        }
  }
  for (unsigned i = 0; i < dim; ++i)
    for (unsigned j = i; j < dim; ++j)
    {
      
      double fluctuation = std::sqrt(sum_squared(i, j) / nb_observation(i, j) - (sum(i, j) * sum(i, j)) / (nb_observation(i, j) * nb_observation(i, j)));
      
      if (nb_observation(i,j) == 0){
        m_residues_never_coexist.push_back(std::make_pair(i,j));
        std::cerr << "residues "<<i<<" and "<<j<<" are never in the same chains. Unable to compute their distance fluctuations\n";
        std::cerr << "they correspond to residues " << m_msa->valid_alignment_index_to_sequence_index(0,i) << " and " 
        << m_msa->valid_alignment_index_to_sequence_index(0,j) << " in chain " << m_msa->get_sequence_name(0) << "\n" << std::endl;
      }
      //assert( ! std::isnan(fluctuation) );
      
      matrix_fluctuations(i, j) = fluctuation;
      matrix_fluctuations(j, i) = fluctuation;
    }
}

#endif
