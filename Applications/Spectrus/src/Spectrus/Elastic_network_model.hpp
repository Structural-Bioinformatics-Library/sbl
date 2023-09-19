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

#ifndef _SBL_ENM_HPP_
#define _SBL_ENM_HPP_
  
// https://doc.cgal.org/latest/Spatial_searching/index.html#title8
//#include <CGAL/Epick_d.h>
//#include <CGAL/point_generators_d.h>
#include <CGAL/Kd_tree.h>
//#include <CGAL/Fuzzy_sphere.h>
//#include <CGAL/Fuzzy_iso_box.h>
#include <CGAL/Search_traits_d.h>
#include <CGAL/Search_traits.h>
#include <CGAL/Fuzzy_sphere.h>
#include <iterator>

#include <eigen3/Eigen/Core>
#include <eigen3/Eigen/SVD> // SVD for least squares problem

// Q: FT is not defined: how to include it?? Why is this not working??
#include<SBL/Models/Conformation_traits_vector.hpp>

#include "Atoms_contacts_finder.hpp"

#include<chrono>
// Map used to store the spring constant associated with each contact type 
// from enum PC_contact_type
//i===============================================================================
//typedef std::pair<PC_contact_type, double> Spring_constant;
//typedef std::vector< std::pair<PC_contact_type, double> > Spring_constants_order_vec;

//i===============================================================================

enum ENM_DM_weights_mode {ENM_weights_max, ENM_weights_sum};

template <class PCRep>
class T_Elastic_network_model{
  public:

  // Recover selected types defined in the Protein_representation
  typedef PCRep Polypeptide_chain_representation;
  //typedef typename Polypeptide_chain_representation::Kernel_with_atom K;
  //typedef typename Polypeptide_chain_representation::Particle_rep Particle_rep; // private type
  typedef typename Polypeptide_chain_representation::Point_3 Point_3;
  typedef typename Polypeptide_chain_representation::Atom Atom;
  typedef typename Polypeptide_chain_representation::Point_3 Residue;
  typedef SBL::CSB::T_Point_xyz_with_atom<Atom> Point_xyz_with_atom; //used to find contacts and reused here
  typedef typename std::list<SBL::CSB::Contact_map> Contact_maps_list;

  typedef typename std::pair<SBL::CSB::PC_contact_type, double> Spring_constant;
  typedef typename std::vector< std::pair<SBL::CSB::PC_contact_type, double> > Spring_constants_order_vec;

public:
  typedef Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic>     Matrix_generic;
  typedef Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic>     Matrix_hessian;
  typedef Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic>     Matrix_fluctuations;

  typedef Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic>     MatrixU;
  typedef Eigen::Matrix<double, Eigen::Dynamic, 1>                  Vector;

  // Sparce matrix
  typedef Eigen::SparseMatrix<double> Matrix_sparse;
  typedef Eigen::Triplet<double> Triplet_matrix_elem;

private:
  ENM_DM_weights_mode m_weights_mode;

  // References to the objects used to avoid copying; const since we only read
  // const Polypeptide_chain_representation& m_PC;
  const Polypeptide_chain_representation& m_PC;//todo: put back ref and check const &
  
  const SBL::CSB::Pairwise_contacts_for_polypeptide_chain& m_contacts;
  const Spring_constants_order_vec m_stiffnesses;
  Matrix_hessian m_H; // Hessian / quadratic form
  //Matrix_fluctuations m_F; // one number for each pair of atomic coordinates
  Vector m_eigenvalues;
  MatrixU m_eigenvectors;

  // settings
  bool m_verbose = false;

public:
  // Constructor
  // Contacts: stores spring constants and DEFINES THE PRIORITY OF THE CONTACT MAPS
  T_Elastic_network_model(const Polypeptide_chain_representation& P, 
			  const SBL::CSB::Pairwise_contacts_for_polypeptide_chain& contacts,
			  const Spring_constants_order_vec& stiffnesses):
    m_weights_mode(ENM_weights_max),
    m_PC(P),
    m_contacts(contacts),
    m_stiffnesses(stiffnesses) {}
  
  void set_diffusion_maps_weights_mode(ENM_DM_weights_mode m){m_weights_mode = m;}
  
  // Two functions to set the diffusion weights stored in the matrix Diff Maps DM_weights
  // void compute_diffusion_weights_matrix_from_contacts(Matrix_generic& DM_weights);
  void compute_diffusion_weights_matrix_from_contacts(Matrix_sparse& DM_weights);

  // Hessian for ENM, as in Bahar 2001
  void fill_Hessian_from_contacts();
  void dump_Hessian();

  // Normal modes and associated fluctuations
  void compute_normal_modes(bool use_BDCSVD_solver = true);
  void compute_atomic_fluctuations(Matrix_fluctuations& F);
  void compute_atomic_fluctuations(Matrix_sparse& F);
  
  void set_verbose(bool verbose){m_verbose = verbose;}
};//end T_Elastic_network_model




template <class PCRep>
void  T_Elastic_network_model<PCRep>::fill_Hessian_from_contacts()
{
  // collect all Calphas in chain P: repeating this linear time operation is not an issue
  std::vector<Point_xyz_with_atom> C_alphas;
  std::map<int, unsigned> Resid_to_serial;
  C_alphas.reserve( m_PC.get_number_of_residues() ); // set the capacity ... not the size !
  unsigned counter = 0;
  for(typename Polypeptide_chain_representation::Calpha_const_iterator it = m_PC.calphas_begin(); it != m_PC.calphas_end(); it++){
    // Coordinates and pointer to the atom
    Point_xyz_with_atom p(m_PC.get_x(*it),  m_PC.get_y(*it), m_PC.get_z(*it), &(*it));
    C_alphas.push_back(p);
    Resid_to_serial.insert({p.get_atom()->residue_sequence_number(), counter});
    counter++;
  }
  assert( C_alphas.capacity() == C_alphas.size() );

  unsigned dim = C_alphas.size() * 3;
  m_H = Matrix_hessian::Zero(dim, dim);
  Vector diff(3);

  std::cout << "fill_Hessian_from_contacts dim hessian " << dim << std::endl;
  
  typename Spring_constants_order_vec::const_iterator v_itb = m_stiffnesses.begin(), v_ite = m_stiffnesses.end();
  for (; v_itb != v_ite; v_itb++) {
    const SBL::CSB::Contact_map& cmap = m_contacts.get_contact_map(v_itb->first);
    double k_spring = v_itb->second;
    std::cout << "fill_Hessian_from_contacts stiffness " << k_spring << std::endl;

    SBL::CSB::Contact_map::Contacts_set::const_iterator itb = cmap.contacts_cbegin(), ite = cmap.contacts_cend();
    for ( ; itb != ite; itb++){
      unsigned kk = *itb;
      std::pair<unsigned, unsigned> ij = SBL::CSB::NtoNN_decoder()(kk);
      // unsigned ii = ij.first -1;
      // unsigned jj = ij.second -1;
      unsigned idi = Resid_to_serial.at(ij.first);
      unsigned idj = Resid_to_serial.at(ij.second);
      // std::cout << "fill_Hessian_from_contacts CONTACT " << idi << " " << idj << std::endl;
      //std::cout << "fill_Hessian_from_contacts HESSIAN " << m_H(idi, idj) << std::endl;
      if (m_H(idi*3, idj*3) == 0. && idi != idj) {
        SBL::CSB::T_Point_xyz_with_atom<Atom> calpha_i = C_alphas[idi];
        SBL::CSB::T_Point_xyz_with_atom<Atom> calpha_j = C_alphas[idj];

        const Atom* atom_i = calpha_i.get_atom();
        const Atom* atom_j = calpha_j.get_atom();
	
        // squared distance from the Point_3 of the atoms
        //std::cout << "fill_Hessian_from_contacts BEFORE SQ DIST " << std::endl;
        double dij2 = CGAL::squared_distance( m_PC.get_coordinates(*atom_i), m_PC.get_coordinates(*atom_j) );
        //std::cout << "fill_Hessian_from_contacts SQ DIST " << dij2 << std::endl;

        diff[0] = atom_i->x() - atom_j->x();
        diff[1] = atom_i->y() - atom_j->y();
        diff[2] = atom_i->z() - atom_j->z();
        //std::cout << "DIFF " << diff[0] << " " << diff[1] << " " << diff[2] << std::endl;

        //std::cout << "fill_Hessian_from_contacts AFTER DIFF " << std::endl;
        //std::cout << atom_i->x() << " " << atom_i->y() << " " << atom_i->z() << " " << atom_j->x() << " " << atom_j->y() << " " << atom_j->z() << std::endl;
        
        for (unsigned i=0; i<3; i++) {
          for (unsigned j=0; j<3; j++) {
            double t = k_spring*diff[i]*diff[j]/dij2;
            m_H(idi*3+i,idj*3+j) -= t;
            m_H(idj*3+i,idi*3+j) -= t;
            m_H(idi*3+i,idi*3+j) += t;
            m_H(idj*3+i,idj*3+j) += t;       
          }
        }

        //for (unsigned i=0; i<3; i++) {
        //  for (unsigned j=0; j<3; j++) {
        //    //std::cout << "HESSIAN FILL CHECK " << idi << " " << idj << " " << i << " " << j << " " << m_H(idi+i,idj+j) << "    " << diff[i] << " " << diff[j] << " " << k_spring*diff[i]*diff[j]/dij2 << std::endl;
        //    //std::cout << "HESSIAN FILL CHECK " << idj << " " << idi << " " << i << " " << j << " " << m_H(idj+j,idi+i) << std::endl;
        // }
        //}
      } //ENDIF
    }
  }
}

template <class PCRep>
void T_Elastic_network_model<PCRep>::dump_Hessian(){
    std::ofstream out_matrix("Hessian.txt");
    for (unsigned i = 0; i< m_H.rows();i++){
      for (unsigned j = 0; j< m_H.cols();j++){
        out_matrix << m_H(i,j) << " ";
      }
      out_matrix << "\n";
    }
}


template <class PCRep>
void  T_Elastic_network_model<PCRep>::compute_normal_modes(bool use_BDCSVD_solver )
{
  // Eigen::SVDBase<Matrix> svd(m_H);
  if (use_BDCSVD_solver ){
    std::cout << "using BDCSVD eigensolver" << std::endl;
    std::chrono::steady_clock::time_point begin = std::chrono::steady_clock::now();
    Eigen::BDCSVD<Matrix_hessian>  svd(m_H, Eigen::ComputeFullU | Eigen::ComputeFullV);
    std::chrono::steady_clock::time_point end = std::chrono::steady_clock::now();
    std::cout << "SVD execution time= " << std::chrono::duration_cast<std::chrono::seconds>(end - begin).count() << "[s]" << std::endl;
    m_eigenvectors = svd.matrixV();
    m_eigenvalues = svd.singularValues();
  }
  else{
    std::cout << "using JacobiSVD eigensolver" << std::endl;
    std::chrono::steady_clock::time_point begin = std::chrono::steady_clock::now();
    Eigen::JacobiSVD<Matrix_hessian>  svd(m_H, Eigen::ComputeFullU | Eigen::ComputeFullV);
    std::chrono::steady_clock::time_point end = std::chrono::steady_clock::now();
    std::cout << "SVD execution time= " << std::chrono::duration_cast<std::chrono::seconds>(end - begin).count() << "[s]" << std::endl;
    m_eigenvectors = svd.matrixV();
    m_eigenvalues = svd.singularValues();
  }
  // unsigned dim = m_H.diagonalSize();

  //MatrixU U = svd.matrixU();
  //MatrixU Ut = svd.matrixV(); // H is square

  if (m_verbose){
    std::cout << "Singular Values : ";
    for (auto lambda : m_eigenvalues ){
      std::cout << lambda << " ";
    }
    std::cout << std::endl;
  }
  // lets check that only the 6 last eigenvalues are equal to 0. Because the eigenvalues are sorted this is achived in only one check
  if (m_eigenvalues[m_eigenvalues.size()-7] == 0.){
    std::cerr << "Hessian matrix has more than 6 null eigenvalues" << std::endl;
    exit(EXIT_FAILURE);
  }
  // Cross-correlation between two modes :
  // < DR_i - DR_j > = kT SUM_k (lambda_k^-1 u_ki * ut_kj)
}



template <class PCRep>
void  T_Elastic_network_model<PCRep>::compute_atomic_fluctuations(Matrix_fluctuations& F)
{
  //m_F = Matrix_fluctuations::Zero(int(m_eigenvectors.rows()/3), int(m_eigenvectors.cols()/3));
  double u_ki, u_kj, fluct;
  for (unsigned i = 0; i < m_eigenvectors.rows()/3; i++) {
    for (unsigned j = i; j < m_eigenvectors.cols()/3; j++) {
      fluct = 0.;
      for (unsigned k = 0; k < m_eigenvalues.size() -6; k++) {//don't take into account the 6 null eigenvalues
        //std::cout << "EIGENVALUE " << k << " " << m_eigenvalues(k) << std::endl;
        //std::cout << "EIGENVECTOR1 " << i << " " << k << " " << m_eigenvectors(i,k) << std::endl;
        //std::cout << "EIGENVECTOR2 " << j << " " << k << " " << m_eigenvectors(j,k) << std::endl;
        for (unsigned h = 0; h < 3; h++) {
          u_ki = m_eigenvectors(3*i+h,k);
          u_kj = m_eigenvectors(3*j+h,k);
          fluct += u_ki*u_ki/(m_eigenvalues(k));
          fluct += u_kj*u_kj/(m_eigenvalues(k)); 
          fluct -= 2.*u_ki*u_kj/(m_eigenvalues(k));
        }
      }
      if (std::isnan(fluct)){
        std::cout << "nan : " << i << "," << j << std::endl;
      }
      // std::cout << "FLUCTUATION "  << i << " " << j << " " << fluct << std::endl;
      F(i,j) = F(j,i) = sqrt(fluct);
    }
  }
}

template <class PCRep>
void  T_Elastic_network_model<PCRep>::compute_atomic_fluctuations(Matrix_sparse& F)
{
  double u_ki, u_kj, fluct;
  for (int k=0; k<F.outerSize(); ++k)
    for (Matrix_sparse::InnerIterator it(F,k); it; ++it){
      fluct = 0.;
      unsigned i = it.row();
      unsigned j = it.col();
      for (unsigned k = 0; k < m_eigenvalues.size() -6; k++) {//don't take into account the 6 null eigenvalues
        //std::cout << "EIGENVALUE " << k << " " << m_eigenvalues(k) << std::endl;
        //std::cout << "EIGENVECTOR1 " << i << " " << k << " " << m_eigenvectors(i,k) << std::endl;
        //std::cout << "EIGENVECTOR2 " << j << " " << k << " " << m_eigenvectors(j,k) << std::endl;
        for (unsigned h = 0; h < 3; h++) {
          u_ki = m_eigenvectors(3*i+h,k);
          u_kj = m_eigenvectors(3*j+h,k);
          fluct += u_ki*u_ki/(m_eigenvalues(k));
          fluct += u_kj*u_kj/(m_eigenvalues(k)); 
          fluct -= 2.*u_ki*u_kj/(m_eigenvalues(k));
          assert(! std::isnan(fluct));

        }
      }
      if (std::isnan(fluct)){
        std::cout << "nan : " << i << "," << j << std::endl;
      }
      // std::cout << "FLUCTUATION "  << i << " " << j << " " << fluct << std::endl;
      it.valueRef() = sqrt(fluct);
    }
}

  // generate similarity matrix
  // sim_matrix[i][j] = exp(-pow(fluct[i][j],2)/(2.*pow(fluct_median,2))) ;

  // compute the sum of each row (degree matrix)
  // diag[i] = sum_j sim_matrix[i][j]


  // check diagonal consistency
  // if(diag[i] <= 0.) ERROR

  // build the SYMMETRIC LAPLACIAN L_sym = I - D^{-1/2} S D^{-1/2}
  // lapl[i][j] = kronecker_delta[i][j] -sim_matrix[i][cj] / sqrt(diag[i]*diag[j]) );
// std::cerr << "done with matrix\n";  

/*
template <class PCRep>
void T_Elastic_network_model<PCRep>::compute_diffusion_weights_matrix_from_contacts(Matrix_generic& DM_weights){

  // collect all Calphas in chain P: repeating this linear time operation is not an issue
  std::vector<Point_xyz_with_atom> C_alphas;
  std::map<int, unsigned> Resid_to_serial;
  C_alphas.reserve( m_PC.get_number_of_residues() ); // set the capacity ... not the size !
  unsigned counter = 0;
  for(typename Polypeptide_chain_representation::Calpha_const_iterator it = m_PC.calphas_begin(); it != m_PC.calphas_end(); it++){
    // Coordinates and pointer to the atom
    Point_xyz_with_atom p(m_PC.get_x(*it),  m_PC.get_y(*it), m_PC.get_z(*it), &(*it));
    C_alphas.push_back(p);
    Resid_to_serial.insert({p.get_atom()->residue_sequence_number(), counter});
    counter++;
  }
  assert( C_alphas.capacity() == C_alphas.size() );
  unsigned dim = C_alphas.size();
  std::cout << "dim " << dim << std::endl;

  typename Spring_constants_order_vec::const_iterator v_itb = m_stiffnesses.begin(), v_ite = m_stiffnesses.end();
  for (; v_itb != v_ite; v_itb++) {
    const SBL::CSB::Contact_map& cmap = m_contacts.get_contact_map(v_itb->first);
    double k_spring = v_itb->second;
    std::cout << "stiffness " << k_spring << std::endl;

    SBL::CSB::Contact_map::Contacts_set::const_iterator itb = cmap.contacts_cbegin(), ite = cmap.contacts_cend();
    for ( ; itb != ite; itb++){
      unsigned kk = *itb;
      std::pair<unsigned, unsigned> ij = SBL::CSB::NtoNN_decoder()(kk);
      // unsigned ii = ij.first -1;
      // unsigned jj = ij.second -1;
      unsigned idi = Resid_to_serial.at(ij.first);
      unsigned idj = Resid_to_serial.at(ij.second);
      // std::cout << "CONTACT " << idi << " " << idj << std::endl;

      // In case of duplicate: use the larger value
      if (idi != idj) {        
        if (k_spring > DM_weights(idi, idj))
          DM_weights(idi, idj) = k_spring;
      }
    }
  }
}
*/

template <class PCRep>
void T_Elastic_network_model<PCRep>::compute_diffusion_weights_matrix_from_contacts(Matrix_sparse& DM_weights){

  // collect all Calphas in chain P: repeating this linear time operation is not an issue
  std::vector<Point_xyz_with_atom> C_alphas;
  std::map<int, unsigned> Resid_to_serial;
  C_alphas.reserve( m_PC.get_number_of_residues() ); // set the capacity ... not the size !
  unsigned counter = 0;
  for(typename Polypeptide_chain_representation::Calpha_const_iterator it = m_PC.calphas_begin(); it != m_PC.calphas_end(); it++){
    // Coordinates and pointer to the atom
    Point_xyz_with_atom p(m_PC.get_x(*it),  m_PC.get_y(*it), m_PC.get_z(*it), &(*it));
    C_alphas.push_back(p);
    Resid_to_serial.insert({p.get_atom()->residue_sequence_number(), counter});
    counter++;
  }
  assert( C_alphas.capacity() == C_alphas.size() );

  unsigned dim = C_alphas.size();

  std::cout << "dim " << dim << std::endl;


  std::vector<Triplet_matrix_elem> sparse_matrix_triplets;
  sparse_matrix_triplets.reserve(dim*(dim-1)/2); // at most m_dim^2 values

  typename Spring_constants_order_vec::const_iterator v_itb = m_stiffnesses.begin(), v_ite = m_stiffnesses.end();
  for (; v_itb != v_ite; v_itb++) {
    const SBL::CSB::Contact_map& cmap = m_contacts.get_contact_map(v_itb->first);
    double k_spring = v_itb->second;
    std::cout << "stiffness " << k_spring << std::endl;

    SBL::CSB::Contact_map::Contacts_set::const_iterator itb = cmap.contacts_cbegin(), ite = cmap.contacts_cend();
    for ( ; itb != ite; itb++){
      unsigned kk = *itb;
      std::pair<unsigned, unsigned> ij = SBL::CSB::NtoNN_decoder()(kk);
      // unsigned ii = ij.first -1;
      // unsigned jj = ij.second -1;
      unsigned idi = Resid_to_serial.at(ij.first);
      unsigned idj = Resid_to_serial.at(ij.second);
      // std::cout << "CONTACT " << idi << " " << idj << std::endl;

      // if (DM_weights(idi, idj) == 0. && idi != idj) { // what is the purpose of this line ?
      SBL::CSB::T_Point_xyz_with_atom<Atom> calpha_i = C_alphas[idi];
      SBL::CSB::T_Point_xyz_with_atom<Atom> calpha_j = C_alphas[idj];
      const Atom* atom_i = calpha_i.get_atom();
      const Atom* atom_j = calpha_j.get_atom();
      
      // double distance = CGAL::squared_distance( m_PC.get_coordinates(*atom_i), m_PC.get_coordinates(*atom_j) );
      sparse_matrix_triplets.push_back(Triplet_matrix_elem(idi,idj,k_spring));
    }

    DM_weights = Matrix_sparse(dim,dim);
    // Fill from triplets.
    // https://eigen.tuxfamily.org/dox/classEigen_1_1SparseMatrix.html#a8f09e3597f37aa8861599260af6a53e0
    // NB: value used is value = duplicate_functor(OldValue, NewValue)

    // Use a functor returning the max
    if (m_weights_mode == ENM_weights_max)
      DM_weights.setFromTriplets(sparse_matrix_triplets.begin(),sparse_matrix_triplets.end(),
				 [] (const double &a,const double &b) { return b>a ? b : a; });
    // Use a functor returning the sum
    else if (m_weights_mode == ENM_weights_max)
      DM_weights.setFromTriplets(sparse_matrix_triplets.begin(),sparse_matrix_triplets.end(),
				 [] (const double &a,const double &b) { return a+b; });
  }
}

#endif
