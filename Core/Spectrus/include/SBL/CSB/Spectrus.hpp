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
#include <eigen3/Eigen/Core>
#include <eigen3/Eigen/LU>  // for determinant
#include <eigen3/Eigen/SVD> 

#include <SBL/CSB/Atoms_contacts_finder.hpp>
#include <SBL/CSB/Elastic_network_model.hpp>

template <class SpectrusTraitsClass>
class T_Spectrus{
  // Types
public:
  typedef typename SpectrusTraitsClass::AA_Polypeptide_chain_representation Polypeptide_chain_representation;
  
  // xfc: see file Polypeptide_chain_representation.hpp
  typedef typename Polypeptide_chain_representation::Kernel_with_atom K;
  typedef typename Polypeptide_chain_representation::Point_3 Point_3;
  typedef typename Polypeptide_chain_representation::Point_3 Atom;
  typedef typename Polypeptide_chain_representation::Point_3 Residue;
  
  // For contact map construction
  typedef T_Atoms_contacts_finder<Polypeptide_chain_representation> Atoms_contact_finder;
  typedef T_Elastic_network_model<Polypeptide_chain_representation> Elastic_network_model;
  
  typedef std::list<unsigned> Domain_type;
  
  // Types for contact map
  // Vector on S_d from CGAL, and Kmedoid from sbl??? adapted from Kmeans in Clustering_engines
  // Nearest_neighbors_graph_builder or directly using the neighbors in the delaunay triangulation or CGAL
  // choose a kernel ... so that its point_type is compatible with the (x,yz) 
  // build the tree to find neighbors

  
  // todo: define types: either local, or imported from the traits class
  // Eigen types are locally defined
  // from Point_cloud_rigid_registration_3.hpp
  typedef Eigen::Matrix<SpectrusTraitsClass, Eigen::Dynamic, Eigen::Dynamic>     Matrix;
  typedef Eigen::Matrix<SpectrusTraitsClass, Eigen::Dynamic, 1>     Vector;//xfc


  
  // Normal modes?



  // Private declarations
  Polypeptide_chain_representation& m_pcr; // nb: 

  // Algo paramsk
  double m_cm_dist_threshold; // Distance threshold used to build the contact map

  // Public interface
  T_Spectrus(Polypeptide_chain_representation& pcr) : m_pcr(pcr), m_cm_dist_threshold(10)  {}
  
  void compute_distance_fluctuation_matrix(); // which normal modes?
  void compute_laplacian_matrix();
  void compute_eigen_decomposition(); // why krylov-shur???
  void perform_vector_quantization(); // with k-medoid or k-means???
  void identify_domains();

  // call the previous functions
  void doit_all(){
    // contains the sets with contacts
    Atoms_contact_finder contacts_finder(m_pcr, m_cm_dist_threshold);

    // 
    Spring_constants_order_vec stiffnesses;
    stiffnesses.push_back(std::make_pair(CT_COV, 1000.));
    stiffnesses.push_back(std::make_pair(CT_NCOV, 1.));
    
    // pass the set of contacts to the ENM
    Elastic_network_model enm(m_pcr, contacts_finder.get_contacts(), stiffnesses);
    enm.fill_Hessian_from_contacts();
    enm.compute_normal_modes(); // should go into compute_distance_fluctuation_matrix() ?
    m_F = enm.compute_distance_fluctuation_matrix(); // should contain compute_normal_modes() ?

    compute_laplacian_matrix();


    
  }
};

template <class SpectrusTraitsClass>
void T_Spectrus<SpectrusTraitsClass> ::compute_laplacian_matrix() 
{
  // generate similarity matrix
  // sim_matrix[i][j] = exp(-pow(fluct[i][j],2)/(2.*pow(fluct_median,2))) ;

  // compute the sum of each row (degree matrix)
  // diag[i] = sum_j sim_matrix[i][j]


  // check diagonal consistency
  // if(diag[i] <= 0.) ERROR

  // build the SYMMETRIC LAPLACIAN L_sym = I - D^{-1/2} S D^{-1/2}
  // lapl[i][j] = kronecker_delta[i][j] -sim_matrix[i][cj] / sqrt(diag[i]*diag[j]) );

std::cerr << "done with matrix\n";
}

template <class SpectrusTraitsClass>
void T_Spectrus<SpectrusTraitsClass> ::compute_eigen_decomposition() {
  // Krylov-Schur beacuse it's a fast way to only compute the matrix of the first k eigenvectors


  /*
  // spectral analysis of the Laplacian of the similarity matrix.
  std::vector< std::vector<double> > eigvecs;
  std::vector<double> eigvals;
  int n_requested_eigv = max_dom + 2;
  if (n_requested_eigv > n_atoms) n_requested_eigv = n_atoms;
  int n_converged_eigv = krylov_shur(laplacian_matrix, n_requested_eigv, eigvecs, eigvals);

  if (n_converged_eigv < n_requested_eigv) {
    cerr << "# ERROR: diagonalization routine was not able "
            "to converge all the requested eigenvalues" << endl;
    return 1;
  }

  // check: print the Laplacian eigenspace
  system("mkdir results/eigenspace");
  for(int l=0; l<max_dom; ++l){
    char stringa[100];
    sprintf(stringa, "results/eigenspace/eigenvector_%d.dat", l);
    fp = fopen(stringa, "w");
    for(int j=0; j<n_atoms; ++j)
      fprintf(fp,"%d %le \n", j, eigvecs[l][j]);
    fclose(fp);
  }
  fp = fopen("results/eigenspace/eigenvalues.dat", "w");
  for(int l=0; l<n_atoms; ++l) fprintf(fp,"%d %le \n", l, eigvals[l]);
  fclose(fp);

  // check the number of null eigenvalues
  int nNullEigval = 0;
  while (eigvals[nNullEigval] < 1e-15) ++nNullEigval;

  // if nNullEigval>1, the graph is disconnected and spectral clustering
  // is not well defined anymore (how to deal with degenerate eigenvectors?).
  // In that case, just output the clusterization into the disconnected parts.
  if( nNullEigval > 1 ) {
    fprintf(stderr,"# WARNING: %d disconnected parts have been found:\n", nNullEigval);
    fprintf(stderr,"           The subdivision into these disconnected parts will be returned instead. \n");
    fprintf(stderr,"           You can try again the domain decomposition by retaining only one single part. \n");
    min_dom = nNullEigval;
    max_dom = min_dom;
  }
  */

}

template <class SpectrusTraitsClass>
void T_Spectrus<SpectrusTraitsClass> ::perform_vector_quantization() {
  /*
  for(int q=min_dom; q<=max_dom; ++q) {

    // normalization of the points on the unitary Q-dimensional sphere
    int n_zero_norm = 0;
    for(int i=0; i<n_atoms; ++i) {
      double norm = 0.;

      // CARE: now for eigenvectors the first index is the eigenvector
      // ordinal number, the second is the atom number
      for(int j = 0; j < q; ++j) {
        norm += pow(eigvecs[j][i],2);
      }
      norm = sqrt(norm);
      if(norm == 0.) {
        ++n_zero_norm;
        continue;
      }
      for(int j = 0; j < q; ++j) {
        points_on_qsphere[i][j] = eigvecs[j][i]/norm;
      }
    }

    // if we have zero norm points throws a warning and jump to next Q
    if(n_zero_norm) {
      fprintf(stderr, "# WARNING: Some eigenvectors of the kernel space are missing! \n");
      fprintf(stderr, "# WARNING: K-medoids for Q = %d will be skipped. \n",q);
      fprintf(stderr, "# WARNING: (number of atoms with all components equal to zero = %d.) \n", n_zero_norm);
      continue;
    }


    // print the coordinates of the points on the Q-hypersphere
    fp = fopen("k_medoids_coordinates.dat","w");
    for(int i = 0; i < n_atoms; ++i) {
      for(int j = 0; j < q; ++j) {
        fprintf(fp,"%le ",points_on_qsphere[i][j]);
      }
      fprintf(fp,"\n");
    }
    fclose(fp);

    // find atoms with the same sequence of signs in the eigvectors
    find_sign_groups(n_atoms, q, points_on_qsphere, groups);

    time_t now = time(0);
    tm* localtm = localtime(&now);
    cout << "  kmedoids started on: " << asctime(localtm) << endl;
    k_medoids(n_atoms, q, q, 1, q, kmed_iter);
    now = time(0);
    localtm = localtime(&now);
    cout << "  kmedoids finished  on: " << asctime(localtm) << endl << endl;
  */

}

#endif
