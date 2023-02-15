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
#include <eigen3/Eigen/Core>
#include <eigen3/Eigen/LU>  // for determinant
#include <eigen3/Eigen/SVD> 
#include <boost/program_options.hpp>

#include <SBL/CSB/Atoms_contacts_finder.hpp>
#include <SBL/CSB/Elastic_network_model.hpp>
#include <SBL/CSB/Spectral_clustering.hpp>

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
  typedef typename Elastic_network_model::Matrix_fluctuations Matrix_fluctuations;
  typedef typename Elastic_network_model::Vector Vector_ENM;
  typedef typename Elastic_network_model::Spring_constants_order_vec Spring_constants_order_vec;

  typedef std::list<unsigned> Domain_type;
  typedef T_Spectral_clustering<SC_graph_type> Spectral_clust;
  
  // todo: define types: either local, or imported from the traits class
  // Eigen types are locally defined
  // from Point_cloud_rigid_registration_3.hpp
  typedef Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic>     Matrix_laplacian;
  typedef Eigen::Matrix<double, Eigen::Dynamic, 1>     Vector;//xfc


  // Private declarations
  Polypeptide_chain_representation& m_pcr; // nb: 
  Matrix_laplacian m_laplacian;
  SC_graph_type m_g;

  // Algo paramsk
  double m_cm_dist_threshold; // Distance threshold used to build the contact map

  // Public interface
  T_Spectrus(Polypeptide_chain_representation& pcr) : m_pcr(pcr), m_cm_dist_threshold(10)  {}
  
  // Route as in Spectrus: 
  // 1. Find contact maps: external
  // 2. Build ENM, from which we get the fluctuation matrix
  // 3. Build similarity matrix passed to spectral clustering
  void compute_laplacian_matrix(const Matrix_fluctuations& mf);

  // 4. Spectral clustering for a given value of k: external
  void compute_graph();



  void compute_eigen_decomposition(); //delete??
  void perform_vector_quantization(); //delete??
  void identify_domains_at_k();

  

  // call the previous functions
  void doit_all(){
    // Step 1
    Atoms_contact_finder contacts_finder(m_pcr, m_cm_dist_threshold);

    // Step 2: build ENM
    // Spring constants
    Spring_constants_order_vec stiffnesses;
    stiffnesses.push_back(std::make_pair(CT_COV, 1000.));
    stiffnesses.push_back(std::make_pair(CT_NCOV, 1.));
    
    Elastic_network_model enm(m_pcr, contacts_finder.get_contacts(), stiffnesses);
    std::cout << "Begin T_Elastic_network_model" << std::endl;
    enm.fill_Hessian_from_contacts();
    std::cout << "End fill_Hessian_from_contacts" << std::endl;
    enm.compute_normal_modes(); // should go into compute_distance_fluctuation_matrix() ?
    std::cout << "End compute_normal_modes" << std::endl;
    enm.compute_atomic_fluctuations();
    std::cout << "End compute_atomic_fluctuations" << std::endl;
    const Matrix_fluctuations& matrix_fluctuations = enm.get_fluctuations_matrix();

    // Step 3: similarity matrix from fluctuations
    compute_laplacian_matrix(matrix_fluctuations);
    std::cout << "End compute_laplacian_matrix" << std::endl;

    // Step 4: spectral clustering
    compute_graph();
    Spectral_clust sc(m_g);
    sc.preprocess();
    sc.k_means(3);
    
  }
};

template <class SpectrusTraitsClass>
void T_Spectrus<SpectrusTraitsClass>::compute_laplacian_matrix(const Matrix_fluctuations& mf) 
{
  // calculate median
  /*
  Vector_ENM mf_flat;
  for (unsigned i = 0; i < mf.rows(); i++) {
    for (unsigned j = 0; j < mf.cols(); j++) {
      mf_flat(i*mf.cols()+j) = mf(i,j);
    }
  }
  */
  Vector_ENM mf_flat = Eigen::Map<const Vector_ENM>(mf.data(), mf.size());
  //Vector mf_flat = mf.reshaped().eval();
  std::sort(mf_flat.begin(), mf_flat.end());
  double mf_median;
  if( mf_flat.size()%2==0 ) {
    mf_median = (mf_flat(int(mf_flat.size()/2)) + mf_flat(int(mf_flat.size()/2-1))) /2.0;
  }
  else {
    mf_median = mf_flat(mf_flat.size()/2);
  }

  // fill laplacian matrix
  //std::cout << "MF_MEDIAN " << mf_median << std::endl;
  m_laplacian = Matrix_laplacian::Zero(mf.rows(), mf.cols());
  for (unsigned i = 0; i < mf.rows(); i++) {
    for (unsigned j = i; j < mf.cols(); j++) {
      m_laplacian(i,j) = exp(-pow(mf(i,j),2)/(2.*pow(mf_median,2)));
      //std::cout << "MF " << i << " " << j << " " << mf(i,j) << std::endl;
      //std::cout << "LAPLACIAN " << i << " " << j << " " << m_laplacian(i,j) << std::endl;
    }
  }

}

template <class SpectrusTraitsClass>
void T_Spectrus<SpectrusTraitsClass>::compute_graph() {
  // WARNING: this builds a CLIQUE due to the form of the similarity matrix!!

  unsigned dim = m_laplacian.rows();

  // add vertices
  std::vector<SCG_vertex>  vces(dim);
  for (unsigned i=0; i<dim; i++) {
    vces[i] = add_vertex(m_g);
  }

  // add edges
  SCG_edge e;
  for (unsigned i=0; i<dim; i++) {
    for (unsigned j=i+1; j<dim; j++) {
      e = add_edge(vces[i], vces[j], m_g).first;
      std::cout << "EDGE " << i << " " << j << " LAPLACIAN " << m_laplacian(i,j) << std::endl;
      m_g[e].weight = m_laplacian(i,j); // the lower the weight, the more important the link!!
    }
  }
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
