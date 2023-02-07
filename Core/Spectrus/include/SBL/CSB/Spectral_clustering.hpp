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

#ifndef _SBL_SPECTRAL_CLUSTERING_HPP_
#define _SBL_SPECTRAL_CLUSTERING_HPP_

// Implementation of the method by Ng, Jordan et al:
// On Spectral Clustering: Analysis and an algorithm, NeurIPS 2001

// An edge weighted graph for which we can compute vertex degrees, and therefore
// the matrices D and W -- whence L and L_s

// Steps
// 1. compute symmetryc laplacian
// 2. find lowest eigenvalues and associated eigenvectors
// 3. normalise the top k vectors
// 4. clustering: k-means on S^k as a first attempt
// 5. deliver clusters
template <class GraphRep>
class T_Spectral_clustering{
  public:
  
  void cluster(unsigned k);
  // generate similarity matrix
  // sim_matrix[i][j] = exp(-pow(fluct[i][j],2)/(2.*pow(fluct_median,2))) ;

  // compute the sum of each row (degree matrix)
  // diag[i] = sum_j sim_matrix[i][j]


  // check diagonal consistency
  // if(diag[i] <= 0.) ERROR

  // build the SYMMETRIC LAPLACIAN L_sym = I - D^{-1/2} S D^{-1/2}
  // lapl[i][j] = kronecker_delta[i][j] -sim_matrix[i][cj] / sqrt(diag[i]*diag[j]) );
// std::cerr << "done with matrix\n";  

  // estimate best k from the Elbow curve
  unsigned best_k_from_elbow_curve();
  // cluster for all values of k in the range low_k, high_k
  void cluster_for_k_in_range(unsigned low_k, unsigned high_k);
};

#endif
