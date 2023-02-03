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
    enm.compute_normal_modes();

    
  }
};

template <class SpectrusTraitsClass>
void T_Spectrus<SpectrusTraitsClass> ::compute_laplacian_matrix() 
{
std::cerr << "done with matrix\n";
}


#endif
