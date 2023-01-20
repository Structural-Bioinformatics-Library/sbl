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
#include <SBL/CSB/Atoms_contacts_finder.hpp>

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

 
  // Data members
private:
  Contacts_non_covalent_set& m_non_covalent_contacts;
  Contacts_covalent_set&    m_covalent_contacts;  


  typedef Eigen::Matrix<FT, Eigen::Dynamic, Eigen::Dynamic>     Matrix; // M(i,j) to access entry
  typedef Eigen::Matrix<FT, Eigen::Dynamic, 1>                  Vector;

  // References to the objects used to avoid copying; const since we only read
  const Polypeptide_chain_representation& m_P;
  const Pairwise_contacts_for_polypeptide_chain& m_contacts;

 
  
  // Q: where do we put the spring constants?? How do we initialize them??
  static double k_cov = 1000.;
  static double k_non_cov = 1.;

public:
  // Constructor
  T_Elastic_network_model(const Polypeptide_chain_representation& P, 
                          Contacts_non_covalent_set contact_map_non_covalent,
                          Contacts_covalent_set contact_map_covalent):
    m_P(P), m_contact_map_non_covalent(contact_map_non_covalent),
    m_contact_map_covalent(contact_map_covalent) {}

  void fill_Hessian_from_contacts();
};//end T_Elastic_network_model


template <class PCRep> double T_Elastic_network_model<PCRep>::k_cov = 1000.;
template <class PCRep> double T_Elastic_network_model<PCRep>::k_non_cov = 1000.;


template <class PCRep>
void  T_Elastic_network_model<PCRep>::fill_Hessian_from_contacts()
{
  std::pair<unsigned, unsigned> ij_contact;
  Contacts_covalent_set::iterator 
    itb =  m_contact_map_non_covalent.begin(), ite = m_contact_map_non_covalent.end();

  // decode the pair (i, j) for each pair of contacts
  for(;itb != ite; itb++)
    ij_contact = NtoNN_decoder()(*itb);


  // todo: possibly promote as a data member?
  // collect all Calphas in chain P: repeating this linear time operation is not an issue
  std::vector<Point_xyz_with_atom> C_alphas;
  C_alphas.reserve( P.get_number_of_residues() ); // set the capacity ... not the size !
    
   for(typename Polypeptide_chain_representation::Calpha_iterator it = P.calphas_begin(); it != P.calphas_end(); it++){
    // Coordinates and pointer to the atom
    // Atom at = *it;
    Point_xyz_with_atom p(P.get_x(*it),  P.get_y(*it), P.get_z(*it), &(*it));
    C_alphas.push_back(p);
  }
  assert( C_alphas.capacity() == C_alphas.size() );


  Contact_map_covalent& contacts_cov = PC->get_contact_map_covalent();
  Contact_map_non_covalent& contacts_non_cov = PC->get_contact_map_non_covalent();
  Matrix& H = new Matrix;

  // collect all pairs and fill the matrices Hij and Hii
  std::map<int, std::set<int> >::const_iterator itb = contacts_cov->begin(), ite = contacts_cov->end();
  for( ; itb != ite; itb++){
    unsigned ii = itb->first;
    T_Point_xyz_with_atom calpha_i = C_alphas[ii];
    Atom& atom_i = calpha_i.get_atom();
      
    std::set<int> cc_i = itb->second;
    std::sekt<int>::iterator s_itb = cc_i->begin(), s_ite = cc_i->end();
    for( ; s_itb != s_ite; s_itb++){
	    unsigned jj = *s_itb;
	    T_Point_xyz_with_atom calpha_j = C_alphas[ii];
	    Atom& atom_j = calpha_j.get_atom();

    	// squared distance from the Point_3 of the atoms
	    FT dij2 = CGAL::squared_distance( m_P.get_coordinates(*atom_i), m_P.get_coordinates(*atom_j) );
	    // we have the two Point-3 and the distance: we can fill matrix Hij
	    // nb: the coords can be accessed in 2 ways: from Point_xyz_with_atom, or from the Point_3

      Vector& diff = new Vector;
      diff.reserve(3);
      diff.push_back(atom_i.x - atom_j.x);
      diff.push_back(atom_i.y - atom_j.y);
      diff.push_back(atom_i.z - atom_j.z);

      for (unsigned i=0; i<3; i++) {
        for (unsigned j=i; j<=3; j++) {
          H(ii+i,jj+j) = k_cov*diff[i]*diff[j]/dij2;
          H(jj+j,ii+i) = k_cov*diff[i]*diff[j]/dij2;
        }
      }
    }
  }

  std::map<int, std::set<int> >::const_iterator itb contacts_non_cov->begin(), ite = contacts_non_cov->end();
  for( ; itb != ite; itb++){
    unsigned ii = itb->first;
    T_Point_xyz_with_atom calpha_i = C_alphas[ii];
    Atom& atom_i = calpha_i.get_atom();
      
    std::set<int> cc_i = itb->second;
    std::sekt<int>::iterator s_itb = cc_i->begin(), s_ite = cc_i->end();
    for( ; s_itb != s_ite; s_itb++){
	    unsigned jj = *s_itb;
	    T_Point_xyz_with_atom calpha_j = C_alphas[ii];
	    Atom& atom_j = calpha_j.get_atom();

    	// squared distance from the Point_3 of the atoms
	    FT dij2 = CGAL::squared_distance( m_P.get_coordinates(*atom_i), m_P.get_coordinates(*atom_j) );
	    // we have the two Point-3 and the distance: we can fill matrix Hij
	    // nb: the coords can be accessed in 2 ways: from Point_xyz_with_atom, or from the Point_3

      Vector& diff = new Vector;
      diff.reserve(3);
      diff.push_back(atom_i.x - atom_j.x);
      diff.push_back(atom_i.y - atom_j.y);
      diff.push_back(atom_i.z - atom_j.z);

      for (unsigned i=0; i<3; i++) {
        for (unsigned j=i; j<=3; j++) {
          H(ii+i,jj+j) = k_non_cov*diff[i]*diff[j]/dij2;
          H(jj+j,ii+i) = k_non_cov*diff[i]*diff[j]/dij2;
        }
      }
    }
  }

#endif

