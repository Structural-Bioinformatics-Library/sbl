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


// Types
  private:
  // Define a custom Point type for the Kd_tree
  struct Point_xyz_with_atom{
    double vec[3];
    Atom* m_atom;// Atom from the PCRep
    
    Point_xyz_with_atom() { vec[0]= vec[1] = vec[2] = 0; m_atom=NULL;}
    Point_xyz_with_atom(double x, double y, double z, Atom* p) 
    { vec[0]=x; vec[1]=y; vec[2]=z;  m_atom = p;}
    double x() const { return vec[ 0 ]; }
    double y() const { return vec[ 1 ]; }
    double z() const { return vec[ 2 ]; }
    double& x() { return vec[ 0 ]; }
    double& y() { return vec[ 1 ]; }
    double& z() { return vec[ 2 ]; }
    bool operator==(const Point_xyz_with_atom& p) const{
      return (x() == p.x()) && (y() == p.y()) && (z() == p.z())  ;
    }
    bool  operator!=(const Point_xyz_with_atom& p) const { return ! (*this == p); }
    Atom* get_atom() {return m_atom;}
  }; //end of class

  struct Construct_coord_iterator {
    typedef  const double* result_type;
    const double* operator()(const Point_xyz_with_atom& p) const
    { return static_cast<const double*>(p.vec); }
    const double* operator()(const Point_xyz_with_atom& p, int)  const
    { return static_cast<const double*>(p.vec+3); }
  };
  
  // Data members
private:
  typedef Eigen::Matrix<FT, Eigen::Dynamic, Eigen::Dynamic>     Matrix; // M(i,j) to access entry
  typedef Eigen::Matrix<FT, Eigen::Dynamic, 1>                  Vector;

  // References to the objects used to avoid copying; const since we only read
  const Polypeptide_chain_representation& m_P;
  const Pairwise_contacts_for_polypeptide_chain& m_contacts;


public:
  // Constructor
  T_Elastic_network_model(const Polypeptide_chain_representation& P, 
			  const Pairwise_contacts_for_polypeptide_chain& contacts) :
    m_P(P), m_contacts(contacts)

{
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

    // collect all pairs and fill the matrices Hij and Hii
    std::map<int, std::set<int> >::const_iterator itb m_contact_map.begin(), ite = m_contact_map.end();
    for( ; itb != ite; itb++){
      unsigned ii = itb->first;
      calpha_i = C_alphas[ii];
      atom_i = calpha_i.get_atom();
      
      std::set<int> contacts = itb->second;
      std::sekt<int>::iterator s_itb = contacts.begin(), s_ite = contacts.end();
      for( ; s_itb != s_ite; s_itb++){
	unsigned jj = *s_itb;
	calpha_j = C_alphas[ii];
	atom_j = calpha_j.get_atom();

	// squared distance from the Point_3 of the atoms
	dij = CGAL::squared_distance( m_P.get_coordinates(*pi), m_P.get_coordinates(*pj) );
	// we have the two Point-3 and the distance: we can fill matrix Hij
	// nb: the coords can be accessed in 2 ways: from Point_xyz_with_atom, or from the Point_3
	
    }



  }

};//end T_Elastic_network_model


#endif

