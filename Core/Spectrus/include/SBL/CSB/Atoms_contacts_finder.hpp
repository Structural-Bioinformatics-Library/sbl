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

#ifndef _SBL_ATOMS_CONTACTS_FINDER_HPP_
#define _SBL_ATOMS_CONTACTS_FINDER_HPP_
  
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

#include <SBL/CSB/Atom_with_coords.hpp> // Q: is it ok o put this here??

const int D = 3;

// This class performs a range search on the atoms of a polypeptide
// chain, so as to report all neighbors of selected query points.  It
// uses the Kd_tree from CGAL The point data structure used by the
// Kd_tree is a local/custom one recording the coordinates+the Atom
// itself, the latter to be able to trace back atom from geometric
// neighbors.

// The class is parameterized by a Polypeptide_chain_representation.
// Recall that iterators on PCRep return Atoms; 
// From one  atom, we get the coordindates via get_x() etc operations. Note that these coordinates
// may not be those from the PDB file if the PCRep underwent sampling/coordinate changes.


class NNtoN_encoder{
  public:
  unsigned operator()(unsigned i, unsigned j)
  {unsigned ii = std::min(i, j), jj = std::max(i, j);
    return (ii+jj)*(ii+jj+1)/2+jj;}
};
// return the pair encoded by ij
// suggestion: make the decoder canonical ie in the pair (smaller, larger)
class NtoNN_decoder{
  public:
  unsigned operator()(unsigned ij) { return std::make_pair(0, 1); }
};



template <class PCRep>
class T_Atoms_contacts_finder{
  public:

  // Recover selected types defined in the Protein_representation
  typedef PCRep Polypeptide_chain_representation;
  //typedef typename Polypeptide_chain_representation::Kernel_with_atom K;
  //typedef typename Polypeptide_chain_representation::Particle_rep Particle_rep; // private type
  typedef typename Polypeptide_chain_representation::Point_3 Point_3;
  typedef typename Polypeptide_chain_representation::Atom Atom;
  typedef typename Polypeptide_chain_representation::Point_3 Residue;
  
  typedef T_Point_xyz_with_atom<Atom> Point_xyz_with_atom;

  typedef std::pair<unsigned, unsigned> Pairwise_contact


  // Data members
private:
  double m_cm_dist_threshold;
  Pairwise_contacts_for_polypeptide_chain m_PC;

  // Types
  private:

  // Here: we define the types needed to perform the range search
  // Adaped form CGAL 3.4 Example for a Range Query
  typedef CGAL::Dimension_tag<3> D;
  typedef CGAL::Search_traits<double, Point_xyz_with_atom, const double*, Construct_coord_iterator<Atom>, D> Search_traits;
  typedef CGAL::Kd_tree<Search_traits> Tree;
  typedef CGAL::Fuzzy_sphere<Search_traits> Fuzzy_sphere;

public:
  // Desctructor
  // Constructor
  T_Atoms_contacts_finder(Polypeptide_chain_representation& P, double cm_dist_threshold) : 
    m_cm_dist_threshold(cm_dist_threshold)
{

  collect_covalent_contacts(P);
  collect_non_covalent_contacts(P);
}

// Functions finding the contacts, eash stored as an integer
void collect_covalent_contacts(Polypeptide_chain_representation& P);
void collect_non_covalent_contacts(Polypeptide_chain_representation& P);

//Functions returning the deconded contacs -- one contact ie one std::pair
void get_decoded_non_cov_contacts();
};//end T_Atoms_contacts_finder


template <class PCRep>
void T_Atoms_contacts_finder<PCRep>::
collect_non_covalent_contacts(Polypeptide_chain_representation& P)
{
/*
    // collect all Calphas in chain P and store them in a vector
    std::vector<Point_xyz_with_atom> C_alphas;
    C_alphas.reserve( P.get_number_of_residues() ); // set the capacity ... not the size !

    // 
    for(typename Polypeptide_chain_representation::Calpha_iterator it = P.calphas_begin(); it != P.calphas_end(); it++){
      Point_xyz_with_atom p(P.get_x(*it),  P.get_y(*it), P.get_z(*it), &(*it));
      C_alphas.push_back(p);
    }

    // Collect the heavy atoms: used to find pairs of neibhgoring residues
    std::list<Point_xyz_with_atom> Heavy_atoms;
    for(typename Polypeptide_chain_representation::Heavy_iterator it = P.heavy_begin(); it != P.heavy_end(); it++){
      Point_xyz_with_atom p(P.get_x(*it),  P.get_y(*it), P.get_z(*it), &(*it));
      Heavy_atoms.push_back(p);
    }
    std::cout << "Collected " << Heavy_atoms.size() << " heavy atoms\n";
    
    // The tree used for searching
    //Tree tree(Heavy_atoms.begin(), Heavy_atoms.end());
*/

  std::list<Point_xyz_with_atom> Heavy_atoms;
  for(typename Polypeptide_chain_representation::Heavy_iterator it = P.heavy_begin(); it != P.heavy_end(); it++){
    Point_xyz_with_atom p(P.get_x(*it),  P.get_y(*it), P.get_z(*it), &(*it));
    Heavy_atoms.push_back(p);
  }
    
  // The tree used for searching neighbors
  Tree tree(Heavy_atoms.begin(), Heavy_atoms.end());
  
  for(typename std::list<Point_xyz_with_atom>::iterator it = Heavy_atoms.begin(); it != Heavy_atoms.end(); it++){
    Fuzzy_sphere fs(*it, m_cm_dist_threshold, 2.0);
    std::list<Point_xyz_with_atom> neighbors;
    tree.search(std::back_inserter(neighbors), fs);
    int irn = it->get_atom()->residue_sequence_number();
    std::cout << "Num atom neighbors found for residue " << irn << " : " << neighbors.size() << "\n";
    //contact_map[irn]->second = new Contacts_set;
    for(typename std::list<Point_xyz_with_atom>::iterator jt = neighbors.begin(); jt != neighbors.end(); jt++){
      int jrn = jt->get_atom()->residue_sequence_number();
      if ((irn - jrn)*(irn - jrn) > 1){
        m_PC.add_non_covalent_contact(irn, jrn);
      }
    }
  }

/* Testing the search procedure
    Point_3 com = P.compute_heavy_atoms_center_of_mass();//center of mass of heavy atoms
    Point_xyz_with_atom q(com.x(), com.y(), com.z(), NULL);// corresponding Point_xyz_with_atom
    Fuzzy_sphere fs(q, m_cm_dist_threshold, 2.0);// sphere for the range query
    
    std::list<Point_xyz_with_atom> neighbors;// output DS
    tree.search(std::back_inserter(neighbors), fs);// range query performed by the Kd_tree
    std::cout << "Num neighbors found for the center of mass " << neighbors.size() << "\n";
*/
}

template <class PCRep>
void  T_Atoms_contacts_finder<PCRep>::
collect_covalent_contacts(Polypeptide_chain_representation& P){
    for(typename Polypeptide_chain_representation::Bond_iterator it = P.bonds_begin(); it != P.bonds_end(); it++){
      int rn1 = (*it).get_first_atom().residue_sequence_number();
      int rn2 = (*it).get_second_atom().residue_sequence_number();
      m_PC.add_covalent_contact(rn1, rn2);
      m_PC.add_covalent_contact(rn2, rn1);
    }
}


#endif
