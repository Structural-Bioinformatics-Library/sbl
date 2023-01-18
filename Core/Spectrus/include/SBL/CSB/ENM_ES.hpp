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

  // Data members
private:
  double m_cm_dist_threshold;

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
  }; //end of class

  struct Construct_coord_iterator {
    typedef  const double* result_type;
    const double* operator()(const Point_xyz_with_atom& p) const
    { return static_cast<const double*>(p.vec); }
    const double* operator()(const Point_xyz_with_atom& p, int)  const
    { return static_cast<const double*>(p.vec+3); }
  };
  
  // Here: we define the types needed to perform the range search
  // Adaped form CGAL 3.4 Example for a Range Query
  typedef CGAL::Dimension_tag<3> D;
  typedef CGAL::Search_traits<double, Point_xyz_with_atom, const double*, Construct_coord_iterator, D> Search_traits;
  typedef CGAL::Kd_tree<Search_traits> Tree;
  typedef CGAL::Fuzzy_sphere<Search_traits> Fuzzy_sphere;

public:
  // Constructor
  T_Atoms_contacts_finder(Polypeptide_chain_representation& P, double cm_dist_threshold) : m_cm_dist_threshold(cm_dist_threshold)
  {
    // Collect all Calphas in chain P
    std::list<Point_xyz_with_atom> C_alphas;
    for(typename Polypeptide_chain_representation::Calpha_iterator it = P.calphas_begin(); it != P.calphas_end(); it++){
      // Coordinates and pointer to the atom
      Point_xyz_with_atom p(P.get_x(*it),  P.get_y(*it), P.get_z(*it), &(*it));
      C_alphas.push_back(p);
    }

    // Collect all heavy atoms in chain P (includes Calphas)
    std::list<Point_xyz_with_atom> Heavy_atoms;
    for(typename Polypeptide_chain_representation::Heavy_iterator it = P.heavy_begin(); it != P.heavy_end(); it++){
      // Coordinates and pointer to the atom
      Point_xyz_with_atom p(P.get_x(*it),  P.get_y(*it), P.get_z(*it), &(*it));
      Heavy_atoms.push_back(p);
    }
    std::cout << "Collected " << Heavy_atoms.size() << " heavy atoms\n";
    
    // The tree used for searching
    Tree tree(Heavy_atoms.begin(), Heavy_atoms.end());

    // The distance-based contact map
    std::map<int, std::set<int> > contact_map;
    
    // 
    for(typename std::list<Point_xyz_with_atom>::iterator it = Heavy_atoms.begin(); it != Heavy_atoms.end(); it++){
      Fuzzy_sphere fs(*it, m_cm_dist_threshold, 2.0);
      std::list<Point_xyz_with_atom> neighbors;
      tree.search(std::back_inserter(neighbors), fs);
      int irn = it->m_atom->residue_sequence_number();
      std::cout << "Num atom neighbors found for residue " << irn << " : " << neighbors.size() << "\n";
      // put a set here and it's done
      for(typename std::list<Point_xyz_with_atom>::iterator jt = neighbors.begin(); jt != neighbors.end(); jt++){
        int jrn = jt->m_atom->residue_sequence_number();
        if ((irn - jrn)*(irn - jrn) > 1){
          contact_map[irn].insert(jrn);
        }
      }
      //std::cout << "Num residue neighbors found for residue " << irn << " : " << contact_map[irn].size() << "\n";
      //contact_map[it->m_atom->residue_sequence_number()].insert(neighbors.size());
    }

    std::map<int, std::set<int> > covalent_contact_map;
    for(typename Polypeptide_chain_representation::Bond_iterator it = P.bonds_begin(); it != P.bonds_end(); it++){
      int rn1 = (*it).get_first_atom().residue_sequence_number();
      int rn2 = (*it).get_second_atom().residue_sequence_number();
      covalent_contact_map[rn1].insert(rn2);
      covalent_contact_map[rn2].insert(rn1);
    }

    // Using iterator to access
    // key, value pairs present
    // inside the map
    for (auto it = contact_map.begin();
         it != contact_map.end();
         it++) {
  
        // Key is integer
        std::cout << it->first << " => ";
  
        // Value is a set of int
        std::set<int> st = it->second;
  
        // Ints will be printed
        // in sorted order as set
        // maintains the order
        for (auto it = st.begin();
             it != st.end(); it++) {
            std::cout << (*it) << ' ';
        }
        std::cout << '\n';
    }

    for (auto it = covalent_contact_map.begin();
         it != covalent_contact_map.end();
         it++) {
  
        // Key is integer
        std::cout << it->first << " => ";
  
        // Value is a set of int
        std::set<int> st = it->second;
  
        // Ints will be printed
        // in sorted order as set
        // maintains the order
        for (auto it = st.begin();
             it != st.end(); it++) {
            std::cout << (*it) << ' ';
        }
        std::cout << '\n';
    }

    int nCA = C_alphas.size();
    double K[nCA][nCA]; // HERE use std::fill for initializing to zero!
    double H[nCA*3][nCA*3];

    // Build Hessian

    
    for (auto it = covalent_contact_map.begin();
         it != covalent_contact_map.end();
         it++) {

      int Ki = it->first;
      std::set<int> st = it->second;
      for (auto it = st.begin();
             it != st.end(); it++) {
        int Kj = *it;
        K[Ki][Kj] = K_covalent;
      }
    }
    for (auto it = contact_map.begin();
         it != contact_map.end();
         it++) {

      int Ki = it->first;
      std::set<int> st = it->second;
      for (auto it = st.begin();
             it != st.end(); it++) {
        int Kj = *it;
        if (K[Ki][Kj] == 0.) {
          K[Ki][Kj] = K_contact;
        }
      }
    }



    Point_3 com = P.compute_heavy_atoms_center_of_mass();//center of mass of heavy atoms
    Point_xyz_with_atom q(com.x(), com.y(), com.z(), NULL);// corresponding Point_xyz_with_atom
    Fuzzy_sphere fs(q, m_cm_dist_threshold, 2.0);// sphere for the range query
    
    std::list<Point_xyz_with_atom> neighbors;// output DS
    tree.search(std::back_inserter(neighbors), fs);// range query performed by the Kd_tree
    std::cout << "Num neighbors found for the center of mass " << neighbors.size() << "\n";

  }

};//end T_Atoms_contacts_finder


#endif

