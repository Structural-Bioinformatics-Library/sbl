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

#include <SBL/CSB/Polypeptide_chain_contact_map.hpp>  // Q: is it ok o put this here??


namespace SBL
{
  namespace CSB
  { 

// Define a custom Point type for the Kd_tree used to find neighboring residues
template <class AtomType>
class T_Point_xyz_with_atom{
public:
  typedef AtomType Atom_type;
  
public:
    double vec[3];
    const Atom_type* m_atom;// Atom from the PCRep
    
public:
    T_Point_xyz_with_atom() { vec[0]= vec[1] = vec[2] = 0; m_atom=NULL;}

    T_Point_xyz_with_atom(double x, double y, double z, const Atom_type* p) :
     vec{x, y, z},
     m_atom(p)
     {}
    //{ vec[0]=x; vec[1]=y; vec[2]=z;  m_atom = &p;}


    double x() const { return vec[ 0 ]; }
    double y() const { return vec[ 1 ]; }
    double z() const { return vec[ 2 ]; }
    double& x() { return vec[ 0 ]; }
    double& y() { return vec[ 1 ]; }
    double& z() { return vec[ 2 ]; }
    bool operator==(const T_Point_xyz_with_atom<Atom_type>& p) const{
      return (x() == p.x()) && (y() == p.y()) && (z() == p.z())  ;
    }
    bool  operator!=(const T_Point_xyz_with_atom<Atom_type>& p) const { return ! (*this == p); }

    const Atom_type* get_atom() const {return m_atom;}
  }; //end of class

  template <class AtomType>
  struct Construct_coord_iterator {
    typedef  const double* result_type;
    const double* operator()(const T_Point_xyz_with_atom<AtomType>& p) const
    { return static_cast<const double*>(p.vec); }
    const double* operator()(const T_Point_xyz_with_atom<AtomType>& p, int)  const
    { return static_cast<const double*>(p.vec+3); }
  };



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
  
  typedef T_Point_xyz_with_atom<Atom> Point_xyz_with_atom;

  typedef std::pair<unsigned, unsigned> Pairwise_contact;


  // Data members
private:
  double m_cm_dist_threshold;
  Pairwise_contacts_for_polypeptide_chain m_PC;
  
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
  std::cout << "End collect_covalent_contacts" << std::endl;
  collect_non_covalent_contacts(P);
  std::cout << "End collect_non_covalent_contacts" << std::endl;

  /*
  //const Contact_map& covcm = m_PC.get_cov_contact_map();
  const Contact_map& covcm = m_PC.get_contact_map(CT_NCOV);
  Contact_map::Ext_contacts_set cs = covcm.get_all_contacts();
  Contact_map::Ext_contacts_set::iterator itb = cs.begin();
  Contact_map::Ext_contacts_set::iterator ite = cs.end();
  for (; itb != ite; itb++) {
    std::cout << "Atoms_contacts_finder HERE TEST " << itb->first << " " << itb->second << std::endl;
  }
  */
  

  //collect_Hbond_contacts(P);
  //collect_Sbridge_contacts(P);
  //collect_saltbridge_contacts(P);
}

  const Pairwise_contacts_for_polypeptide_chain& get_contacts() const {return m_PC;}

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
    //std::cout << "Num atom neighbors found for residue " << irn << " : " << neighbors.size() << "\n";
    for(typename std::list<Point_xyz_with_atom>::iterator jt = neighbors.begin(); jt != neighbors.end(); jt++){
      //std::cout << "Num atom neighbors found for residue INSIDE\n";
      int jrn = jt->get_atom()->residue_sequence_number();
      if (irn != jrn){
        //std::cout << "Num atom neighbors found for residue ADD CONTACT\n";
        m_PC.add_contact(CT_NCOV, irn, jrn);
      }
    }
  }
}

template <class PCRep>
void  T_Atoms_contacts_finder<PCRep>::
collect_covalent_contacts(Polypeptide_chain_representation& P){
  for(typename Polypeptide_chain_representation::Bond_iterator it = P.bonds_begin(); it != P.bonds_end(); it++){
    int rn1 = (*it).get_first_atom().residue_sequence_number();
    int rn2 = (*it).get_second_atom().residue_sequence_number();
    m_PC.add_contact(CT_COV, rn1, rn2);
  }
}

  }//end namespace GT
}//end namespace CSB

#endif
