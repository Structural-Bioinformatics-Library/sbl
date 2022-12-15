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




template <class PCRep>
class T_Atoms_contacts_finder{
  public:

  // Iterators on PCRep return atoms; from the atom, we get the Particle_rep and the coords ... via get_x() which in non trivial
  typedef PCRep Polypeptide_chain_representation;
  //typedef typename Polypeptide_chain_representation::Particle_rep Particle_rep;
  //typedef typename Polypeptide_chain_representation::Kernel_with_atom K;
  typedef typename Polypeptide_chain_representation::Point_3 Point_3;
  typedef typename Polypeptide_chain_representation::Atom Atom;
  typedef typename Polypeptide_chain_representation::Point_3 Residue;

  struct Point_xyz_with_atom{
    double vec[3];
    Atom* m_atom;
    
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
  
  // Adaped form CGAL 3.4 Example for a Range Query
  //typedef CGAL::Creator_uniform_3<double,Point> Point_creator;
  //typedef CGAL::Random_points_in_cube_3<Point, Point_creator> Random_points_iterator;
  //typedef CGAL::Counting_iterator<Random_points_iterator> N_Random_points_iterator;
  typedef CGAL::Dimension_tag<3> D;
  typedef CGAL::Search_traits<double, Point_xyz_with_atom, const double*, Construct_coord_iterator, D> Traits;
  //typedef CGAL::Orthogonal_k_neighbor_search<Traits, Distance> K_neighbor_search;
  //typedef K_neighbor_search::Tree Tree;
  typedef CGAL::Kd_tree<Traits> Tree;
  typedef CGAL::Fuzzy_sphere<Traits> Fuzzy_sphere;
  
  T_Atoms_contacts_finder(Polypeptide_chain_representation& P){
    // collect all Calphas in chain P
    std::list<Point_xyz_with_atom> C_alphas;
    for(typename Polypeptide_chain_representation::Calpha_iterator it = P.calphas_begin(); it != P.calphas_end(); it++){
      // Coordinates and pointer to the atom
      Point_xyz_with_atom p(P.get_x(*it),  P.get_y(*it), P.get_z(*it), &(*it));
      C_alphas.push_back(p);
    }
    std::cout << "Collected " << C_alphas.size() << " C_alpha carbons\n";
    
    // The tree used for searching
    Tree tree(C_alphas.begin(), C_alphas.end());
    
    // And a query
    Point_3 com = P.compute_heavy_atoms_center_of_mass();
    Point_xyz_with_atom q(com.x(), com.y(), com.z(), NULL);
    
    Fuzzy_sphere fs(q, 10.0, 2.0);
    std::cout << "points approximately in fuzzy spherical range query" << std::endl;
    std::cout << "with center (300, 300, 300, 300)" << std::endl;
    std::cout << "and fuzzy radius [600, 800] are:" << std::endl;
    // tree.search(std::ostream_iterator<Point_xyz_with_atom>(std::cout, "\n"), fs);
    std::list<Point_xyz_with_atom> neighbors;
    tree.search(std::back_inserter(neighbors), fs);
    std::cout << "Num neighbors found for the center of mass " << neighbors.size() << "\n";
  }

};//end T_Atoms_contacts_finder


#endif

