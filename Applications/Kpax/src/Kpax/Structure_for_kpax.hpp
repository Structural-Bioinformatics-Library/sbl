// Copyright (c) 2008-2014 Inria Sophia Antipolis - Méditerranée (France).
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
// Author(s)     : Frédéric Cazals
//                 Tom Dreyfus
//                 Romain Tetley
// Contact       : sbl-contact@inria.fr
//
//
#ifndef _STRUCTURE_FOR_KPAX_HPP_
#define _STRUCTURE_FOR_KPAX_HPP_

/**
   \file src/Iterative_alignment/Structure_for_kpax.hpp

   \brief  Contains the definitions for residues and their containers in the context of the Kpax algorithm.

*/

#include <boost/serialization/base_object.hpp>

#include <SBL/CSB/residue_to_one_letter_code.hpp>

#include <SBL/IO/Residue_view.hpp>

#ifndef _SBL_CSB_CANONIZE_CONFORMATION_HPP_
#include <SBL/CSB/Canonize_conformation.hpp>
#endif

#ifndef _SBL_CSB_SCORE_COMPUTER_K_HPP_
#include <SBL/CSB/Score_computer_K.hpp>
#endif


#ifndef _CGAL_CARTESIAN_D_H_
#define _CGAL_CARTESIAN_D_H_
#include <CGAL/Cartesian_d.h>
#endif

#include <CGAL/Orthogonal_k_neighbor_search.h>
#include <CGAL/Search_traits_3.h>

//List of classes
// Contains the original residue and the canonized segment
template <class ResidueType, class CanonizedSegment> class T_Alignment_residue;

// Inherits from a vector<T_Alignment_residue>
template <class Alignment_residue> class T_Structure_from_alignment_residue;

// Inherits from the previous class
template <class ResidueType, class CanonizedSegment> class T_Structure_for_kpax;
template <class PolypeptideChain>                    class T_Structure_for_kpax_builder;



  // --------------------------- Alignment residue (for Kpax) -------------------------------//

template <class ResidueType, class CanonizedSegment>
class T_Alignment_residue
{

public:
  typedef ResidueType                                      Residue;   
  typedef CanonizedSegment                                 Canonized_segment;
  typedef T_Alignment_residue<Residue, Canonized_segment>                                          Self;
  typedef char                                                                                     Residue_name;
  typedef typename Residue::Atoms_iterator                                                         Atoms_iterator;
  typedef typename Residue::Chain::Model::System::Secondary_structure_element::SSE_type            SSE_Type;
  //! Coordinates of a particle in a canonized segment
  typedef typename Canonized_segment::mapped_type                                                  Particle_coordinates;
  typedef CGAL::Exact_predicates_inexact_constructions_kernel                K; 
  typedef typename K::Point_3                                                Point_3;

private:

  //A pointer to the original residue
  const Residue* m_res;

  // The coordinates of its CA carbon
  double   m_x;
  double   m_y;
  double   m_z;

  //SSE type
  SSE_Type m_sse_type;

  // A canonized segment, the virtual atoms and the window size
  Canonized_segment m_segment;
  Canonized_segment m_virtual_atoms;
  unsigned m_n;

  //A vector of points for the nearest neighbor distances
  std::vector<double> m_nn_distances;

public:

  inline T_Alignment_residue(const Self& other)
    : m_res(other.m_res),
      m_x(other.m_x),
      m_y(other.m_y),
      m_z(other.m_z),
      m_sse_type(other.m_sse_type),
      m_segment(other.m_segment),
      m_virtual_atoms(other.m_virtual_atoms),
      m_n(other.m_n),
      m_nn_distances(other.m_nn_distances)
  {
  }

  inline T_Alignment_residue()
    : m_res(NULL),
      m_x(0),
      m_y(0),
      m_z(0),
      m_sse_type(SSE_Type::NONE_SSE_TYPE),
      m_n(3),
      m_segment(),
      m_virtual_atoms(),
      m_nn_distances()
  {
  }

  inline T_Alignment_residue(const Residue& res)
    : m_res(&res),
      m_x(0),
      m_y(0),
      m_z(0),
      m_sse_type(SSE_Type::NONE_SSE_TYPE),
      m_n(3),
      m_segment(),
      m_virtual_atoms(),
      m_nn_distances()
  {
    this->set_coordinates(this->m_res->atoms_begin(), this->m_res->atoms_end());
  }

private:

  template <class InputIterator>
  inline void set_coordinates(InputIterator begin, InputIterator end)
  {
    for(InputIterator it = begin; it != end; it++)
      if((*it).atom_name().compare("CA") == 0)
        {
          this->m_x = (*it).x();
          this->m_y = (*it).y();
          this->m_z = (*it).z();
          break;
        }
  }

public:

  //Modifiers
  inline void set_segment(Canonized_segment segment) {this->m_segment = segment; }
  inline void set_virtual_atoms(Canonized_segment virtual_atoms) {this->m_virtual_atoms = virtual_atoms; }
  inline void set_SSE_type(SSE_Type type) {this->m_sse_type = type; }

  //Accessors
  // Used by T_Alignment_engine::print_alignment()
  inline Residue_name get_name(void)const{return residue_to_one_letter_code(*this->m_res);}
  
  inline double x(void)const{return this->m_x;}
  inline double y(void)const{return this->m_y;}
  inline double z(void)const{return this->m_z;}
  inline Point_3 get_coordinates(void)const{return Point_3(this->m_x, this->m_y, this->m_z); }
  
  inline unsigned residue_sequence_number(void)const{return this->m_res->residue_sequence_number(); }
  inline unsigned unit_id(void)const{return this->m_res->residue_sequence_number(); }
  inline char chain_identifier(void) const {return this->m_res->chain_identifier();}

  inline std::string residue_name(void)const{return this->m_res->residue_name(); }
  inline std::vector<double>& get_nn_distance_container(){return this->m_nn_distances; }; 
  inline double get_nn_distance(unsigned n)const{return this->m_nn_distances[n]; }

  //inline Residue* residue(void){return this->m_res; }
  inline const Residue* residue(void)const{return this->m_res; }
  inline bool is_in_segment(int k) const {return (this->m_segment.find(k) != this->m_segment.end()); }

  inline SSE_Type get_SSE_type(void)const{
    return this->m_sse_type;
  };

  inline Atoms_iterator atoms_begin(){return this->m_res->atoms_begin(); };
  inline Atoms_iterator atoms_end(){return this->m_res->atoms_end(); };

  inline std::set<int> get_segment_range()const
  {
    std::set<int> range;
    for(typename Canonized_segment::const_iterator it = this->m_segment.begin();
        it != this->m_segment.end();
        it++)
      if(it->first != 0)
        range.insert(it->first);
    return range;
  }

  inline Particle_coordinates operator[](int k)const
  {

    assert(std::abs(k) <= this->m_n);
    assert(!this->m_segment.empty());
    assert(this->m_segment.find(k) != this->m_segment.end());
    
    //at() is c++11 and allows const access
    return this->m_segment.at(k);
  }

  inline Particle_coordinates get_virtual_atom(int k)const
  {
    assert(std::abs(k) <= this->m_n);
    assert(!this->m_virtual_atoms.empty());
    assert(this->m_virtual_atoms.find(k) != this->m_virtual_atoms.end());

    //at() is c++11 and allows const access
    return this->m_virtual_atoms.at(k);
  }

  inline void check_if_SSE()
  {
    assert(!this->m_segment.empty());

  }

  template <class Viewer>
  inline static void Molecular_view(Viewer& viewer, Self& other)
  {
    SBL::IO::Molecular_view<Viewer, Residue>(viewer, *(other.residue()));
  }

  template <class Archive>
  inline void serialize(Archive& ar, const unsigned BOOST_PFTO int version)
  {
    typename Residue::Atoms_iterator a_it;

    for(a_it = m_res->atoms_begin(); a_it != m_res->atoms_end(); a_it++)
      ar & boost::serialization::make_nvp("atom", *a_it);
  }

};


  //------------------------ Structure (for Kpax) -----------------------------------------//

template <class AlignmentResidue>
class T_Structure_from_alignment_residue : public std::vector<AlignmentResidue>
{

public:
  typedef AlignmentResidue Alignment_residue;
  typedef typename  Alignment_residue::Residue Residue;
  
  typedef std::vector<Alignment_residue>               Base;

  typedef Alignment_residue                            Alignment_unit;
  typedef typename Alignment_residue::Residue_name     Alignment_unit_name;
  typedef int                                          Alignment_unit_rep;

  inline T_Structure_from_alignment_residue(){};

  template <class InputIterator>
  inline T_Structure_from_alignment_residue(InputIterator begin, InputIterator end)
  {
    for(InputIterator it = begin; it != end; it++)
      if(has_CA(it->atoms_begin(), it->atoms_end()) )
        Base::push_back(*it);

  }

  template <class InputIterator>
  inline bool has_CA(InputIterator begin, InputIterator end)
  {
    for(InputIterator it = begin; it != end; it++)
      if(it->atom_name().compare("CA") == 0)
        return true;
    return false;
  }

  template <class InputIterator>
  inline void initialize(InputIterator begin, InputIterator end)
  {
    for(InputIterator it = begin; it != end; it++)
      {
        if(has_CA(it->atoms_begin(), it->atoms_end()) )
          Base::push_back(*it);
      }
  }

  template <class Residue>
  void push_back(const Residue& r)
  {
    Base::push_back(Alignment_residue(r));
  }

  template <class Archive>
  void serialize(Archive& ar, const unsigned BOOST_PFTO int version)
  {
    boost::serialization::serialize(ar, boost::serialization::base_object<Base>(*this), version);
  }
};//end class T_Structure_from_aligment_residue

template <class ResidueType, class CanonizedSegment>
class T_Structure_for_kpax : public T_Structure_from_alignment_residue<T_Alignment_residue<ResidueType, CanonizedSegment> >
{

public:
  typedef ResidueType Residue;
  typedef CanonizedSegment                                                                     Canonized_segment;
  typedef T_Structure_for_kpax<Residue, Canonized_segment>                                              Self;
  typedef T_Structure_from_alignment_residue<T_Alignment_residue<Residue, Canonized_segment> > Base;

public:

  T_Structure_for_kpax() : Base() {};

  template <class InputIterator> 
  T_Structure_for_kpax(InputIterator begin, InputIterator end) : Base(begin, end) {};

  template <class Archive>
  void serialize(Archive& ar, const unsigned BOOST_PFTO int version)
  {
    boost::serialization::serialize(ar, boost::serialization::base_object<Base>(*this), version);
  }

  // r.residue_sequence_number() for resid // xfc
  void push_back(const Residue& r)
  {
    Base::push_back(r);
  }

};//end class T_Structure_for_kpax

template <class PolypeptideChain>
class T_Structure_for_kpax_builder
{

public:

  typedef typename PolypeptideChain::Conformation_type                                                               Conformation;
  typedef typename PolypeptideChain::Molecular_covalent_structure                                                    Covalent_structure;
  typedef typename PolypeptideChain::Calpha_const_iterator                                                           Calpha_const_iterator;
  //Functor to canonize a conformation (as explained in Kpax paper by Dave Ritchie)
  typedef SBL::CSB::T_Canonize_conformation<Covalent_structure, Conformation>                                        Canonize_conformation;
  typedef typename Canonize_conformation::Canonized_segment                                                          Canonized_segment;
  // typedef  CGAL::Cartesian<double>                                                                                   K;
  typedef CGAL::Exact_predicates_inexact_constructions_kernel K; 
  typedef typename K::Point_3                                                                                        Point_3;
  typedef CGAL::Search_traits_3<K>                                                                                   Tree_traits;
  typedef CGAL::Orthogonal_k_neighbor_search<Tree_traits>                                                            Neighbor_search;
  typedef Neighbor_search::Tree                                                                                      Tree;

private:

  const PolypeptideChain* m_chain;

public:

  T_Structure_for_kpax_builder(const PolypeptideChain& chain) :
    m_chain(&chain)
  {};

public:

  template <class Structure>
  void operator()(Structure& structure)
  {
    //to infer which SSE type the current residue is, we compute a local score
    //from a template strand and helix (implemented in the score computer K)
    typedef typename Structure::Residue Residue;
    typedef typename Structure::value_type Canonized_residue;
    typedef typename Canonized_residue::SSE_Type SSE_Type;
    typedef SBL::CSB::T_Score_computer_K<Canonized_residue> Score_computer_K;
    Score_computer_K sse_checker;

    Canonize_conformation op;
    //for all the calphas in the structure
    for(Calpha_const_iterator it = this->m_chain->calphas_begin(); it != this->m_chain->calphas_end(); it++)
      {
        //create a new alignment residue
        structure.push_back(it->residue());
        //build the canonized segments (back bone atoms and virtual atoms)
        Canonized_segment cs = op(this->m_chain->get_covalent_structure(), this->m_chain->get_conformation(), this->m_chain->get_particle_rep(*it), 3, false);
        Canonized_segment va = op(this->m_chain->get_covalent_structure(), this->m_chain->get_conformation(), this->m_chain->get_particle_rep(*it), 3, true);
        structure.back().set_segment(cs);
        structure.back().set_virtual_atoms(va);

        //compute score to check if in a SSE
        double strand_score = sse_checker.get_template_strand_score(structure.back());
        double helix_score = sse_checker.get_template_helix_score(structure.back());

        //decide wether a helix or strand or none
        if(helix_score > strand_score && strand_score > 0.1)
          structure.back().set_SSE_type(SSE_Type::HELIX_TYPE);
        else if (strand_score > helix_score && helix_score > 0.1)
          structure.back().set_SSE_type(SSE_Type::SHEET_TYPE);
        else
          structure.back().set_SSE_type(SSE_Type::NONE_SSE_TYPE);

        //get the nn distances
        this->get_nn_distances(structure.back());
      }
  }

  template <class CanonizedResidue>
  void get_nn_distances(CanonizedResidue& res)
  {
    std::vector<Point_3> point_cloud;
    for(Calpha_const_iterator it = this->m_chain->calphas_begin();
        it != this->m_chain->calphas_end();
        it++)
      {
        if(it->residue().residue_sequence_number() == res.residue_sequence_number()) continue;
        point_cloud.push_back(Point_3(it->x(), it->y(), it->z()));
      }
    Point_3 query = res.get_coordinates();
    Tree tree(point_cloud.begin(), point_cloud.end());
    Neighbor_search search(tree, query, 300);
    for(Neighbor_search::iterator it = search.begin(); it != search.end(); ++it)
      res.get_nn_distance_container().push_back(it->second);
  }
}; //end class T_Structure_for_kpax_builder

#endif
