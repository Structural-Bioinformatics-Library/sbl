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
   \file src/Structural_motifs/Structure_for_kpax.hpp

   \brief  Contains the definitions for residues and their containers in the context of the Kpax algorithm.

*/

#include <boost/serialization/base_object.hpp>
//#include "residue_to_one_letter_code.hpp"
#include <SBL/IO/Residue_view.hpp>

#ifndef _SBL_CSB_CANONIZE_CONFORMATION_HPP_
#include <SBL/CSB/Canonize_conformation.hpp>
#endif

#ifndef _CGAL_CARTESIAN_D_H_
#define _CGAL_CARTESIAN_D_H_
#include <CGAL/Cartesian_d.h>
#endif


//List of classes
template <class Residue, class CanonizedSegment>
class T_Alignment_residue;

template <class Alignment_residue>
class T_Structure_from_alignment_residue;

template <class Residue, class CanonizedSegment>
class T_Structure;

template <class PolypeptideChain>
class T_Structure_builder_for_kpax;

template <class PolypeptideChain>
class T_Structure_builder_for_apurva;


  // --------------------------- Alignment residue (for Kpax) -------------------------------//

template <class Residue, class CanonizedSegment>
class T_Alignment_residue
{

public:

  typedef CanonizedSegment                                                                         Canonized_segment;

  typedef T_Alignment_residue<Residue, Canonized_segment>                                          Self;

  typedef char                                                                                     Residue_name;

  typedef typename Residue::Atoms_iterator                                                         Atoms_iterator;

  typedef typename Residue::Chain::Model::System::Secondary_structure_element                      SSE;

  typedef typename Residue::Chain::Model::System::Secondary_structure_element::SSE_type            SSE_Type;

  //! Coordinates of a particle in a canonized segment
  typedef typename Canonized_segment::mapped_type                                                  Particle_coordinates;

  typedef typename CGAL::Cartesian<double>                                                         K;

  typedef typename K::Point_3                                                                      Point_3;

private:

  //A pointer to the original residue
  Residue* m_res;

  // The coordinates of its CA carbon
  double   m_x;
  double   m_y;
  double   m_z;

  //SSE type
  SSE_Type m_sse_type;

  //the calpha rank and score
  int      m_calpha_rank;
  double   m_score;
  static bool s_use_score; 

  // A canonized segment, the virtual atoms and the window size
  Canonized_segment m_segment;
  Canonized_segment m_virtual_atoms;
  unsigned m_n;

  //To determine if this residue is on the border of a chain break
  bool m_border;

public:

  inline T_Alignment_residue(const Self& other)
    : m_res(other.m_res),
      m_x(other.m_x),
      m_y(other.m_y),
      m_z(other.m_z),
      m_sse_type(other.m_sse_type),
      m_segment(other.m_segment),
      m_virtual_atoms(other.m_virtual_atoms),
      m_calpha_rank(other.m_calpha_rank),
      m_score(other.m_score),
      m_n(other.m_n),
      m_border(false)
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
      m_border(false),
      m_calpha_rank(-1),
      m_score(std::numeric_limits<double>::max())
  {
  }

  inline T_Alignment_residue(Residue& res)
    : m_res(&res),
      m_x(0),
      m_y(0),
      m_z(0),
      m_sse_type(SSE_Type::NONE_SSE_TYPE),
      m_n(3),
      m_segment(),
      m_virtual_atoms(),
      m_border(false),
      m_calpha_rank(-1),
      m_score(std::numeric_limits<double>::max())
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
  inline void set_break_flag(void) {this->m_border = true; }
  inline void set_SSE_type(SSE_Type type) {this->m_sse_type = type; }

  //Accessors
  inline Residue_name get_name(void)const{return residue_to_one_letter_code(*this->m_res);}
  inline double x(void)const{return this->m_x;}
  inline double y(void)const{return this->m_y;}
  inline double z(void)const{return this->m_z;}
  inline unsigned residue_sequence_number(void)const{return this->m_res->residue_sequence_number(); }
  inline char chain_identifier(void)const{return this->m_res->chain_identifier(); }
  inline std::string residue_name(void)const{return this->m_res->residue_name(); }
  inline int get_calpha_rank() const { return m_calpha_rank; }
  inline double get_score() const {return m_score; }
  inline double get_filtration() const {if(this->s_use_score) return this->m_score; return this->m_calpha_rank; }
  inline std::string get_domain() const {return this->m_res->atoms_begin()->get_annotations().domain; }
  inline Point_3 get_coordinates() const {return Point_3(this->x(), this->y(), this->z()); }

  //Modifiers
  inline void set_rank(int new_rank){m_calpha_rank = new_rank; };
  inline void set_score(double new_score){m_score = new_score; };

  //inline Residue* residue(void){return this->m_res; }
  inline const Residue* residue(void)const{return this->m_res; }
  inline bool is_break_border(void) const {return this->m_border; }
  inline bool is_in_segment(int k) const {return (this->m_segment.find(k) != this->m_segment.end()); }

  inline SSE_Type get_SSE_type(void)const{
    //return this->m_res->sse_type();
    //    return SSE_Type::NONE_SSE_TYPE;
    if (this->m_res->chain().get_secondary_structure_element_of(*this->m_res) == NULL)
      return SSE_Type::NONE_SSE_TYPE;
    return this->m_res->chain().get_secondary_structure_element_of(*this->m_res)->type();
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

  static inline void use_scores() {s_use_score = true; }

};

template<class Residue, class CanonizedSegment>
bool T_Alignment_residue<Residue, CanonizedSegment>::s_use_score = false; 

  //------------------------ Structure (for Kpax) -----------------------------------------//

template <class Alignment_residue>
class T_Structure_from_alignment_residue : public std::vector<Alignment_residue>
{

public:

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

  // template <class Residue>
  // void push_back(Residue& r)
  // {
  //   Base::push_back(Alignment_residue(r));
  // }

  template <class Archive>
  void serialize(Archive& ar, const unsigned BOOST_PFTO int version)
  {
    boost::serialization::serialize(ar, boost::serialization::base_object<Base>(*this), version);
  }
};//end class T_Structure_from_aligment_residue

template <class ResidueType, class CanonizedSegment>
class T_Structure : public T_Structure_from_alignment_residue<T_Alignment_residue<ResidueType, CanonizedSegment> >
{

public:
  typedef ResidueType                                                                          Residue;
  
  typedef CanonizedSegment                                                                     Canonized_segment;

  typedef T_Structure<ResidueType, Canonized_segment>                                              Self;
 
  typedef T_Structure_from_alignment_residue<T_Alignment_residue<ResidueType, Canonized_segment> > Base;
  // added by Tom, Feb. 2020
  typedef T_Alignment_residue<ResidueType, Canonized_segment> Alignment_residue;

public:

  T_Structure() : Base() {};

  template <class InputIterator> 
  T_Structure(InputIterator begin, InputIterator end) : Base(begin, end) {};

  template <class Archive>
  void serialize(Archive& ar, const unsigned BOOST_PFTO int version)
  {
    boost::serialization::serialize(ar, boost::serialization::base_object<Base>(*this), version);
  }

  // void push_back(ResidueType& r)
  // {
  //   Base::push_back(r);
  // }

};//end class T_Structure

namespace boost {
  namespace serialization {
    template <class Archive, class Alignment_residue>
    inline void serialize(Archive& ar,  T_Structure_from_alignment_residue<Alignment_residue>& p, typename boost::serialization::version_type flags)
    {
      boost::serialization::serialize(ar, boost::serialization::base_object<typename T_Structure_from_alignment_residue<Alignment_residue>::Base>(p), flags);
    }

    template<class Archive, class Residue_type, class CanonizedSegment>
    inline void serialize(Archive& ar,  T_Structure<Residue_type, CanonizedSegment>& p, typename boost::serialization::version_type flags)
    {
      boost::serialization::serialize(ar, boost::serialization::base_object<typename T_Structure<Residue_type, CanonizedSegment>::Base>(p), flags);
    }

  }//end namespace serialization
}//end namespace boost

template <class PolypeptideChain>
class T_Structure_builder_for_kpax
{

public:

  typedef typename PolypeptideChain::Conformation_type                                                               Conformation;

  typedef typename PolypeptideChain::Molecular_covalent_structure                                                    Covalent_structure;

  typedef typename PolypeptideChain::Residue_atoms_iterator                                                          Residue_atoms_iterator;

  //Functor to canonize a conformation (as explained in Kpax paper by Dave Ritchie)
  typedef SBL::CSB::T_Canonize_conformation<Covalent_structure, Conformation>                                        Canonize_conformation;

  typedef typename Canonize_conformation::Canonized_segment                                                          Canonized_segment;


private:

  PolypeptideChain* m_chain;

public:

  T_Structure_builder_for_kpax(PolypeptideChain& chain) :
    m_chain(&chain)
  {};

public:

  template <class Structure, class InputIterator>
  void operator()(InputIterator begin, InputIterator end, Structure& structure)
  {
    while(begin != end)
      {
        if(this->has_CA(begin->atoms_begin(), begin->atoms_end()))
          {
            structure.push_back(*begin);
            this->add_canonized_segment(begin->atoms_begin(), begin->atoms_end(), structure);
          }
        begin++;
      }
  }

private:

  template <class InputIterator>
  bool has_CA(InputIterator begin, InputIterator end)
  {
    while(begin!=end)
      {
        if(begin->atom_name() == "CA")
          return true;
        begin++;
      }
    return false;
  };

  template <class InputIterator, class Structure>
  void add_canonized_segment(InputIterator begin, InputIterator end, Structure& structure)
  {
    Canonize_conformation op;
    while(begin != end)
      {
        if(begin->atom_name() == "CA")
          {
            Canonized_segment cs = op(this->m_chain->get_covalent_structure(), this->m_chain->get_conformation(), this->m_chain->get_particle_rep(*begin), 3, false);
            Canonized_segment va = op(this->m_chain->get_covalent_structure(), this->m_chain->get_conformation(), this->m_chain->get_particle_rep(*begin), 3, true);
            structure.back().set_segment(cs);
            structure.back().set_virtual_atoms(va);
          }
        begin++;
      }
  };
}; //end class T_Structure_builder_for_Kpax


template <class PolypeptideChain>
class T_Structure_builder_for_apurva
{

private:

  PolypeptideChain* m_chain;

public:

  T_Structure_builder_for_apurva(PolypeptideChain& chain) : m_chain(&chain) {};

  template <class InputIterator, class Structure>
  void operator()(InputIterator begin, InputIterator end, Structure& structure)
  {
    while(begin != end)
      {
        if(has_CA(begin->atoms_begin(), begin->atoms_end()))
          structure.push_back(*begin);
        begin++;
      }
  }

private:

  template <class InputIterator>
  bool has_CA(InputIterator begin, InputIterator end)
  {
    while(begin!=end)
      {
        if(begin->atom_name() == "CA")
          return true;
        begin++;
      }
    return false;
  };
};//end class T_Structure_builder_for_apurva

#endif
