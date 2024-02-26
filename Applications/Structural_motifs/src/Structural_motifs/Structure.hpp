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
#ifndef _STRUCTURE_HPP_
#define _STRUCTURE_HPP_

/**
   \file src/Structural_motifs/Structure.hpp

   \brief  Contains the definitions for residues and their containers in the context of the Rigid blocks algorithm.

*/

#include <boost/serialization/base_object.hpp>

#include <SBL/CSB/residue_to_one_letter_code.hpp>

#ifndef _CGAL_CARTESIAN_D_H_
#define _CGAL_CARTESIAN_D_H_
#include <CGAL/Cartesian_d.h>
#endif


//List of classes
template <class Residue>
class T_Alignment_residue;

template <class Alignment_residue>
class T_Structure_from_alignment_residue;

template <class Residue>
class T_Structure;

template <class Structure>
class T_Structure_builder;

  // --------------------------- Alignment residue (for Apurva) -------------------------------//

template <class Residue>
class T_Alignment_residue
{

public:

  typedef T_Alignment_residue<Residue> Self;

  typedef char Residue_name;

  typedef typename Residue::Atoms_iterator Atoms_iterator;

  typedef typename Residue::Chain::Model::System::Secondary_structure_element SSE;

  typedef typename Residue::Chain::Model::System::Secondary_structure_element::SSE_type SSE_Type;

  typedef typename CGAL::Cartesian<double>::Point_3 Point_3;


private:
    
  Residue* m_res;
  double   m_x;
  double   m_y;
  double   m_z;
  int      m_calpha_rank;
  double   m_score;
  static bool s_use_score; 

public:
    
  inline T_Alignment_residue(const Self& other)
    : m_res(other.m_res),
      m_x(other.m_x),
      m_y(other.m_y),
      m_z(other.m_z),
      m_calpha_rank(other.m_calpha_rank),
      m_score(other.m_score)
  {
  }
    
  inline T_Alignment_residue()
    : m_res(NULL),
      m_x(0),
      m_y(0),
      m_z(0),
      m_calpha_rank(-1),
      m_score(std::numeric_limits<double>::max())
  {
  }
    
  inline T_Alignment_residue(Residue& res)
    : m_res(&res),
      m_x(0),
      m_y(0),
      m_z(0),
      m_calpha_rank(-1),
      m_score(std::numeric_limits<double>::max())
  {
    this->set_coordinates(this->m_res->atoms_begin(), this->m_res->atoms_end());
  }

  inline ~T_Alignment_residue()
  {
    // if(this->m_res != NULL)
    //   delete this->m_res;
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

  inline Residue* residue(void) {return this->m_res;}
  inline const Residue* residue(void)const{return this->m_res;}

  //Accessors
  inline Residue_name get_name(void)const{return residue_to_one_letter_code(*this->m_res);}
  inline double x(void)const{return this->m_x;}
  inline double y(void)const{return this->m_y;}
  inline double z(void)const{return this->m_z;}
  inline unsigned residue_sequence_number(void)const{return this->m_res->residue_sequence_number(); }
  inline char chain_identifier(void)const{return this->m_res->chain_identifier(); }
  inline int get_calpha_rank() const { return m_calpha_rank; }
  inline double get_score() const {return m_score; }
  inline double get_filtration() const {if(this->s_use_score) return this->m_score; return this->m_calpha_rank; }
  inline std::string get_domain() const {return this->m_res->atoms_begin()->get_annotations().domain; }
  inline Point_3 get_coordinates() const {return Point_3(this->x(), this->y(), this->z()); }
  inline SSE_Type get_SSE_type(void)const{return this->m_res->sse_type(); }
  inline const SSE* get_SSE(void)const{return this->m_res->sse(); }

  //Modifiers
  inline void set_rank(int new_rank){m_calpha_rank = new_rank; };
  inline void set_score(double new_score){m_score = new_score; };
    
  Atoms_iterator atoms_begin(){return this->m_res->atoms_begin(); };

    
  Atoms_iterator atoms_end(){return this->m_res->atoms_end(); };


  template <class Viewer>
  inline static void Molecular_view(Viewer& viewer, Self& other)
  {
    for(Atoms_iterator a_it = other.residue()->atoms_begin();
        a_it != other.residue()->atoms_end();
        a_it++)
      SBL::IO::Molecular_view<Viewer, typename Residue::Atom>(viewer, *a_it);
    //SBL::IO::Molecular_view<Viewer, Residue>(viewer, *other.residue());
  }

  template <class Archive>
  inline void serialize(Archive& ar, const unsigned BOOST_PFTO int version)const
  {
    typename Residue::Atoms_iterator a_it;

    for(a_it = m_res->atoms_begin(); a_it != m_res->atoms_end(); a_it++)
      ar & boost::serialization::make_nvp("atom", *a_it);
  }

  static inline void use_scores() {s_use_score = true; }

};

template<class Residue>
bool T_Alignment_residue<Residue>::s_use_score = false; 


  //------------------------ Structure (for Apurva) ------------------------------------------//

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

  inline ~T_Structure_from_alignment_residue()
  {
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

  template <class Archive>
  void serialize(Archive& ar, const unsigned BOOST_PFTO int version)
  {
    boost::serialization::serialize(ar, boost::serialization::base_object<Base>(*this), version);
  }
};//end class T_Structure_from_aligment_residue

template <class Residue>
class T_Structure : public T_Structure_from_alignment_residue<T_Alignment_residue<Residue> >
{
public:

  typedef T_Structure<Residue>                                              Self;
 
  typedef T_Structure_from_alignment_residue<T_Alignment_residue<Residue> > Base;

public:

  T_Structure() : Base() {};

  template <class InputIterator>
  T_Structure(InputIterator begin, InputIterator end) : Base(begin, end) {};

  template <class Archive>
  void serialize(Archive& ar, const unsigned BOOST_PFTO int version)
  {
    boost::serialization::serialize(ar, boost::serialization::base_object<Base>(*this), version);
  }

};//end class T_Structure

namespace boost {
  namespace serialization {
    template <class Archive, class Alignment_residue>
    inline void serialize(Archive& ar,  T_Structure_from_alignment_residue<Alignment_residue>& p, typename boost::serialization::version_type flags)
    {
      boost::serialization::serialize(ar, boost::serialization::base_object<typename T_Structure_from_alignment_residue<Alignment_residue>::Base>(p), flags);
    }

    template<class Archive, class Residue>
    inline void serialize(Archive& ar,  T_Structure<Residue>& p, typename boost::serialization::version_type flags)
    {
      boost::serialization::serialize(ar, boost::serialization::base_object<typename T_Structure<Residue>::Base>(p), flags);
    }
  }//end namespace serialization
}//end namespace boost

template <class PolypeptideChain>
class T_Structure_builder
{

private:

  PolypeptideChain* m_chain;

public:

  T_Structure_builder(PolypeptideChain& chain) : m_chain(&chain) {};

  template <class InputIterator, class Structure>
  void operator()(InputIterator begin, InputIterator end, Structure& structure)
  {
    structure.initialize(begin, end);
  }
};//end class T_Structure_builder



#endif
