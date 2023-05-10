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
#ifndef _STRUCTURE_FOR_APURVA_HPP_
#define _STRUCTURE_FOR_APURVA_HPP_

/**
   \file src/Molecular_distances_flexible/Structure_for_apurva.hpp

   \brief  Contains the definitions for residues and their containers in the context of the Local structural comparison application.

*/

#include <boost/serialization/base_object.hpp>

#include <SBL/CSB/residue_to_one_letter_code.hpp>

#include <SBL/IO/ESBTL_residue_view.hpp>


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

template <class PolypeptideChain>
class T_Structure_builder;

  // --------------------------- Alignment residue -------------------------------//

template <class Residue>
class T_Alignment_residue
{

public:

  typedef T_Alignment_residue<Residue>                                                             Self;

  typedef char                                                                                     Residue_name;

  typedef typename Residue::Atoms_iterator                                                         Atoms_iterator;

  typedef typename Residue::Chain::Model::System::Secondary_structure_element::SSE_type            SSE_Type;

  enum Atom_mode {CA, BACKBONE, HEAVY, ALL};

private:

  //A pointer to the original residue
  const Residue* m_res;

  // The coordinates of its CA carbon
  double   m_x;
  double   m_y;
  double   m_z;

public:

  inline T_Alignment_residue(const Self& other)
    : m_res(other.m_res),
      m_x(other.m_x),
      m_y(other.m_y),
      m_z(other.m_z)
  {
  }

  inline T_Alignment_residue()
    : m_res(NULL),
      m_x(0),
      m_y(0),
      m_z(0)
  {
  }

  inline T_Alignment_residue(const Residue& res)
    : m_res(&res),
      m_x(0),
      m_y(0),
      m_z(0)
  {
    this->set_coordinates(this->m_res->atoms_begin(), this->m_res->atoms_end());
  }


  //get the correct set of atoms depending on the specified atom mode
  template <class OutputIterator>
  inline void get_comparison_atoms(unsigned atom_mode, OutputIterator out) const
  {
    Atom_mode mode = static_cast<Atom_mode>(atom_mode);
    if(mode == Atom_mode::CA)
      {
        *out = this->m_x;
        *out = this->m_y;
        *out = this->m_z;
      }
    else if (mode == Atom_mode::BACKBONE)
      {
        for(typename Residue::Atoms_const_iterator a_it = this->m_res->atoms_begin();
            a_it != this->m_res->atoms_end();
            a_it++)
          {
            if((a_it->atom_name().compare("CA") == 0) ||
               (a_it->atom_name().compare("C") == 0) ||
               (a_it->atom_name().compare("N") == 0))
              {
                *out = a_it->x();
                *out = a_it->y();
                *out = a_it->z();
              }
          }
      }
    else if (mode == Atom_mode::HEAVY)
      {
        for(typename Residue::Atoms_const_iterator a_it = this->m_res->atoms_begin();
            a_it != this->m_res->atoms_end();
            a_it++)
          {
            //do not load hydrogens
            if(a_it->element().compare("H") == 0) continue;
            *out = a_it->x();
            *out = a_it->y();
            *out = a_it->z();
          }
      }
    else if (mode == Atom_mode::ALL)
      {
        for(typename Residue::Atoms_const_iterator a_it = this->m_res->atoms_begin();
            a_it != this->m_res->atoms_end();
            a_it++)
          {
            *out = a_it->x();
            *out = a_it->y();
            *out = a_it->z();
          }
      }
    else
      {
        std::cerr << "Error: unrecognized atom mode..." << std::endl;
        std::exit(0);
      }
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

  //Accessors
  inline Residue_name get_name(void)const{return residue_to_one_letter_code(*this->m_res);}
  inline double x(void)const{return this->m_x;}
  inline double y(void)const{return this->m_y;}
  inline double z(void)const{return this->m_z;}
  inline unsigned residue_sequence_number(void)const{return this->m_res->residue_sequence_number(); }
  inline std::string residue_name(void)const{return this->m_res->residue_name(); }

  //inline Residue* residue(void){return this->m_res; }
  inline const Residue* residue(void)const{return this->m_res; }

  inline SSE_Type get_SSE_type(void)const{return this->m_res->sse_type(); };

  inline Atoms_iterator atoms_begin(){return this->m_res->atoms_begin(); };
  inline Atoms_iterator atoms_end(){return this->m_res->atoms_end(); };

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

  //------------------------ Structure  -----------------------------------------//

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

template <class Residue>
class T_Structure : public T_Structure_from_alignment_residue<T_Alignment_residue<Residue> > 
{

public:

  typedef T_Structure<Residue>                                                                 Self;
 
  typedef T_Structure_from_alignment_residue<T_Alignment_residue<Residue> >                    Base;

  typedef typename Base::Alignment_unit                                                        Alignment_residue;

  typedef typename Alignment_residue::Atom_mode                                                Atom_mode;

public:

  T_Structure() : Base() {};

  template <class InputIterator> 
  T_Structure(InputIterator begin, InputIterator end) : Base(begin, end) {};

  template <class Archive>
  void serialize(Archive& ar, const unsigned BOOST_PFTO int version)
  {
    boost::serialization::serialize(ar, boost::serialization::base_object<Base>(*this), version);
  }

  void push_back(const Residue& r)
  {
    Base::push_back(r);
  }

  void push_back(const Alignment_residue& r)
  {
    Base::push_back(r);
  }

};//end class T_Structure


template <class PolypeptideChain>
class T_Structure_builder
{

private:

  const PolypeptideChain* m_chain;

public:

  T_Structure_builder(const PolypeptideChain& chain) : m_chain(&chain) {};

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
};//end class T_Structure_builder

#endif
