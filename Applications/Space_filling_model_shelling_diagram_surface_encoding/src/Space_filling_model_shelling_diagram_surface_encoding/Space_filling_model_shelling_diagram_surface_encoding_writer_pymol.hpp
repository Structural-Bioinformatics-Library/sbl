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
// Author(s)     : Frédéric Cazals <frederic.cazals@inria.fr>
//                 Tom Dreyfus <tom.dreyfus@inria.fr>
//                
//                
#ifndef _SPACE_FILLING_MODEL_SHELLING_DIAGRAM_SURFACE_ENCODING_WRITER_PYMOL_HPP_
#define _SPACE_FILLING_MODEL_SHELLING_DIAGRAM_SURFACE_ENCODING_WRITER_PYMOL_HPP_

//! \cond INTERNAL_PUBLIC_METHODS

/**
   \file Space_filling_model_shelling_diagram_surface_encoding_writer_pymol.hpp

   \brief Writer for pymol scripts for representing the shellings.

   \author Tom Dreyfus

 */

#ifndef _STL_STDLIB_H_
#define _STL_STDLIB_H_
#include <stdlib.h>
#endif

#ifndef _STL_IOSTREAM_
#define _STL_IOSTREAM_
#include <iostream>
#endif

#ifndef _STL_FSTREAM_
#define _STL_FSTREAM_
#include <fstream>
#endif

#ifndef PATH_MAX
#define PATH_MAX 2000
#endif

//List of classes
template <class ParticleTraits>
class T_Space_filling_model_shelling_diagram_surface_encoding_writer_pymol;

/**
   \sbl_add_package_internal_class{Space_filling_model_shelling_diagram_surface_encoding,
     
   \class T_Space_filling_model_shelling_diagram_surface_encoding_writer_pymol
     
   \brief Writer for pymol scripts for representing the shellings.

   \tparam ParticleTraits Traits class defining the base representation of a particle.
   }     
*/
template <class ParticleTraits>
class T_Space_filling_model_shelling_diagram_surface_encoding_writer_pymol
{

  //Types

public:

  typedef T_Space_filling_model_shelling_diagram_surface_encoding_writer_pymol<ParticleTraits>             Self;

  //! Number type used for representing the coordinates of a particle.
  typedef typename ParticleTraits::FT              FT;

  struct Is_less_pair;
  
  //! \name Methods
  //! @{

public:

  //! Do nothing (no preambule).
  static inline void print_preambule(std::ostream& out);

  //! Add the input radius to the atoms of input element and input name.
  static inline void print_new_radius_of_atom(const std::string& element, const std::string& atom_name, const FT& radius, std::ostream& out);

  //! Add the input radius in the visualisation to all the atoms defined in the input range.
  template <class InputIterator>
  static inline void print_new_radii_of_atoms(InputIterator begin, InputIterator end, const FT& added_radius, std::ostream& out);

  //! Select the PDB file containing the input molecule.
  static inline void print_new_molecule_from_pdb(const std::string& filename, std::ostream& out);

  //! Do nothing.
  static inline void print_name_of_molecule(const std::string& molecule_name, std::ostream& out);

  //! Return the color id of the input color.
  static inline const std::string& get_color_id(const std::string& color);

  //! Select VDW balls for the current representation.
  static inline void print_new_VDW_representation(const std::string& name, std::ostream& out);

  //! Select new cartoon for the current representation.
  static inline void print_new_cartoon_representation(const std::string& name, std::ostream& out);
  
  //! Select the color of the current representation.
  static inline void print_representation_color(const std::string& name, const std::string& color, std::ostream& out);

  //! Select the water molecules for the current representation.
  static inline void print_water_selection(const std::string& name, std::ostream& out);

  //! From a set chains, make the selection for the current representation.
  static inline void print_chains_selection(const std::string& name, const std::string& chains, bool use_hydrogen, std::ostream& out);

  //! From a range of atoms, make the selection for the current representation.
  template <class InputIterator>
  static inline void print_atom_selection(const std::string& name, InputIterator begin, InputIterator end, std::ostream& out);

  //! @}

};//end class T_Space_filling_model_shelling_diagram_surface_encoding_writer_pymol


//Implementation

//! Less operator for a pair of particles.
template <class ParticleTraits>
struct T_Space_filling_model_shelling_diagram_surface_encoding_writer_pymol<ParticleTraits>::
Is_less_pair
{
  inline bool operator()(const std::pair<std::string, std::string>& a,
			 const std::pair<std::string, std::string>& b)const
  {
    return a.first < b.first or (a.first.compare(b.first) == 0 && a.second < b.second);
  }
};
  
template <class ParticleTraits>
void T_Space_filling_model_shelling_diagram_surface_encoding_writer_pymol<ParticleTraits>::
print_preambule(std::ostream& out)
{
}

template <class ParticleTraits>
void T_Space_filling_model_shelling_diagram_surface_encoding_writer_pymol<ParticleTraits>::
print_new_radius_of_atom(const std::string& element, const std::string& atom_name, const FT& radius, std::ostream& out)
{
  out << "select " << atom_name << element << ", name " << atom_name << " and element "  << element << std::endl;
  out << "disable "  << atom_name << element << std::endl;
  out << "alter " << atom_name << element << ", vdw=" << CGAL::to_double(radius) << std::endl;
  out << "delete " << atom_name << element << std::endl;
}

template <class ParticleTraits>
template <class InputIterator>
void T_Space_filling_model_shelling_diagram_surface_encoding_writer_pymol<ParticleTraits>::
print_new_radii_of_atoms(InputIterator begin, InputIterator end, const FT& added_radius, std::ostream& out)
{
  std::map<std::pair<std::string, std::string>, FT, Is_less_pair> name_to_radius;
  for(InputIterator it = begin; it != end; it++)
    if(!(*it)->is_fake())
      name_to_radius.insert(std::make_pair(std::make_pair((*it)->element(), (*it)->atom_name()), (*it)->radius()));

  for(typename std::map<std::pair<std::string, std::string>, FT, Is_less_pair>::const_iterator 
	it = name_to_radius.begin(); it != name_to_radius.end(); it++)
    Self::print_new_radius_of_atom(it->first.first, it->first.second, it->second + added_radius, out);

  out << "rebuild" << std::endl;
}

template <class ParticleTraits>
void T_Space_filling_model_shelling_diagram_surface_encoding_writer_pymol<ParticleTraits>::
print_new_molecule_from_pdb(const std::string& filename, std::ostream& out)
{
  char* real_path = realpath(filename.c_str(), NULL);
  out << "load " << real_path << std::endl;
  delete real_path;
}

template <class ParticleTraits>
void T_Space_filling_model_shelling_diagram_surface_encoding_writer_pymol<ParticleTraits>::
print_name_of_molecule(const std::string& molecule_name, std::ostream& out)
{
}

template <class ParticleTraits>
const std::string& T_Space_filling_model_shelling_diagram_surface_encoding_writer_pymol<ParticleTraits>::
get_color_id(const std::string& color)
{
  return color;
}

template <class ParticleTraits>
void T_Space_filling_model_shelling_diagram_surface_encoding_writer_pymol<ParticleTraits>::
print_new_VDW_representation(const std::string& name, std::ostream& out)
{
  out << "hide lines, " << name << std::endl;
  out << "show spheres, " << name << std::endl;
}

template <class ParticleTraits>
void T_Space_filling_model_shelling_diagram_surface_encoding_writer_pymol<ParticleTraits>::
print_new_cartoon_representation(const std::string& name, std::ostream& out)
{
  out << "hide lines, " << name << std::endl;
  out << "show cartoon, " << name << std::endl;
}

template <class ParticleTraits>
void T_Space_filling_model_shelling_diagram_surface_encoding_writer_pymol<ParticleTraits>::
print_representation_color(const std::string& name, const std::string& color, std::ostream& out)
{
  out << "color " << Self::get_color_id(color) << ", " << name << std::endl;
}

template <class ParticleTraits>
void T_Space_filling_model_shelling_diagram_surface_encoding_writer_pymol<ParticleTraits>::
print_water_selection(const std::string& name, std::ostream& out)
{
  out << "select " << name << "resn HOH" << std::endl;
  out << "disable " << name << std::endl;
}

template <class ParticleTraits>
void T_Space_filling_model_shelling_diagram_surface_encoding_writer_pymol<ParticleTraits>::
print_chains_selection(const std::string& name, const std::string& chains, bool use_hydrogen, std::ostream& out)
{
  out << "select " << name << ", (chain " << chains.at(0);
  for(unsigned i = 1; i < chains.size(); i++)
    out << " or chain " << chains.at(i);
  out << ") and not resn HOH";
  if(!use_hydrogen)
    out << " and not hydrogen";
  out << std::endl;
  out << "disable " << name << std::endl;
}

template <class ParticleTraits>
template <class InputIterator>
void T_Space_filling_model_shelling_diagram_surface_encoding_writer_pymol<ParticleTraits>::
print_atom_selection(const std::string& name, InputIterator begin, InputIterator end, std::ostream& out)
{
  if(begin == end)
    return;
  InputIterator it = begin; 
  out << "select " << name << ", id " << (*it)->atom_serial_number();
  it++;
  for(; it != end; it++)
    out << " or id " << (*it)->atom_serial_number();
  out << std::endl;
  out << "disable " << name << std::endl;
}
//! \endcond

#endif

