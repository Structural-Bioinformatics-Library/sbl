#ifndef _SPACE_FILLING_MODEL_SHELLING_DIAGRAM_SURFACE_ENCODING_PYMOL_WRITER_HPP_
#define _SPACE_FILLING_MODEL_SHELLING_DIAGRAM_SURFACE_ENCODING_PYMOL_WRITER_HPP_

/**
   \file Space_filling_model_shelling_diagram_surface_encoding_pymol_writer.hpp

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
class T_Space_filling_model_shelling_diagram_surface_encoding_pymol_writer;

/**
   \addPackageInternalComponent{Space_filling_model_shelling_diagram_surface_encoding,
     
   \class T_Space_filling_model_shelling_diagram_surface_encoding_pymol_writer
     
   \brief Writer for pymol scripts for representing the shellings.

   \tparam ParticleTraits Traits class defining the base representation of a particle.
   }     
*/
template <class ParticleTraits>
class T_Space_filling_model_shelling_diagram_surface_encoding_pymol_writer
{

public:

  typedef T_Space_filling_model_shelling_diagram_surface_encoding_pymol_writer<ParticleTraits>             Self;

  typedef typename ParticleTraits::FT              FT;

  struct Is_lower_pair
  {
    inline bool operator()(const std::pair<std::string, std::string>& a,
			   const std::pair<std::string, std::string>& b)const
    {
      return a.first < b.first or (a.first.compare(b.first) == 0 && a.second < b.second);
    }
  };
  
  //Preambule

public:

  static inline void print_preambule(std::ostream& out)
  {
  }

  static inline void print_new_radius_of_atom(const std::string& element, const std::string& atom_name, const FT& radius, std::ostream& out)
  {
    out << "select " << atom_name << element << ", name " << atom_name << " and element "  << element << std::endl;
    out << "disable "  << atom_name << element << std::endl;
    out << "alter " << atom_name << element << ", vdw=" << CGAL::to_double(radius) << std::endl;
    out << "delete " << atom_name << element << std::endl;
  }

  template <class InputIterator>
  static inline void print_new_radii_of_atoms(InputIterator begin, InputIterator end, const FT& added_radius, std::ostream& out)
  {
    std::map<std::pair<std::string, std::string>, FT, Is_lower_pair> name_to_radius;
    for(InputIterator it = begin; it != end; it++)
      if(!(*it)->is_fake())
	name_to_radius.insert(std::make_pair(std::make_pair((*it)->element(), (*it)->atom_name()), (*it)->radius()));

    for(typename std::map<std::pair<std::string, std::string>, FT, Is_lower_pair>::const_iterator 
	  it = name_to_radius.begin(); it != name_to_radius.end(); it++)
      Self::print_new_radius_of_atom(it->first.first, it->first.second, it->second + added_radius, out);

    out << "rebuild" << std::endl;
  }


  //Creating new molecules

public:

  static inline void print_new_molecule_from_pdb(const std::string& filename, std::ostream& out)
  {
    char* real_path = realpath(filename.c_str(), NULL);
    out << "load " << real_path << std::endl;
    delete real_path;
  }

  static inline void print_name_of_molecule(const std::string& molecule_name, std::ostream& out)
  {
  }

  //Colors

public:

  static inline const std::string& get_color_id(const std::string& color)
  {
    return color;
  }


  //Creating and Settings new representations

public:

  static inline void print_new_VDW_representation(const std::string& name, std::ostream& out)
  {
    out << "hide lines, " << name << std::endl;
    out << "show spheres, " << name << std::endl;
  }

  static inline void print_new_cartoon_representation(const std::string& name, std::ostream& out)
  {
    out << "hide lines, " << name << std::endl;
    out << "show cartoon, " << name << std::endl;
  }

  
  static inline void print_representation_color(const std::string& name, const std::string& color, std::ostream& out)
  {
    out << "color " << Self::get_color_id(color) << ", " << name << std::endl;
  }

  static inline void print_water_selection(const std::string& name, std::ostream& out)
  {
    out << "select " << name << "resn HOH" << std::endl;
    out << "disable " << name << std::endl;
  }

  static inline void print_chains_selection(const std::string& name, const std::string& chains, bool use_hydrogen, std::ostream& out)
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

  //from a range of atoms, make the selection for the current representation
  template <class InputIterator>
  static inline void print_atom_selection(const std::string& name, InputIterator begin, InputIterator end, std::ostream& out)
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


};//end class T_Space_filling_model_shelling_diagram_surface_encoding_pymol_writer

#endif

