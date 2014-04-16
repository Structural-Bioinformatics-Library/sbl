#ifndef _SPACE_FILLING_MODEL_SHELLING_DIAGRAM_SURFACE_ENCODING_VMD_WRITER_HPP_
#define _SPACE_FILLING_MODEL_SHELLING_DIAGRAM_SURFACE_ENCODING_VMD_WRITER_HPP_

/**
   \file Space_filling_model_shelling_diagram_surface_encoding_vmd_writer.hpp

   \brief Writer for VMD visualization states for representing the shellings.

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
class T_Space_filling_model_shelling_diagram_surface_encoding_vmd_writer;

/**
   \addPackageInternalComponent{Space_filling_model_shelling_diagram_surface_encoding,
     
   \class T_Space_filling_model_shelling_diagram_surface_encoding_vmd_writer
     
   \brief Writer for VMD visualization states for representing the shellings.

   \tparam ParticleTraits Traits class defining the base representation of a particle.
   }     
*/
template <class ParticleTraits>
class T_Space_filling_model_shelling_diagram_surface_encoding_vmd_writer
{

public:

  typedef T_Space_filling_model_shelling_diagram_surface_encoding_vmd_writer<ParticleTraits>             Self;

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
    out << "#!/usr/local/bin/vmd" << std::endl;
  }

  static inline void print_new_radius_of_atom(const std::string& element, const std::string& atom_name, const FT& radius, std::ostream& out)
  {
    out << "set sel [atomselect top \"name " << atom_name << " and element "  << element << "\"]" << std::endl << "$sel set radius " << CGAL::to_double(radius) << std::endl;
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
  }


  //Creating new molecules

public:

  static inline void print_new_molecule_from_pdb(const std::string& filename, std::ostream& out)
  {
    char* real_path = realpath(filename.c_str(), NULL);
    out << "mol new " << real_path << " type pdb first 0 last -1 step 1 filebonds 1 autobonds 1" << std::endl;
    out << "mol delrep 0 top" << std::endl;
    delete real_path;
  }

  static inline void print_name_of_molecule(const std::string& molecule_name, std::ostream& out)
  {
    out << "mol rename top {" << molecule_name << "}" << std::endl;
  }

  //Colors

public:

  static inline unsigned get_color_id(const std::string& color)
  {
    if(color.compare("blue") == 0)
      return 0;
    else if(color.compare("red") == 0)
      return 1;
    else if(color.compare("gray") == 0)
      return 2;
    else if(color.compare("orange") == 0)
      return 3;
    else if(color.compare("yellow") == 0)
      return 4;
    else if(color.compare("tan") == 0)
      return 5;
    else if(color.compare("silver") == 0)
      return 6;
    else if(color.compare("green") == 0)
      return 7;
    else if(color.compare("white") == 0)
      return 8;
    else if(color.compare("pink") == 0)
      return 9;
    else if(color.compare("cyan") == 0)
      return 10;
    else if(color.compare("purple") == 0)
      return 11;
    else if(color.compare("lime") == 0)
      return 12;
    else if(color.compare("mauve") == 0)
      return 13;
    else if(color.compare("ochre") == 0)
      return 14;
    else if(color.compare("iceblue") == 0)
      return 15;
    else if(color.compare("black") == 0)
      return 16;
    else if(color.compare("yellow2") == 0)
      return 17;
    else if(color.compare("yellow3") == 0)
      return 18;
    else if(color.compare("green2") == 0)
      return 19;
    else if(color.compare("green3") == 0)
      return 20;
    else if(color.compare("cyan2") == 0)
      return 21;
    else if(color.compare("cyan3") == 0)
      return 22;
    else if(color.compare("blue2") == 0)
      return 23;
    else if(color.compare("blue3") == 0)
      return 24;
    else if(color.compare("violet") == 0)
      return 25;
    else if(color.compare("violet2") == 0)
      return 26;
    else if(color.compare("magenta") == 0)
      return 27;
    else if(color.compare("magenta2") == 0)
      return 28;
    else if(color.compare("red2") == 0)
      return 29;
    else if(color.compare("red3") == 0)
      return 30;
    else if(color.compare("orange2") == 0)
      return 31;
    else if(color.compare("orange3") == 0)
      return 32;
    else
      return 0;
  }


  //Creating and Settings new representations

public:

  static inline void print_new_VDW_representation(std::ostream& out)
  {
    out << "mol representation VDW 1.000000 12.000000" << std::endl;
  }

  static inline void print_new_cartoon_representation(std::ostream& out)
  {
    out << "mol representation NewCartoon" << std::endl;
  }

  static inline void add_new_representation(std::ostream& out)
  {
    out << "mol addrep top" << std::endl;
  }

  
  static inline void print_representation_color(const std::string& color, std::ostream& out)
  {
    out << "mol color ColorID \"" << Self::get_color_id(color) << "\"" << std::endl;
  }

  static inline void print_water_selection(std::ostream& out)
  {
    out << "mol selection  water" << std::endl;
  }

  static inline void print_chains_selection(const std::string& chains, bool use_hydrogen, std::ostream& out)
  {
    out << "mol selection  { chain";
    for(unsigned i = 0; i < chains.size(); i++)
      out << " " << chains.at(i);
    out << " and not water";
    if(!use_hydrogen)
      out << " and not hydrogen";
    out << " }" << std::endl;
  }

  //from a range of atoms, make the selection for the current representation
  template <class InputIterator>
  static inline void print_atom_selection(InputIterator begin, InputIterator end, std::ostream& out)
  {
    if(begin == end)
      return;
    InputIterator it = begin; 
    out << "mol selection  { (chain " << (*it)->chain_identifier() << " and resid " << (*it)->residue_sequence_number() << " and name " << (*it)->atom_name() << ")";
    it++;
    for(; it != end; it++)
      out << " or (chain " << (*it)->chain_identifier() << " and resid " << (*it)->residue_sequence_number() << " and name " << (*it)->atom_name() << ")";
    out << " }" << std::endl;
  }


};//end class T_Space_filling_model_shelling_diagram_surface_encoding_vmd_writer

#endif

