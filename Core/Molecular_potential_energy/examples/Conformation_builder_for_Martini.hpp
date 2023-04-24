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

#ifndef _CONFORMATIONS_BUILDER_FOR_MARTINI_HPP_
#define _CONFORMATIONS_BUILDER_FOR_MARTINI_HPP_

/** \file examples/Molecular_potential_energy/Conformation_builder_for_Martini.hpp
   \brief Functor building a Martini coarse grain conformation based on a PDB file.
   \author Frederic Cazals and Tom Dreyfus
   \details 
   <b>Namespace</b>: None\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :

   \li ESBTL
*/

//cf https://www.researchgate.net/profile/Siewert_Marrink/publication/30496649_The_MARTINI_coarse-grained_force_field_Extension_to_proteins/links/00b4952ef59dd40935000000.pdf for the construction of the Martini coarse grain model

#include <SBL/Models/Conformation_traits.hpp>

template <class ConformationType, class CovalentStructure>
class T_Conformation_builder_for_Martini
{
public:
  typedef ConformationType Conformation;

  typedef typename SBL::Models::T_Conformation_traits<ConformationType>::FT                    FT;
  
  static std::vector<std::pair<std::string, std::string> > s_atom_names;
  
  inline T_Conformation_builder_for_Martini(void){}

private:

  template <class OutputIterator>
  std::string collect_atoms(const std::string& res_name, unsigned& pos, const ConformationType& C, OutputIterator out)
  {
    while(pos < s_atom_names.size() && s_atom_names[pos].first.compare(res_name) == 0)
      {
	std::vector<FT> coords(3, 0);
	coords[0] = C[3*pos];
	coords[1] = C[1+3*pos];
	coords[2] = C[2+3*pos];
	*out = std::make_pair(s_atom_names[pos].second, coords);
	pos++;
      }
    
    if(pos < s_atom_names.size())
      return s_atom_names[pos].first;
    else
      return res_name;
  }

  template <class InputIterator, class OutputIterator>
  OutputIterator make_average_position(InputIterator begin, InputIterator end, std::vector<std::string>& atom_names, OutputIterator out, bool including_names)
  {
    FT x = 0;
    FT y = 0;
    FT z = 0;
    unsigned n = 0;
    for(InputIterator it = begin; it != end; it++)
      {
	bool is_atom = false;
	for(unsigned i = 0; i < atom_names.size() && is_atom; i++)
	  is_atom = (it->first.compare(atom_names[i]) == 0);
	  
	if(is_atom == including_names)
	  {
	    x += it->second[0];
	    y += it->second[1];
	    z += it->second[2];
	    n++;
	  }
	if(n > 0)
	  {
	    *out = x/n; *out = y/n; *out = z/n;
	  }
      }
    return out;
  }

  template <class InputIterator, class OutputIterator>
  OutputIterator make_backbone(InputIterator begin, InputIterator end, OutputIterator out)
  {
    std::vector<std::string> atom_names(4, "N");
    atom_names[1] = "CA";
    atom_names[2] = "C";
    atom_names[3] = "O";
    return this->make_average_position(begin, end, atom_names, out, true);
  }

  template <class InputIterator, class OutputIterator>
  OutputIterator make_sidechain(const std::string& res_name, InputIterator begin, InputIterator end, OutputIterator out)
  {
    if(res_name.compare("ASN") == 0 || res_name.compare("GLN") == 0 ||
       res_name.compare("LEU") == 0 || res_name.compare("ILE") == 0 ||
       res_name.compare("VAL") == 0 || res_name.compare("PRO") == 0 ||
       res_name.compare("MET") == 0 || res_name.compare("CYS") == 0 ||
       res_name.compare("SER") == 0 || res_name.compare("THR") == 0 ||
       res_name.compare("ASP") == 0 || res_name.compare("GLU") == 0)
      {
	std::vector<std::string> atom_names(4, "N");
	atom_names[1] = "CA";
	atom_names[2] = "C";
	atom_names[3] = "O";
	return this->make_average_position(begin, end, atom_names, out, false);
      }
    
    if(res_name.compare("ARG") == 0)
      {
	std::vector<std::string> atom_names(4, "CB");
	atom_names[1] = "CG";
	atom_names[2] = "CD";
	atom_names[3] = "NE";
	out = this->make_average_position(begin, end, atom_names, out, true);
	atom_names.clear();atom_names.resize(3);
	atom_names[0] = "CZ";
	atom_names[1] = "NH1";
	atom_names[2] = "NH2";
	return this->make_average_position(begin, end, atom_names, out, true);
      }
	
    else if(res_name.compare("LYS") == 0)
      {
	std::vector<std::string> atom_names(3, "CB");
	atom_names[1] = "CG";
	atom_names[2] = "CD";
	out = this->make_average_position(begin, end, atom_names, out, true);
	atom_names.clear();atom_names.resize(2);
	atom_names[0] = "CE";
	atom_names[1] = "NZ";
	return this->make_average_position(begin, end, atom_names, out, true);
      }
    else if(res_name.compare("HIS") == 0)
      {
	std::vector<std::string> atom_names(2, "CB");
	atom_names[1] = "CG";
	out = this->make_average_position(begin, end, atom_names, out, true);
	atom_names.clear();atom_names.resize(2);
	atom_names[0] = "ND1";
	atom_names[1] = "CE1";
	out = this->make_average_position(begin, end, atom_names, out, true);
	atom_names.clear();atom_names.resize(2);
	atom_names[0] = "CD2";
	atom_names[1] = "NE2";
	return this->make_average_position(begin, end, atom_names, out, true);
      }
    else if(res_name.compare("PHE") == 0)
      {
	std::vector<std::string> atom_names(3, "CB");
	atom_names[1] = "CG";
	atom_names[2] = "CD1";
	out = this->make_average_position(begin, end, atom_names, out, true);
	atom_names.clear();atom_names.resize(2);
	atom_names[0] = "CD2";
	atom_names[1] = "CE2";
	out = this->make_average_position(begin, end, atom_names, out, true);
	atom_names.clear();atom_names.resize(2);
	atom_names[0] = "CE1";
	atom_names[1] = "CZ";
	return this->make_average_position(begin, end, atom_names, out, true);
      }
    else if(res_name.compare("TYR") == 0)
      {
	std::vector<std::string> atom_names(3, "CB");
	atom_names[1] = "CG";
	atom_names[2] = "CD1";
	out = this->make_average_position(begin, end, atom_names, out, true);
	atom_names.clear();atom_names.resize(2);
	atom_names[0] = "CD2";
	atom_names[1] = "CE2";
	out = this->make_average_position(begin, end, atom_names, out, true);
	atom_names.clear();atom_names.resize(3);
	atom_names[0] = "CE1";
	atom_names[1] = "CZ";
	atom_names[2] = "OH";
	return this->make_average_position(begin, end, atom_names, out, true);
      }
    else if(res_name.compare("TRP") == 0)
      {
	std::vector<std::string> atom_names(3, "CB");
	atom_names[1] = "CG";
	atom_names[2] = "CD2";
	out = this->make_average_position(begin, end, atom_names, out, true);
	atom_names.clear();atom_names.resize(3);
	atom_names[0] = "CD1";
	atom_names[1] = "NE1";
	atom_names[2] = "CE2";
	out = this->make_average_position(begin, end, atom_names, out, true);
	atom_names.clear();atom_names.resize(2);
	atom_names[0] = "CE3";
	atom_names[1] = "CZ2";
	out = this->make_average_position(begin, end, atom_names, out, true);
	atom_names.clear();atom_names.resize(2);
	atom_names[0] = "CE2";
	atom_names[1] = "CZ3";
	return this->make_average_position(begin, end, atom_names, out, true);
      }

    return out;
  }
  
public:
  
  
  template <class InputIterator>
  inline ConformationType operator()(std::size_t dimension, InputIterator begin, InputIterator end)
  {
    ConformationType C;
    SBL::Models::T_Conformation_traits<ConformationType>::build(dimension, begin, end, C);
    std::vector<FT> out;
    //From here, based on the atoms and their residue, build the pseudo atoms in Martini model
    std::string res_name = s_atom_names[0].first;
    unsigned i = 0;
    while(i < s_atom_names.size())
      {
	std::vector<std::pair<std::string, std::vector<FT> > > atoms;
	std::string next_res_name = this->collect_atoms(res_name, i, C, std::back_inserter(atoms));
	
	this->make_backbone(atoms.begin(), atoms.end(), std::back_inserter(out));
	this->make_sidechain(res_name, atoms.begin(), atoms.end(), std::back_inserter(out));
	
	res_name = next_res_name;
      }
    ConformationType c;
    SBL::Models::T_Conformation_traits<ConformationType>::build(out.size(), out.begin(), out.end(), c);
    return c;
  }

  static inline void set_atom_names(const CovalentStructure& S)
  {
    //The covalent structure here is the refined one, not the martini
    //one, so that we can map conformation coordinates to the covalent
    //structure
    for(typename CovalentStructure::Particles_iterator it = S.particles_begin(); it != S.particles_end(); it++)
      s_atom_names.push_back(std::make_pair(S.get_graph()[*it].res_name, S.get_graph()[*it].atom_name));
  }
    
};//end class T_Conformation_builder_for_Martini

template <class ConformationType, class CovalentStructure>
std::vector<std::pair<std::string, std::string> > T_Conformation_builder_for_Martini<ConformationType, CovalentStructure>::s_atom_names;

#endif
