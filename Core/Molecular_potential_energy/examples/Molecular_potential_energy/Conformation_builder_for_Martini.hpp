#pragma once

/** \file examples/Molecular_potential_energy/Conformation_builder_for_Martini.hpp
    \brief Functor building a Martini coarse grain conformation based on a PDB file.
    \author Frederic Cazals and Tom Dreyfus
    \details
    <b>Namespace</b>: None\n

    <b>Dependency level</b>: 0\n

    <b>Dependency list</b>: None\n
 
    <b>External Dependency list</b> :

*/

//cf https://www.researchgate.net/profile/Siewert_Marrink/publication/30496649_The_MARTINI_coarse-grained_force_field_Extension_to_proteins/links/00b4952ef59dd40935000000.pdf for the construction of the Martini coarse grain model

#include <SBL/CSB/Conformation_traits.hpp>

template <class ConformationType, class Covalent_structure_>
class T_Conformation_builder_for_Martini
{
public:
  typedef ConformationType Conformation;
  typedef Covalent_structure_ Covalent_structure;

  typedef typename SBL::CSB::T_Conformation_traits<ConformationType>::FT                    FT;

  static Covalent_structure s_full_covalent_structure;

  inline T_Conformation_builder_for_Martini(void){}

private:

  template <class InputIterator, class OutputIterator>
  OutputIterator make_average_position(InputIterator begin, InputIterator end, std::vector<std::string>& atom_names, OutputIterator out, bool including_names)
  {
    FT x = 0;
    FT y = 0;
    FT z = 0;
    unsigned n = 0;
    for (InputIterator it = begin; it != end; it++) {
      bool is_atom = false;
      // Check whether it (iteraotr) is among atom_names
      for (unsigned i = 0; (i < atom_names.size()) && !is_atom; i++) {
        is_atom = (it->first == atom_names[i]);
      }

      // If so, its coordinates are itegrated to the average position calculus
      if (is_atom == including_names) {
        x += it->second[0];
        y += it->second[1];
        z += it->second[2];
        n++;
      }
    }

    if (n > 0) {
      *out = x/n; *out = y/n; *out = z/n;
    }
    return out;
  }

  template <class InputIterator, class OutputIterator>
  OutputIterator make_backbone_unit(InputIterator begin, InputIterator end, OutputIterator out)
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
    // Iterates over the embedded particles of the full mcs to retrieve their positions and to which residue they belong
    std::set<std::pair<int, std::string>> residues;
    std::vector<std::pair<int, typename Covalent_structure_::Particle_rep>> atoms;
    const auto& full_graph = s_full_covalent_structure.get_graph();
    for(typename Covalent_structure::Particles_iterator it = s_full_covalent_structure.particles_begin(true); it != s_full_covalent_structure.particles_end(true); it++) {
      residues.insert(std::make_pair(full_graph[*it].res_id, full_graph[*it].res_name));
      atoms.push_back(std::make_pair(full_graph[*it].res_id, (*it)));
    }

    ConformationType C;
    // Default construction of the Conformation with all coordinates of all embedded atoms
    SBL::CSB::T_Conformation_traits<ConformationType>::build(dimension, begin, end, C);

    // Conformation storing the coordinates of the embedded particles in the MCS of the Martini model
    std::vector<FT> out;

    // HYPOTHESIS: the residues are built in the same order for the Martini model as for the classical protein model
    // TOIMPROVE: (nb residues x nb_atoms) when it could be at max (nb_residues x nb_atoms_per_residue)
    for(auto& r : residues) {
      std::vector<std::pair<std::string, std::vector<FT>>> r_atoms;
      // Retrieve the atoms of the residue r
      for (auto& a : atoms) {
        if (a.first == r.first) {
          typename Covalent_structure::Particle_rep p = a.second;
          std::vector<FT> coords(3, 0);
          coords[0] = s_full_covalent_structure.get_x(C, p);
          coords[1] = s_full_covalent_structure.get_y(C, p);
          coords[2] = s_full_covalent_structure.get_z(C, p);
          r_atoms.push_back(std::make_pair(full_graph[p].atom_name, coords));
        }
      }
      this->make_backbone_unit(r_atoms.begin(), r_atoms.end(), std::back_inserter(out));
      this->make_sidechain(r.second, r_atoms.begin(), r_atoms.end(), std::back_inserter(out));
    }

    ConformationType c;
    SBL::CSB::T_Conformation_traits<ConformationType>::build(out.size(), out.begin(), out.end(), c);
    return c;
  }

  static inline void set_full_covalent_structure(const Covalent_structure& S) {
    s_full_covalent_structure = S;
  }
    
};//end class T_Conformation_builder_for_Martini

template <class ConformationType, class Covalent_structure_>
Covalent_structure_
T_Conformation_builder_for_Martini<ConformationType, Covalent_structure_>::s_full_covalent_structure;
