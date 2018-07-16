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
// Contact       : sbl-contact@inria.fr
//                
//

#ifndef _SBL_CSB_PARTICLE_INFO_FOR_PROTEINS_HPP_
#define _SBL_CSB_PARTICLE_INFO_FOR_PROTEINS_HPP_

/**
   \file Particle_info_for_proteins.hpp
   \brief Particle Info specialized for the covalent structure of proteins
   \author Frederic Cazals and Tom Dreyfus
   \details
   <b>Namespace</b>: CSB\n

   <b>Dependency level</b>: 1\n
 
   <b>Dependency list</b> : 


   <b>External Dependency list</b> : 

   \li CGAL

   \li Boost
*/

#ifndef _SBL_CSB_MOLECULAR_COVALENT_STRUCTURE_HPP_
#include <SBL/CSB/Molecular_covalent_structure.hpp>
#endif

#ifndef _SBL_MODELS_CONFORMATION_TRAITS_HPP_
#include <SBL/Models/Conformation_traits.hpp>
#endif

namespace SBL
{

  namespace CSB
  {
    //List of classes
    template <class ParticleTraits> struct T_Particle_info_for_proteins;
    
    /**
       \sbl_add_package_main_class{Molecular_covalent_structure, T_Particle_info_for_proteins,
       Information on the particle to attach to the vertices of the covalent structure when using it with force fields.,

       \details Information on the particle to attach to the vertices of the covalent structure when using it with force fields.

       \tparam ParticleTraits Traits class defining the particle type\, as defined in \sbl_ref_package{ParticleTraits}
       }
    */
    template<class ParticleTraits>
    struct T_Particle_info_for_proteins
    {    
      typename ParticleTraits::Particle_type*       atom;
      int                                           res_id;
      char                                          ins_code;
      std::string                                   res_name;
      std::string                                   atom_name;
      char                                          chain_id;
    };//end struct T_Particle_info_for_proteins

    template<class ParticleTraits>
    class T_Particle_info_traits<T_Particle_info_for_proteins<ParticleTraits> >
    {

    public:

      typedef T_Particle_info_traits<T_Particle_info_for_proteins<ParticleTraits> > Self;

      typedef ParticleTraits                                                        Particle_traits;
      
      typedef T_Particle_info_for_proteins<ParticleTraits>                          Particle_info;

      typedef typename ParticleTraits::Particle_type                                Atom_type;

    public :

      inline static int residue_sequence_number(const Particle_info& p){return p.res_id;}

      inline static char insertion_code(const Particle_info& p){return p.ins_code;}

      inline static std::string residue_name(const Particle_info& p){return p.res_name;}

      inline static std::string atom_name(const Particle_info& p){return p.atom_name;}
      
      inline static char chain_identifier(const Particle_info& p){return p.chain_id;}

      //Functors
      
    public:

      //Less operator for the map from info to vertices
      class Less
      {

      public:
	inline bool operator()(const Particle_info& p, const Particle_info& q)const
	{
	  if(Self::chain_identifier(p) < Self::chain_identifier(q))
	    return true;
	  if(Self::chain_identifier(p) > Self::chain_identifier(q))
	    return false;
	  if(Self::residue_sequence_number(p) < Self::residue_sequence_number(q))
	    return true;
	  if(Self::residue_sequence_number(p) > Self::residue_sequence_number(q))
	    return false;
	  if(Self::insertion_code(p) < Self::insertion_code(q))
	    return true;
	  if(Self::insertion_code(p) > Self::insertion_code(q))
	    return false;
	  return Self::atom_name(p) < Self::atom_name(q);
	}

      };//end class Less
    
      class Builder
      {
      public:

	template <class CovalentStructure>
	inline Particle_info operator()(const CovalentStructure& S, char chain_id, int res_id, const std::string& res_name, const std::string& atom_name, int ter = 0)const
	{
	  Particle_info info;
	  info.chain_id = chain_id;
	  info.res_id = res_id;
	  info.ins_code = ' ';
	  info.atom_name = atom_name;
	  info.res_name = res_name;
	  if(ter > 0)
	    info.res_name = "N" + info.res_name;
	  else if(ter < 0)
	    info.res_name = "C" + info.res_name;
	  return info;
	}

	template <class CovalentStructure>
	inline Particle_info operator()(const CovalentStructure& S, char chain_id, int res_id, char ins_code, const std::string& res_name, const std::string& atom_name, int ter = 0)const
	{
	  Particle_info info;
	  info.chain_id = chain_id;
	  info.res_id = res_id;
	  info.ins_code = ins_code;
	  info.atom_name = atom_name;
	  info.res_name = res_name;
	  if(ter > 0)
	    info.res_name = "N" + info.res_name;
	  else if(ter < 0)
	    info.res_name = "C" + info.res_name;
	  return info;
	}

	template <class CovalentStructure>
	inline Particle_info operator()(const CovalentStructure& S, Atom_type& a, const std::string& atom_name, int ter = 0)const
	{
	  Particle_info info;
	  info.atom = &a;
	  info.chain_id = a.residue().chain().chain_identifier();
	  info.res_id = a.residue().residue_sequence_number();
	  info.ins_code = a.residue().insertion_code();
	  auto it = a.residue().chain().residues_begin();
	  int nb = std::distance(a.residue().chain().residues_begin(),
				 a.residue().chain().residues_end());
	  std::advance(it, nb-1);
	  //If residue is the first, set "N" + res_name.
	  if(ter > 0)
	    info.res_name = "N" + a.residue().residue_name();
	  //If residue is the last, set "C" + res_name.
	  else if(ter < 0)
	    info.res_name = "C" + a.residue().residue_name();
	  //Otherwise set res_name.
	  else
	    info.res_name = a.residue().residue_name();

	  info.atom_name = atom_name;
	  return info;
	}
      };//end class Builder
      
    
      class Printer
      {
      public :
	inline void operator()(std::ostream& out, const Particle_info& info)const
	{
	  out << info.res_name << "-" << info.atom_name;
	}    
	inline std::string make_name(const std::string& res_name, const std::string& atom_name)const
	{
	}      
      };//end class Printer
    
      class Finder
      {
      public :

	template <class CovalentStructure>
	inline std::pair<bool, typename CovalentStructure::Particle_rep> operator()(const CovalentStructure& S, char chain_id, int res_id, std::string atom_name = "CA")const
	{
	  Particle_info info;
	  info.res_id = res_id;
	  info.ins_code = ' ';
	  //If atom is XHH3, then converts it to HH3X :
	  info.atom_name = atom_name;
	  info.atom_name = Aliases()(info.atom_name);
	  info.chain_id = chain_id;
	  return S.find_particle(info);
	}

	template <class CovalentStructure>
	inline std::pair<bool, typename CovalentStructure::Particle_rep> operator()(const CovalentStructure& S, char chain_id, int res_id, char ins_code, std::string atom_name = "CA")const
	{
	  Particle_info info;
	  info.res_id = res_id;
	  info.ins_code = ins_code;
	  //If atom is XHH3, then converts it to HH3X :
	  info.atom_name = atom_name;
	  info.atom_name = Aliases()(info.atom_name);
	  info.chain_id = chain_id;
	  return S.find_particle(info);
	}
	
      };//end class Finder
    
      class Aliases
      {
      private:
	static std::unordered_map<std::string, std::string>   aliases;
      public :
	
	inline const std::string& operator()(const std::string& name)const
	{
	  if(Aliases::aliases.find(name) == Aliases::aliases.end())
	    return name;
	  else
	    return aliases.find(name)->second;
	}
	
      };//end class Aliases

      class To_PDB
      {
      public :
	template <class Conformation, class CovalentStructure>
	void operator()(const CovalentStructure& S, const Conformation& C, typename CovalentStructure::Particle_rep p, std::ostream& out)const
	{
	  typename SBL::Models::T_Conformation_traits<Conformation>::FT x = S.get_x(C, p);
	  typename SBL::Models::T_Conformation_traits<Conformation>::FT y = S.get_y(C, p);
	  typename SBL::Models::T_Conformation_traits<Conformation>::FT z = S.get_z(C, p);
	  typename SBL::Models::T_Conformation_traits<Conformation>::FT oldx = S.get_graph()[p].atom->x();
	  typename SBL::Models::T_Conformation_traits<Conformation>::FT oldy = S.get_graph()[p].atom->y();
	  typename SBL::Models::T_Conformation_traits<Conformation>::FT oldz = S.get_graph()[p].atom->z();
	  const_cast<typename SBL::Models::T_Conformation_traits<Conformation>::FT&>(S.get_graph()[p].atom->x()) = x;
	  const_cast<typename SBL::Models::T_Conformation_traits<Conformation>::FT&>(S.get_graph()[p].atom->y()) = y;
	  const_cast<typename SBL::Models::T_Conformation_traits<Conformation>::FT&>(S.get_graph()[p].atom->z()) = z;
	  out << ESBTL::PDB::get_atom_pdb_format(*S.get_graph()[p].atom) << std::endl;
	  const_cast<typename SBL::Models::T_Conformation_traits<Conformation>::FT&>(S.get_graph()[p].atom->x()) = oldx;
	  const_cast<typename SBL::Models::T_Conformation_traits<Conformation>::FT&>(S.get_graph()[p].atom->y()) = oldy;
	  const_cast<typename SBL::Models::T_Conformation_traits<Conformation>::FT&>(S.get_graph()[p].atom->z()) = oldz;
	}
	template <class Conformation, class CovalentStructure>
	void operator()(const CovalentStructure& S, const Conformation& C, std::ostream& out)const
	{
	  for(typename CovalentStructure::Particles_iterator it = S.particles_begin();  it != S.particles_end(); it++)
	    (*this)(S, C, *it, out);
	}
      };//end class To_PDB
      
    };//end class T_Particle_info_traits

    template<class ParticleTraits>
    std::unordered_map<std::string, std::string>
    T_Particle_info_traits<T_Particle_info_for_proteins<ParticleTraits> >::Aliases::aliases = {{"1HH3", "HH31"}, {"2HH3", "HH32"}, {"3HH3", "HH33"}, {"1HB", "HB1"}, {"2HB", "HB2"}, {"3HB", "HB3"}};

  }//end namespace CSB

}//end namespace SBL

#endif
