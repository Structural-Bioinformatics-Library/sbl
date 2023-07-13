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
//                 Augustin Lechevalier
//                 
// Contact       : sbl-contact@inria.fr
//

#pragma once


/**
   \file Molecular_covalent_structure_constraints_for_proteins.hpp

   \brief  Returns true iff the input conformation respects the input constraints.

   \author Frederic Cazals and Tom Dreyfus and Augustin Lechevalier

*/

#include <iostream>
#include <fstream>
#include <locale>
#include <map>
#include <sstream>

#include <SBL/CSB/Molecular_primitive_internal_coordinates.hpp>

namespace SBL {
  namespace CSB {
    /**
       \sbl_add_package_internal_class{Molecular_covalent_structure,

       \class T_Molecular_covalent_structure_constraints_for_proteins

       \brief Returns true iff the input conformation respects the input constraints.

       \tparam CovalentStructure Representation of the topology of a molecule.

       \tparam Conformation Representation of the geometry of a molecule.
       }
    */
    template <typename CovalentStructure, typename Conformation>
    class T_Molecular_covalent_structure_constraints_for_proteins
    {

    public:

      typedef T_Molecular_covalent_structure_constraints_for_proteins<CovalentStructure, Conformation>  Self;

      typedef typename CovalentStructure::Particle_rep             Particle_rep;

      typedef typename CovalentStructure::Bond_rep                 Bond_rep;

      typedef typename CovalentStructure::Bond_angle_rep           Bond_angle_rep;

      typedef typename CovalentStructure::Torsion_angle_rep        Torsion_angle_rep;

      typedef CSB::T_Conformation_traits<Conformation>          Conformation_traits;

      typedef typename Conformation_traits::FT                     FT;

    private:
    
      struct dash_is_space : std::ctype<char> {
        dash_is_space() : std::ctype<char>(get_table()) {}
        static mask const* get_table()
        {
          static mask rc[table_size];
          rc['-'] = std::ctype_base::space;
          rc['\n'] = std::ctype_base::space;
          return &rc[0];
        }
      };

      typedef typename CovalentStructure::Particle_info            Particle_info;

      typedef CSB::T_Particle_info_traits<Particle_info>           Particle_info_traits;

      typedef typename Particle_info_traits::Builder               Particle_info_builder;
    
      typedef CSB::T_Molecular_primitive_internal_coordinates
      <Conformation, CovalentStructure>                            Internal_coordinates;


      //! \name Attributes
      //! @{
    
    private:

      const CovalentStructure& m_S;

      Particle_info_builder    m_builder;
    
      Internal_coordinates     m_ic;

      std::map<Bond_rep, std::pair<FT, FT> > m_bond_length_constraints;

      std::map<Bond_angle_rep, std::pair<FT, FT> > m_bond_angle_constraints;

      std::map<Torsion_angle_rep, std::pair<FT, FT> > m_dihedral_angle_constraints;

      //! \name Constructors
      //! @{
    
    public:

      T_Molecular_covalent_structure_constraints_for_proteins(const CovalentStructure& S);
    
      //! @}
      //! \name Functors
      //! @{
    
    public:
    
      bool operator()(const Conformation& C)const;

      //! @}
      //! \name Parameters
      //! @{
    
    public:

      void add_constraint(Bond_rep b, const FT& min, const FT& max);

      void add_constraint(Bond_angle_rep b, const FT& min, const FT& max);

      void add_constraint(Torsion_angle_rep b, const FT& min, const FT& max);

      void load(const std::string& file_name);
    
    private:

      Particle_rep get_particle(const std::string& str)const;

      //! @}
    
    };//end class T_Molecular_covalent_structure_constraints_for_proteins

    template <typename CovalentStructure, typename Conformation>
    T_Molecular_covalent_structure_constraints_for_proteins<CovalentStructure, Conformation>::
    T_Molecular_covalent_structure_constraints_for_proteins(const CovalentStructure& S)
      : m_S(S)
    {
    }

    template <typename CovalentStructure, typename Conformation>
    bool
    T_Molecular_covalent_structure_constraints_for_proteins<CovalentStructure, Conformation>::
    operator()(const Conformation& C)const
    {
      for(typename std::map<Bond_rep, std::pair<FT, FT> >::const_iterator it = this->m_bond_length_constraints.begin();
          it != this->m_bond_length_constraints.end(); it++)
      {
        FT val = this->m_ic.get_distance(C, this->m_S,
            this->m_S.get_particles(it->first).first,
            this->m_S.get_particles(it->first).second);
        if(val < it->second.first || val > it->second.second)
          return false;
      }
      for(typename std::map<Bond_angle_rep, std::pair<FT, FT> >::const_iterator it = this->m_bond_angle_constraints.begin();
          it != this->m_bond_angle_constraints.end(); it++)
      {
        FT val = this->m_ic.get_valence_angle(C, this->m_S, it->first);
        if(val < it->second.first || val > it->second.second)
          return false;
      }
      for(typename std::map<Torsion_angle_rep, std::pair<FT, FT> >::const_iterator it = this->m_dihedral_angle_constraints.begin();
          it != this->m_dihedral_angle_constraints.end(); it++)
      {
        FT val = this->m_ic.get_dihedral_angle(C, this->m_S, it->first);
        if(val < it->second.first || val > it->second.second)
          return false;
      }
    
      return true;
    }  

    template <typename CovalentStructure, typename Conformation>
    void
    T_Molecular_covalent_structure_constraints_for_proteins<CovalentStructure, Conformation>::
    add_constraint(Bond_rep b, const FT& min, const FT& max)
    {
      this->m_bond_length_constraints[b] = std::make_pair(min, max);
    }

    template <typename CovalentStructure, typename Conformation>
    void
    T_Molecular_covalent_structure_constraints_for_proteins<CovalentStructure, Conformation>::
    add_constraint(Bond_angle_rep b, const FT& min, const FT& max)
    {
      this->m_bond_angle_constraints[b] = std::make_pair(min, max);
    }

    template <typename CovalentStructure, typename Conformation>
    void
    T_Molecular_covalent_structure_constraints_for_proteins<CovalentStructure, Conformation>::
    add_constraint(Torsion_angle_rep b, const FT& min, const FT& max)
    {
      this->m_dihedral_angle_constraints[b] = std::make_pair(min, max);
    }

    template <typename CovalentStructure, typename Conformation>
    void
    T_Molecular_covalent_structure_constraints_for_proteins<CovalentStructure, Conformation>::
    load(const std::string& file_name)
    {
      std::ifstream in(file_name.c_str());

      while(!in.eof())
      {
        std::string type;
        in >> type;
        if(type.compare("length") == 0)
        {
          std::string s1, s2;
          FT min, max;
          in >> s1 ;if(in.eof())continue;
          in >> s2 ;if(in.eof())continue;
          in >> min;if(in.eof())continue;
          in >> max;
          Particle_rep p1 = this->get_particle(s1);
          Particle_rep p2 = this->get_particle(s2);
          std::pair<bool, Bond_rep> b = this->m_S.get_bond_rep(p1, p2);
          if(!b.first)
            std::cerr << "Warning : constraint skipped because no bond was found for " << s1 << " " << s2 << std::endl;
          else
            this->add_constraint(b.second, min, max);
        }
        else if(type.compare("valence") == 0)
        {
          std::string s1, s2, s3;
          FT min, max;
          in >> s1 ;if(in.eof())continue;
          in >> s2 ;if(in.eof())continue;
          in >> s3 ;if(in.eof())continue;
          in >> min;if(in.eof())continue;
          in >> max;
          Particle_rep p1 = this->get_particle(s1);
          Particle_rep p2 = this->get_particle(s2);
          Particle_rep p3 = this->get_particle(s3);
          std::pair<bool, Bond_rep> b1 = this->m_S.get_bond_rep(p1, p2);
          if(!b1.first){
            std::cerr << "Warning : constraint skipped because no bond was found for " << s1 << " " << s2 << std::endl;
            continue;
          }
	    
          std::pair<bool, Bond_rep> b2 = this->m_S.get_bond_rep(p2, p3);
          if(!b2.first){
            std::cerr << "Warning : constraint skipped because no bond was found for " << s2 << " " << s3 << std::endl;
            continue;
          }

	    
          std::pair<bool, Bond_angle_rep> a = this->m_S.get_bond_angle_rep(b1.second, b2.second);
          if(!a.first)
            std::cerr << "Warning : constraint skipped because no bond angle was found for " << s1 << " " << s2 << " " << s3 << std::endl;
          else
            this->add_constraint(a.second, min, max);
        }
        else if(type.compare("dihedral") == 0)
        {
          std::string s1, s2, s3, s4;
          FT min, max;
          in >> s1;if(in.eof())continue;
	      
          in >> s2 ;if(in.eof())continue;
          in >> s3 ;if(in.eof())continue;
          in >> s4 ;if(in.eof())continue;
          in >> min;if(in.eof())continue;
          in >> max;
          Particle_rep p1 = this->get_particle(s1);
          Particle_rep p2 = this->get_particle(s2);
          Particle_rep p3 = this->get_particle(s3);
          Particle_rep p4 = this->get_particle(s4);
          std::pair<bool, Bond_rep> b1 = this->m_S.get_bond_rep(p1, p2);
          if(!b1.first){
            std::cerr << "Warning : constraint skipped because no bond was found for " << s1 << " " << s2 << std::endl;
            continue;
          }
	    
          std::pair<bool, Bond_rep> b2 = this->m_S.get_bond_rep(p2, p3);
          if(!b2.first){
            std::cerr << "Warning : constraint skipped because no bond was found for " << s2 << " " << s3 << std::endl;
            continue;
          }
	    
          std::pair<bool, Bond_rep> b3 = this->m_S.get_bond_rep(p3, p4);
          if(!b3.first){
            std::cerr << "Warning : constraint skipped because no bond was found for " << s3 << " " << s4 << std::endl;
            continue;
          }

	    
          std::pair<bool, Torsion_angle_rep> a = this->m_S.get_torsion_angle_rep(b1.second, b2.second, b3.second);
          if(!a.first)
            std::cerr << "Warning : constraint skipped because no dihedral angle was found for " << s1 << " " << s2 << " " << s3 << " " << s4 << std::endl;
          else
            this->add_constraint(a.second, min, max);
        }
      }

      in.close();
    }

    template <typename CovalentStructure, typename Conformation>
    typename T_Molecular_covalent_structure_constraints_for_proteins<CovalentStructure, Conformation>::Particle_rep
    T_Molecular_covalent_structure_constraints_for_proteins<CovalentStructure, Conformation>::
    get_particle(const std::string& str)const
    {
      char chain_id;
      int res_id;
      std::string res_name;
      std::string atom_name;
      std::istringstream iss(str);
      iss.imbue(std::locale(iss.getloc(), new dash_is_space));
      iss >> chain_id >> res_id >> res_name >> atom_name;
      if(chain_id == '*')
        chain_id = ' ';
      Particle_info p = this->m_builder(this->m_S, chain_id, res_id, res_name, atom_name);
      std::pair<bool, Particle_rep> pp = this->m_S.find_particle(p);
      if(pp.first)
        return pp.second;
      else
        return Particle_rep();
    }

  } //end namespace CSB
} //end namespace SBL
