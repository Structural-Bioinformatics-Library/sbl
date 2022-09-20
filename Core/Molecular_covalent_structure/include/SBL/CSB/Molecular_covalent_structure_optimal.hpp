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
//                 Augustin Chevallier
// Contact       : sbl-contact@inria.fr
//                
//

#ifndef _SBL_CSB_MOLECULAR_COVALENT_STRUCTURE_OPTIMAL_HPP_
#define _SBL_CSB_MOLECULAR_COVALENT_STRUCTURE_OPTIMAL_HPP_

/**
   \file Molecular_covalent_structure_optimal.hpp
   \brief Optimized representation of a covalent structure of a molecular conformation.
   \author Frederic Cazals and Augustin Chevallier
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

#ifndef _BOOST_ITERATOR_COUNTING_ITERAOR_HPP_
#define _BOOST_ITERATOR_COUNTING_ITERAOR_HPP_
#include <boost/iterator/counting_iterator.hpp>
#endif

#ifndef _STL_UNORDERED_MAP_
#define _STL_UNORDERED_MAP_
#include <unordered_map>
#endif

namespace SBL
{

  namespace CSB
  {    
    /**
       \sbl_add_package_main_class{Molecular_covalent_structure, T_Molecular_covalent_structure_optimal,
       Optimized representation of the covalent structure of a molecular conformation.,

       \details ASK Augustin

       \tparam ParticleInfo Information to attached to the particle (default is a simple string). It should be comparable (less operator) and streamable.

       }
    */
    template <class ParticleInfo = std::string>
    class T_Molecular_covalent_structure_optimal
    {

      //Types

    public:

      typedef T_Molecular_covalent_structure_optimal<ParticleInfo> Self;

      //required typedefs and structs

    public:

      typedef T_Particle_info_traits<ParticleInfo>                                                         Particle_info_traits;

      typedef typename Particle_info_traits::Particle_info                                                 Particle_info;

      //typedef ParticleInfo                                         Particle_info;

      typedef typename Particle_info_traits::Less                                                      Particle_info_less;
      
      typedef unsigned int                                         Particle_rep;

      typedef std::map<Particle_info, Particle_rep, Particle_info_less>                                 ParticleInfo_to_particleRep_map_type;

      enum Bond_type
	{
	  SIMPLE_BOND = 1,
	  DOUBLE_BOND = 2,
	  TRIPLE_BOND = 3
	};

      struct Bond_rep
      {
        Particle_rep atom_1;
	Particle_rep atom_2;
        Bond_type    bond_type;
        unsigned int parameter_index;

        friend bool operator<(const Bond_rep& l, const Bond_rep& r)
        {

            if(l.atom_1 == r.atom_1) return l.atom_2 == r.atom_2;
            else return l.atom_1 < r.atom_1;
        }
      };

      struct Bond_angle_rep
      {
        Particle_rep atom_1;
        Particle_rep atom_2;
        Particle_rep atom_3;
        unsigned int parameter_index;

        friend bool operator<(const Bond_angle_rep& l, const Bond_angle_rep& r)
        {

            if(l.atom_1 == r.atom_1){
                if(l.atom_2 == r.atom_2) return l.atom_3 < r.atom_3;
                else return l.atom_2 < r.atom_2;
            }
            else return l.atom_1 < r.atom_1;
        }
      };

      struct Torsion_angle_rep
      {
        Particle_rep atom_1;
        Particle_rep atom_2;
        Particle_rep atom_3;
        Particle_rep atom_4;
        unsigned int number_of_periods;
        unsigned int parameter_index;

        friend bool operator<(const Torsion_angle_rep& l, const Torsion_angle_rep& r)
        {

            if(l.atom_1 == r.atom_1){
                if(l.atom_2 == r.atom_2){
                    if(l.atom_3 == r.atom_3) return l.atom_4 < r.atom_4;
                    else return l.atom_3 < r.atom_3;
                }
                else return l.atom_2 < r.atom_2;
            }
            else return l.atom_1 < r.atom_1;
        }
      };

      typedef boost::iterators::counting_iterator<int>                           Particles_iterator;
      typedef typename std::vector<Bond_rep>::const_iterator                     Bonds_iterator;
      typedef typename std::vector<Bond_angle_rep>::const_iterator               Bond_angles_iterator;
      typedef typename std::vector<Torsion_angle_rep>::const_iterator            Dihedral_angles_iterator;
      typedef typename std::vector<Torsion_angle_rep>::const_iterator            Improper_angles_iterator;

      typedef typename std::list<Bond_rep>::const_iterator                     Incident_bonds_iterator;

    private:
      std::vector<Particle_info>      m_particles_vec;
      std::vector<unsigned>           m_non_bonded_parameters_index_vec;
      std::vector<Bond_rep>           m_bonds_rep_vec;
      //-> transform to vector of vector -> transform to vector ideally
      std::vector<std::list<Bond_rep> > m_incident_bonds_rep_vec;
      std::vector<Bond_angle_rep>     m_bond_angle_rep_vec;
      std::vector<Torsion_angle_rep>  m_improper_angle_rep_vec;
      std::vector<Torsion_angle_rep>  m_dihedral_angle_rep_vec;

      std::unordered_map<std::size_t, Bond_rep> m_particles_to_bond;
      std::unordered_map<std::size_t, Bond_angle_rep> m_bonds_to_bond_angle;
      std::unordered_map<std::size_t, Torsion_angle_rep> m_bonds_to_dihedral_angle;
      std::unordered_map<std::size_t, Torsion_angle_rep> m_bonds_to_improper_angle;

      ParticleInfo_to_particleRep_map_type m_particleInfo_to_particleRep;



      //these vectors stores whether 2 atoms are bounded or 14 for LJ14 and Coulomb14 non bounded stuff
      //note: std::vector<bool> is not a container! It's some special black magic which packs the bool as tight as possible in memory
      //so this should have a small memory footprint, hopefully not destroying the cache...
      std::vector<bool> m_are_12;
      std::vector<bool> m_are_13;
      std::vector<bool> m_are_14;

      std::vector<unsigned> m_molecules;
      std::vector<unsigned> m_molecule;


      //! \name Accessors
      //! @{

    public:

      inline std::vector<Particle_info>& get_particles(){return this->m_particles_vec;}
      inline unsigned get_non_bonded_parameters_index(Particle_rep p)const{return this->m_non_bonded_parameters_index_vec[p];} 
      inline void set_non_bonded_parameters_index(Particle_rep p, unsigned i)
      {
	if(this->m_non_bonded_parameters_index_vec.size() < this->m_particles_vec.size())
	  {
	    this->m_non_bonded_parameters_index_vec.resize(this->m_particles_vec.size(), -1);
	    this->m_non_bonded_parameters_index_vec.reserve(this->m_particles_vec.size());
	  }
	this->m_non_bonded_parameters_index_vec[p] = i;
      }      
      inline std::vector<Bond_rep>& get_bonds(){return this->m_bonds_rep_vec;}
      inline std::vector<std::list<Bond_rep> >& get_incident_bonds(){return this->m_incident_bonds_rep_vec;}
      inline std::vector<Bond_angle_rep>& get_bond_angles(){return this->m_bond_angle_rep_vec;}
      inline std::vector<Torsion_angle_rep>& get_proper_angles(){return this->m_dihedral_angle_rep_vec;}
      inline std::vector<Torsion_angle_rep>& get_improper_angles(){return this->m_improper_angle_rep_vec;}

      inline std::unordered_map<std::size_t, Bond_rep>& get_particles_to_bond_map(){return this->m_particles_to_bond;}
      inline std::unordered_map<std::size_t, Bond_angle_rep>& get_bonds_to_bond_angle_map(){return this->m_bonds_to_bond_angle;}
      inline std::unordered_map<std::size_t, Torsion_angle_rep>& get_bonds_to_proper_angle_map(){return this->m_bonds_to_dihedral_angle;}
      inline std::unordered_map<std::size_t, Torsion_angle_rep>& get_bonds_to_improper_angle_map(){return this->m_bonds_to_improper_angle;}
      inline ParticleInfo_to_particleRep_map_type& get_info_map(){return this->m_particleInfo_to_particleRep;}

      inline std::vector<unsigned>& get_molecules_vec(void){return this->m_molecules;}
      template <class OutputIterator>
      inline OutputIterator get_molecules(OutputIterator out){return std::copy(this->m_molecules.begin(), this->m_molecules.end(), out);}
      inline std::vector<unsigned>& get_molecule_vec(void){return this->m_molecule;}
      template <class OutputIterator>
      inline OutputIterator get_particles_in_molecule(std::size_t p, OutputIterator out)
      {
	for(std::size_t i = 0; i < this->m_molecule.size(); i++)
	  if(this->m_molecule[i] == p)
	    *out = i;
	return out;
      }

      

      
      inline std::vector<bool>& get_are_12(){return this->m_are_12;}
      inline std::vector<bool>& get_are_13(){return this->m_are_13;}
      inline std::vector<bool>& get_are_14(){return this->m_are_14;}

      //inline const Covalent_structure_graph& get_graph(void)const;

      //inline Covalent_structure_graph& get_graph(void);

      inline bool are_1_4(const Particle_rep& p,const Particle_rep& q) const{
	if(q < p)
	  return this->m_are_14[q * this->m_particles_vec.size() + p]; //TODO remove the .size by a precomputed constant?
	else
	  return this->m_are_14[p * this->m_particles_vec.size() + q]; //TODO remove the .size by a precomputed constant?
      }

      inline bool are_1_3(const Particle_rep& p,const Particle_rep& q)const{
	if(q < p)
	  return this->m_are_13[q * this->m_particles_vec.size() + p]; //TODO remove the .size by a precomputed constant?
	else
	  return this->m_are_13[p * this->m_particles_vec.size() + q]; //TODO remove the .size by a precomputed constant?
      }

      inline bool are_1_2(const Particle_rep& p,const Particle_rep& q)const{
	if(q < p)
	  return this->m_are_12[q * this->m_particles_vec.size() + p]; //TODO remove the .size by a precomputed constant?
	else
	  return this->m_are_12[p * this->m_particles_vec.size() + q]; //TODO remove the .size by a precomputed constant?
      }

      inline unsigned get_number_of_particles(void)const;

      inline unsigned get_number_of_modeled_particles(void)const;

      inline unsigned get_number_of_embedded_particles(void)const;

      inline bool is_fully_embedded(void)const;

      inline unsigned get_number_of_bonds(void)const;

      inline unsigned get_number_of_modeled_bonds(void)const;

      inline unsigned get_number_of_embedded_bonds(void)const;

      inline Particle_info get_particle_info(Particle_rep p)const{
        return this->m_particles_vec[p];
      }

      inline std::pair<Particle_rep, Particle_rep> get_particles(Bond_rep b)const;

      Bond_rep get_bond(Bond_angle_rep b,unsigned i)const;

      Bond_rep get_bond(Torsion_angle_rep b,unsigned i)const;

      inline Particle_rep get_particle_rep(Bond_rep b, unsigned i)const;

      inline Particle_rep get_particle_rep(Bond_angle_rep b, unsigned i)const;

      inline Particle_rep get_particle_rep(Torsion_angle_rep b, unsigned i)const;

      inline std::pair<bool, Bond_rep> get_bond_rep(Particle_rep p, Particle_rep q)const;

	inline Bond_rep get_mirror_bond_rep(Bond_rep u)const;

	inline std::pair<bool, Bond_angle_rep> get_bond_angle_rep(Bond_rep b_1, Bond_rep b_2)const;


	inline std::pair<bool, Torsion_angle_rep> get_torsion_angle_rep(Bond_rep b_1, Bond_rep b_2, Bond_rep b_3)const;

        inline std::pair<bool, Particle_rep> find_particle(const Particle_info& info)const;

        //inline bool has_model(Particle_rep p)const;

      inline int get_particle_linearPosition(Particle_rep p)const;

      template <class Conformation>
      inline typename SBL::Models::T_Conformation_traits<Conformation>::FT get_x(const Conformation& C, Particle_rep p)const;

      template <class Conformation>
      inline typename SBL::Models::T_Conformation_traits<Conformation>::FT get_y(const Conformation& C, Particle_rep p)const;

      template <class Conformation>
      inline typename SBL::Models::T_Conformation_traits<Conformation>::FT get_z(const Conformation& C, Particle_rep p)const;

      //! @}
      //! \name Modifiers
      //! @{

      /*public:

      //! Add a new particle in the covalent structure corresponding to the ith particle in a given conformation of the molecule.
      inline Particle_rep add_particle(const ParticleInfo& info);

      inline std::pair<Bond_rep, bool> add_bond(Particle_rep p, Particle_rep q, Bond_type bond_type = SIMPLE_BOND);

      inline void set_particle_position(Particle_rep p, int position);*/

      //! @}
      //! \name Traversal
      //! @{

    public:

      inline Particles_iterator particles_begin(bool is_embedded = true)const;

      inline Particles_iterator particles_end(bool is_embedded = true)const;

      inline Bonds_iterator bonds_begin(bool is_embedded = true)const;

      inline Bonds_iterator bonds_end(bool is_embedded = true)const;

      inline Incident_bonds_iterator incident_bonds_begin(Particle_rep p, bool is_embedded = true)const;

	inline Incident_bonds_iterator incident_bonds_end(Particle_rep p, bool is_embedded = true)const;

      //! Iterate over the bond angles (u, v, w) so that u and v are the largest indices lower than w such that (u, v) and (v, w) are bonds.
      inline Bond_angles_iterator bond_angles_begin(bool is_embedded = true)const;

      //! Iterate over the bond angles (u, v, w) so that u and v are the largest indices lower than w such that (u, v) and (v, w) are bonds.
      inline Bond_angles_iterator bond_angles_end(bool is_embedded = true)const;



      //! Iterate over the torsion angles (u, v, w, t) so that u, v and w are the largest indices lower than t such that (u, v), (v, w) and (w, t) are bonds.
      inline Dihedral_angles_iterator dihedral_angles_begin(bool is_embedded = true)const;

      //! Iterate over the torsion angles (u, v, w, t) so that u, v and w are the largest indices lower than t such that (u, v), (v, w) and (w, t) are bonds.
      inline Dihedral_angles_iterator dihedral_angles_end(bool is_embedded = true)const;

      //! Iterate over the torsion angles (u, v, w, t) so that (u, v), (u, w) and (u, t) are bonds.
      inline Improper_angles_iterator improper_angles_begin(bool is_embedded = true)const;

      //! Iterate over the torsion angles (u, v, w, t) so that (u, v), (u, w) and (u, t) are bonds.
      inline Improper_angles_iterator improper_angles_end(bool is_embedded = true)const;

      //! @}
      //! \name Subgraphs
      //! @{

      /*public:

      //! Computes the connected components of this graph and returns one vertex for each connected component.
      template <class OutputIterator>
      inline OutputIterator get_molecules(OutputIterator out)const;

      //! Returns the ensemble of particles in the same molecule (i.e connected component) as p.
      template <class OutputIterator>
      inline OutputIterator get_particles_in_molecule(Particle_rep p, OutputIterator out)const;

      //! Builds a new covalent structure containing only the particles in the input range; note that no new copy of the information is created, and modifying the underlying graph of one covalent structure affects the other one.
      template <class InputIterator>
      inline Self get_sub_structure(InputIterator begin, InputIterator end);

      //! Builds a new covalent structure containing only the particles of the molecule containing p;
      inline Self get_molecule(Particle_rep p);

      //! @}
      //! \name Print
      //! @{

      public:

      std::ostream& print(std::ostream& out)const;*/

      //! @}

    };//end class T_Molecular_covalent_structure_optimal

    template <class ParticleInfo>
    unsigned T_Molecular_covalent_structure_optimal<ParticleInfo>::get_number_of_particles(void)const{
      return this->m_particles_vec.size();
    }

    template <class ParticleInfo>
    unsigned T_Molecular_covalent_structure_optimal<ParticleInfo>::get_number_of_embedded_particles(void)const{
      return this->m_particles_vec.size();
    }

    template <class ParticleInfo>
    unsigned T_Molecular_covalent_structure_optimal<ParticleInfo>::get_number_of_modeled_particles(void)const{
      return this->m_particles_vec.size();
    }

    template <class ParticleInfo>
    bool T_Molecular_covalent_structure_optimal<ParticleInfo>::is_fully_embedded(void)const{
      return true;
    }

    template <class ParticleInfo>
    unsigned T_Molecular_covalent_structure_optimal<ParticleInfo>::get_number_of_bonds(void)const{
      return this->m_bonds_rep_vec.size();
    }

    template <class ParticleInfo>
    unsigned T_Molecular_covalent_structure_optimal<ParticleInfo>::get_number_of_embedded_bonds(void)const{
      return this->m_bonds_rep_vec.size();
    }

    template <class ParticleInfo>
    unsigned T_Molecular_covalent_structure_optimal<ParticleInfo>::get_number_of_modeled_bonds(void)const{
      return this->m_bonds_rep_vec.size();
    }

    template <class ParticleInfo>
    std::pair<typename T_Molecular_covalent_structure_optimal<ParticleInfo>::Particle_rep,
	      typename T_Molecular_covalent_structure_optimal<ParticleInfo>::Particle_rep>
    T_Molecular_covalent_structure_optimal<ParticleInfo>::get_particles(Bond_rep b)const{
      return {b.atom_1,b.atom_2};
    }

    template <class ParticleInfo>
    typename T_Molecular_covalent_structure_optimal<ParticleInfo>::Bond_rep
    T_Molecular_covalent_structure_optimal<ParticleInfo>::get_bond(Bond_angle_rep b,unsigned i)const{

      Bond_rep bond;

      if(i == 0){
        bond.atom_1 = b.atom_1;
        bond.atom_2 = b.atom_2;
      }
      else{
        bond.atom_1 = b.atom_2;
        bond.atom_2 = b.atom_3;
      }

      return bond;
    }

    template <class ParticleInfo>
    typename T_Molecular_covalent_structure_optimal<ParticleInfo>::Bond_rep
    T_Molecular_covalent_structure_optimal<ParticleInfo>::get_bond(Torsion_angle_rep b,unsigned i)const{

      Bond_rep bond;

      if(i == 0){
        bond.atom_1 = b.atom_1;
        bond.atom_2 = b.atom_2;
      }
      else if(i == 1){
        bond.atom_1 = b.atom_2;
        bond.atom_2 = b.atom_3;
      }
      else{
        bond.atom_1 = b.atom_3;
        bond.atom_2 = b.atom_4;
      }

      return bond;
    }

    template <class ParticleInfo>
    typename T_Molecular_covalent_structure_optimal<ParticleInfo>::Particle_rep
    T_Molecular_covalent_structure_optimal<ParticleInfo>::get_particle_rep(Bond_rep b, unsigned i)const{
      assert(i < 2);
      if(i == 0)
        return b.atom_1;
      else
        return b.atom_2;
    }

    template <class ParticleInfo>
    typename T_Molecular_covalent_structure_optimal<ParticleInfo>::Particle_rep
    T_Molecular_covalent_structure_optimal<ParticleInfo>::get_particle_rep(Bond_angle_rep b, unsigned i)const{
      assert(i < 3);
      Particle_rep p;
      switch(i)
	{
	case 0 : p = b.atom_1; break;
	case 1 : p = b.atom_2; break;
	case 2 : p = b.atom_3; break;
	default: assert(false);
	}

      return p;
    }

    template <class ParticleInfo>
    typename T_Molecular_covalent_structure_optimal<ParticleInfo>::Particle_rep
    T_Molecular_covalent_structure_optimal<ParticleInfo>::get_particle_rep(Torsion_angle_rep b, unsigned i)const{
      assert(i < 4);
      Particle_rep p;
      switch(i)
	{
	case 0 : p = b.atom_1; break;
	case 1 : p = b.atom_2; break;
	case 2 : p = b.atom_3; break;
	case 3 : p = b.atom_4; break;
	default: assert(false);
	}

      return p;
    }

    template <class ParticleInfo>
    std::pair<bool, typename T_Molecular_covalent_structure_optimal<ParticleInfo>::Bond_rep>
    T_Molecular_covalent_structure_optimal<ParticleInfo>::get_bond_rep(Particle_rep p, Particle_rep q)const{
      std::size_t n = p*get_number_of_embedded_particles() + q;
      typename std::unordered_map<std::size_t, Bond_rep>::const_iterator
	find = this->m_particles_to_bond.find(n);
      bool found = (find != this->m_particles_to_bond.end());	
      return std::make_pair(found, find->second);
    }

    template <class ParticleInfo>
    typename T_Molecular_covalent_structure_optimal<ParticleInfo>::Bond_rep
    T_Molecular_covalent_structure_optimal<ParticleInfo>::get_mirror_bond_rep(Bond_rep u)const
    {
      Bond_rep v = u;
      v.atom_1 = u.atom_2;
      v.atom_2 = u.atom_1;
      return v;
    }

    template <class ParticleInfo>
    std::pair<bool, typename T_Molecular_covalent_structure_optimal<ParticleInfo>::Bond_angle_rep>
    T_Molecular_covalent_structure_optimal<ParticleInfo>::get_bond_angle_rep(Bond_rep b_1, Bond_rep b_2)const
    {
      if(b_1.atom_2 != b_2.atom_1)
      	return std::make_pair(false, Bond_angle_rep());

      std::size_t n =
	b_1.atom_1*get_number_of_embedded_particles()*get_number_of_embedded_particles() +
	b_2.atom_1*get_number_of_embedded_particles() +
	b_2.atom_2;
      typename std::unordered_map<std::size_t, Bond_angle_rep>::const_iterator
	find = this->m_bonds_to_bond_angle.find(n);
      bool found = (find != this->m_bonds_to_bond_angle.end());
      return std::make_pair(found, find->second);
    }

    //TODO:improper angles?
    template <class ParticleInfo>
    std::pair<bool, typename T_Molecular_covalent_structure_optimal<ParticleInfo>::Torsion_angle_rep>
    T_Molecular_covalent_structure_optimal<ParticleInfo>::get_torsion_angle_rep(Bond_rep b_1, Bond_rep b_2, Bond_rep b_3)const{
        if(b_1.atom_2 != b_2.atom_1 && b_1.atom_2 != b_3.atom_1)
          return std::make_pair(false, Torsion_angle_rep());

        std::size_t n =
          b_1.atom_1*get_number_of_embedded_particles()*get_number_of_embedded_particles()*get_number_of_embedded_particles() +
          b_2.atom_1*get_number_of_embedded_particles()*get_number_of_embedded_particles() +
          b_2.atom_2*get_number_of_embedded_particles()+
          b_3.atom_2;
        typename std::unordered_map<std::size_t, Torsion_angle_rep>::const_iterator
          find = this->m_bonds_to_dihedral_angle.find(n);
        bool found = (find != this->m_bonds_to_dihedral_angle.end());
        return std::make_pair(found, find->second);

    }

    template <class ParticleInfo>
    std::pair<bool, typename T_Molecular_covalent_structure_optimal<ParticleInfo>::Particle_rep>
    T_Molecular_covalent_structure_optimal<ParticleInfo>::find_particle(const Particle_info& info)const{
        typename ParticleInfo_to_particleRep_map_type::const_iterator find = this->m_particleInfo_to_particleRep.find(info);
        if(find != this->m_particleInfo_to_particleRep.end())
          return std::make_pair(true, find->second);
        else
          return std::make_pair(false, Particle_rep());
    }

    //bool T_Molecular_covalent_structure_optimal<ParticleInfo>::has_model(T_Molecular_covalent_structure_optimal<ParticleInfo>::Particle_rep p)const;

    template <class ParticleInfo>
    int T_Molecular_covalent_structure_optimal<ParticleInfo>::get_particle_linearPosition(Particle_rep p)const{
      return p; // TODO: check
    }

    template <class ParticleInfo>
    template <class Conformation>
    typename SBL::Models::T_Conformation_traits<Conformation>::FT
    T_Molecular_covalent_structure_optimal<ParticleInfo>::get_x(const Conformation& C, Particle_rep p)const{
      return SBL::Models::T_Conformation_traits<Conformation>::at(C, 3*p);
    }

    template <class ParticleInfo>
    template <class Conformation>
    typename SBL::Models::T_Conformation_traits<Conformation>::FT
    T_Molecular_covalent_structure_optimal<ParticleInfo>::get_y(const Conformation& C, Particle_rep p)const{
      return SBL::Models::T_Conformation_traits<Conformation>::at(C,3*p + 1);
    }

    template <class ParticleInfo>
    template <class Conformation>
    typename SBL::Models::T_Conformation_traits<Conformation>::FT
    T_Molecular_covalent_structure_optimal<ParticleInfo>::get_z(const Conformation& C, Particle_rep p)const{
      return SBL::Models::T_Conformation_traits<Conformation>::at(C, 3*p + 2);
    }

    template <class ParticleInfo>
    typename T_Molecular_covalent_structure_optimal<ParticleInfo>::Particles_iterator
    T_Molecular_covalent_structure_optimal<ParticleInfo>::particles_begin(bool is_embedded)const{
      return boost::iterators::counting_iterator<int>(0);//this->m_particles_vec.begin();
    }

    template <class ParticleInfo>
    typename T_Molecular_covalent_structure_optimal<ParticleInfo>::Particles_iterator
    T_Molecular_covalent_structure_optimal<ParticleInfo>::particles_end(bool is_embedded)const{
      return boost::iterators::counting_iterator<int>(this->m_particles_vec.size());//this->m_particles_vec.end();
    }

    template <class ParticleInfo>
    typename T_Molecular_covalent_structure_optimal<ParticleInfo>::Bonds_iterator
    T_Molecular_covalent_structure_optimal<ParticleInfo>::bonds_begin(bool is_embedded)const{
      return this->m_bonds_rep_vec.begin();
    }

    template <class ParticleInfo>
    typename T_Molecular_covalent_structure_optimal<ParticleInfo>::Bonds_iterator
    T_Molecular_covalent_structure_optimal<ParticleInfo>::bonds_end(bool is_embedded)const{
      return this->m_bonds_rep_vec.end();
    }

    template <class ParticleInfo>
    typename T_Molecular_covalent_structure_optimal<ParticleInfo>::Incident_bonds_iterator
    T_Molecular_covalent_structure_optimal<ParticleInfo>::incident_bonds_begin(Particle_rep p, bool is_embedded)const{
      return this->m_incident_bonds_rep_vec[p].begin();
    }

    template <class ParticleInfo>
    typename T_Molecular_covalent_structure_optimal<ParticleInfo>::Incident_bonds_iterator
    T_Molecular_covalent_structure_optimal<ParticleInfo>::incident_bonds_end(Particle_rep p, bool is_embedded)const{
      return this->m_incident_bonds_rep_vec[p].end();
    }

    //! Iterate over the bond angles (u, v, w) so that u and v are the largest indices lower than w such that (u, v) and (v, w) are bonds.
    template <class ParticleInfo>
    typename T_Molecular_covalent_structure_optimal<ParticleInfo>::Bond_angles_iterator
    T_Molecular_covalent_structure_optimal<ParticleInfo>::bond_angles_begin(bool is_embedded)const{
      return this->m_bond_angle_rep_vec.begin();
    }

    //! Iterate over the bond angles (u, v, w) so that u and v are the largest indices lower than w such that (u, v) and (v, w) are bonds.
    template <class ParticleInfo>
    typename T_Molecular_covalent_structure_optimal<ParticleInfo>::Bond_angles_iterator
    T_Molecular_covalent_structure_optimal<ParticleInfo>::bond_angles_end(bool is_embedded)const{
      return this->m_bond_angle_rep_vec.end();
    }

    //! Iterate over the torsion angles (u, v, w, t) so that u, v and w are the largest indices lower than t such that (u, v), (v, w) and (w, t) are bonds.
    template <class ParticleInfo>
    typename T_Molecular_covalent_structure_optimal<ParticleInfo>::Dihedral_angles_iterator
    T_Molecular_covalent_structure_optimal<ParticleInfo>::dihedral_angles_begin(bool is_embedded)const{
      return this->m_dihedral_angle_rep_vec.begin();
    }

    //! Iterate over the torsion angles (u, v, w, t) so that u, v and w are the largest indices lower than t such that (u, v), (v, w) and (w, t) are bonds.
    template <class ParticleInfo>
    typename T_Molecular_covalent_structure_optimal<ParticleInfo>::Dihedral_angles_iterator
    T_Molecular_covalent_structure_optimal<ParticleInfo>::dihedral_angles_end(bool is_embedded)const{
      return this->m_dihedral_angle_rep_vec.end();
    }

    //! Iterate over the torsion angles (u, v, w, t) so that (u, v), (u, w) and (u, t) are bonds.
    template <class ParticleInfo>
    typename T_Molecular_covalent_structure_optimal<ParticleInfo>::Improper_angles_iterator
    T_Molecular_covalent_structure_optimal<ParticleInfo>::improper_angles_begin(bool is_embedded)const
    {
      return this->m_improper_angle_rep_vec.end();
    }

    //! Iterate over the torsion angles (u, v, w, t) so that (u, v), (u, w) and (u, t) are bonds.
    template <class ParticleInfo>
    typename T_Molecular_covalent_structure_optimal<ParticleInfo>::Improper_angles_iterator
    T_Molecular_covalent_structure_optimal<ParticleInfo>::improper_angles_end(bool is_embedded)const
    {
      return this->m_improper_angle_rep_vec.end();
    }

  }
  
}


#endif // MOLECULAR_COVALENT_STRUCTURE_OPTIMAL_HPP
