// Copyright (c) 2008-2018 Inria Sophia Antipolis - Méditerranée (France).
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

#ifndef _SBL_CSB_POLYPEPTIDE_CHAIN_WITH_MUTABLE_INTERNAL_COORDINATES_HPP_
#define _SBL_CSB_POLYPEPTIDE_CHAIN_WITH_MUTABLE_INTERNAL_COORDINATES_HPP_


#ifndef _SBL_CSB_POLYPEPTIDE_CHAIN_REPRESENTATION_HPP_
#include <SBL/CSB/Polypeptide_chain_representation.hpp>
#endif

#ifndef _SBL_CSB_MOLECULAR_CARTESIAN_COORDINATES_FROM_INTERNAL_WITH_RIGID_BODIES_HPP_
#include <SBL/CSB/Molecular_cartesian_coordinates_from_internal_with_rigid_bodies.hpp>
#endif

/** \file Polypeptide_chain_with_mutable_internal_coordinates.hpp
   \brief Extension of Polypeptide_chain_representation that stores internal coordinates to be able to modify them
   \author Frederic Cazals and Tom Dreyfus
   \details 
   <b>Namespace</b>: None\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :

   \li ESBTL
*/

namespace SBL
{
  namespace CSB
  {
    //List of classes
    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    class T_Polypeptide_chain_with_mutable_internal_coordinates;

    /**
       \sbl_add_package_main_class{Protein_representation, T_Polypeptide_chain_with_mutable_internal_coordinates,
       Extension of Polypeptide_chain_representation that stores internal coordinates to be able to modify them,
       \tparam ParticleTraits Traits class providing the particle type\, see package \sbl_ref_package{ParticleTraits}

       \tparam MolecularCovalentStructure Graph representation of a covalent structure.

       \tparam ConformationType Representation of a conformation as a point in dimension D\, where D is three times the number of particles in the conformation.

       }
    */
    template <class ParticleTraits,
              class MolecularCovalentStructure = SBL::CSB::T_Molecular_covalent_structure<SBL::CSB::T_Particle_info_for_proteins<ParticleTraits> >,
              class ConformationType = std::vector<ESBTL::CGAL::EPIC_kernel_with_atom::FT> >
    class T_Polypeptide_chain_with_mutable_internal_coordinates : public T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>
    {

      template <class T> friend class T_Protein_representation;

      //Types

    public:

      //! \copydoc SBL::CSB::T_Polypeptide_chain_representation::Particle_traits
      typedef ParticleTraits                                                        Particle_traits;

      //! \copydoc SBL::CSB::T_Polypeptide_chain_representation::Molecular_covalent_structure
      typedef MolecularCovalentStructure                                            Molecular_covalent_structure;

      //! \copydoc SBL::CSB::T_Polypeptide_chain_representation::Conformation_type
      typedef ConformationType                                                      Conformation_type;

      //! The class itself
      typedef T_Polypeptide_chain_with_mutable_internal_coordinates
      <Particle_traits, Molecular_covalent_structure, Conformation_type>            Self;

      //! The base class
      typedef T_Polypeptide_chain_representation<Particle_traits,
						 Molecular_covalent_structure,
						 Conformation_type>                 Base;

      //! \copydoc SBL::CSB::T_Polypeptide_chain_representation::Molecular_model
      typedef typename Base::Molecular_model                                        Molecular_model;

      //! \copydoc SBL::CSB::T_Polypeptide_chain_representation::Bond
      typedef typename Base::Bond                                                   Bond; 

      //! \copydoc SBL::CSB::T_Polypeptide_chain_representation::Bond_angle
      typedef typename Base::Bond_angle                                             Bond_angle; 

      //! \copydoc SBL::CSB::T_Polypeptide_chain_representation::Dihedral_angle
      typedef typename Base::Dihedral_angle                                         Dihedral_angle;

      //! \copydoc SBL::CSB::T_Polypeptide_chain_representation::FT
      typedef typename Base::FT                                                     FT;

      //! \copydoc SBL::CSB::T_Polypeptide_chain_representation::Secondary_structure_element
      typedef typename Base::Secondary_structure_element                            Secondary_structure_element;

    private:

      typedef typename Molecular_covalent_structure::Bond_rep                       Bond_rep;

      typedef typename Molecular_covalent_structure::Bond_angle_rep                 Bond_angle_rep;

      typedef typename Molecular_covalent_structure::Torsion_angle_rep              Torsion_angle_rep;

      //Lexicographical order with cannonized bonds / angles
      class Is_less_rep;
      class Bond_Hash;
      class Bond_Angle_Hash;
      class Torsion_Angle_Hash;
      typedef std::unordered_map<Bond_rep, FT,Bond_Hash>                                   Bond_length_values_map;

      typedef std::unordered_map<Bond_angle_rep, FT,Bond_Angle_Hash>                             Bond_angle_values_map;

      typedef std::unordered_map<Torsion_angle_rep, FT,Torsion_Angle_Hash>                          Dihedral_angle_values_map;

      typedef T_Molecular_cartesian_coordinates_from_internal_with_rigid_bodies
      <ConformationType, MolecularCovalentStructure>                                Cartesian_coordinates;

      typedef typename Cartesian_coordinates::Rigid_body                            Rigid_body;

      //! \name Attributes
      //! @{

    private:

      Bond_length_values_map     m_lengths_map;

      Bond_angle_values_map      m_bond_angles_map;

      Dihedral_angle_values_map  m_dihedral_angles_map;

      Cartesian_coordinates      m_cc;
      
      //! @}
      //! \name Constructors
      //! @{

    public:

      /** \fn T_Polypeptide_chain_with_mutable_internal_coordinates()
	  \brief Builds an empty polypeptide chain*/
      T_Polypeptide_chain_with_mutable_internal_coordinates();

      /** \fn T_Polypeptide_chain_with_mutable_internal_coordinates(Molecular_model& m, Molecular_covalent_structure& s, const Conformation_type& c)
	  \brief Builds a polypeptide chain based on the biophysical information from the input model, the topology from the input covalent structure, and the geometry from the input conformation
	  \param m input biophysical model from the ESBTL
	  \param s input covalent structure
	  \param c input geometrical conformation
      */
      T_Polypeptide_chain_with_mutable_internal_coordinates(Molecular_model& m, Molecular_covalent_structure& s, const Conformation_type& c);

      //! @}
      //! \name Modifiers
      //! @{

    public:

      //! Add a residue as a rigid body
      inline void add_rigid_body(unsigned resn);

      //! Add a range of consecutive residues as a rigid body
      inline void add_rigid_body(unsigned begin, unsigned end);

      //! Add a range of arbitrary residues as a rigid body
      template <class InputIterator>
      inline void add_rigid_body(InputIterator begin, InputIterator end);

      //! Add a secondary structure as a rigid body
      inline void add_rigid_body(const Secondary_structure_element& ss);


      //! Rigidify all secondary structures in the chain
      inline void rigidify_secondary_structures();

      //! Set the length of the input bond and possibly recompute cartesian coordinates
      inline void set_bond_length(const Bond& b, const FT& length, bool recompute = false);

      //! Set the angle of the input valence angle and possibly recompute cartesian coordinates
      inline void set_valence_angle(const Bond_angle& a, const FT& angle, bool recompute = false);

      //! Set the angle of the input dihedral angle and possibly recompute cartesian coordinates
      inline void set_dihedral_angle(const Dihedral_angle& d, const FT& angle, bool recompute = false);

      //! \fn void set_conformation(const Conformation_type& C)
      //! \brief Modify the conformation
      //! \param C Reference to the new conformation 
      inline void set_conformation(const Conformation_type& C);

      //! Recompute the cartesian coordinates of the conformation from modified internal coordinates.
      inline void recompute_conformation(void);

      //! @}


    };//end class T_Polypeptide_chain_with_mutable_internal_coordinates

    //Implementation

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    class T_Polypeptide_chain_with_mutable_internal_coordinates<ParticleTraits, MolecularCovalentStructure, ConformationType>::
      Is_less_rep
    {
      const MolecularCovalentStructure* m_S;
    public:
      Is_less_rep(const MolecularCovalentStructure* S = NULL) : m_S(S) {}
      
      template <class Rep>
      bool operator()(Rep r1, Rep r2)const
      {
	assert(this->m_S != NULL);
	return this->m_S->get_cannonized_rep(r1) < this->m_S->get_cannonized_rep(r2);
      }
    };//end class Is_less_rep

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    class T_Polypeptide_chain_with_mutable_internal_coordinates<ParticleTraits, MolecularCovalentStructure, ConformationType>::
      Bond_Hash
    {
      const MolecularCovalentStructure* m_S;
    public:
      Bond_Hash(const MolecularCovalentStructure* S = NULL) : m_S(S) {}
      
	std::size_t operator()(const typename MolecularCovalentStructure::Bond_rep& B) const
	{
	      using boost::hash_value;
	      using boost::hash_combine;
      	      std::size_t seed = 0;
	      hash_combine(seed,hash_value(m_S->get_particle_rep(B,0)));
	      hash_combine(seed,hash_value(m_S->get_particle_rep(B,1)));
	      return seed;
	}
    };//end class Bond_hash

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    class T_Polypeptide_chain_with_mutable_internal_coordinates<ParticleTraits, MolecularCovalentStructure, ConformationType>::
      Bond_Angle_Hash
    {
      const MolecularCovalentStructure* m_S;
    public:
      Bond_Angle_Hash(const MolecularCovalentStructure* S = NULL) : m_S(S) {}

	std::size_t operator()(const typename MolecularCovalentStructure::Bond_angle_rep& B) const
	{
	      using boost::hash_value;
	      using boost::hash_combine;
      	      std::size_t seed = 0;
	      hash_combine(seed,hash_value(m_S->get_particle_rep(B,0)));
	      hash_combine(seed,hash_value(m_S->get_particle_rep(B,1)));
	      hash_combine(seed,hash_value(m_S->get_particle_rep(B,2)));
	      return seed;
	}
    };//end class Bond_Angle_Hash

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    class T_Polypeptide_chain_with_mutable_internal_coordinates<ParticleTraits, MolecularCovalentStructure, ConformationType>::
      Torsion_Angle_Hash
    {
    const MolecularCovalentStructure* m_S;
    public:

      Torsion_Angle_Hash(const MolecularCovalentStructure* S = NULL) : m_S(S) {}

	std::size_t operator()(const typename MolecularCovalentStructure::Torsion_angle_rep& B) const
	{
	      using boost::hash_value;
	      using boost::hash_combine;
	      std::size_t seed = 0;
	      hash_combine(seed,hash_value(m_S->get_particle_rep(B,0)));
	      hash_combine(seed,hash_value(m_S->get_particle_rep(B,1)));
	      hash_combine(seed,hash_value(m_S->get_particle_rep(B,2)));
	      hash_combine(seed,hash_value(m_S->get_particle_rep(B,3)));
	      return seed;
	}
    };;//end class Torsion_Angle_Hash

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    T_Polypeptide_chain_with_mutable_internal_coordinates<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    T_Polypeptide_chain_with_mutable_internal_coordinates()
      : Base(), m_cc(Base::get_covalent_structure())
    {
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    T_Polypeptide_chain_with_mutable_internal_coordinates<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    T_Polypeptide_chain_with_mutable_internal_coordinates(Molecular_model& m,
							  Molecular_covalent_structure& s,
							  const Conformation_type& c)
      : Base(m, s, c), m_lengths_map(12,Bond_Hash(&s)),
        m_bond_angles_map(12,Bond_Angle_Hash(&s)),
        m_dihedral_angles_map(12,Torsion_Angle_Hash(&s)),
        m_cc(s)
      {
	this->set_conformation(c);
      }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    void
    T_Polypeptide_chain_with_mutable_internal_coordinates<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    set_conformation(const Conformation_type& C)
    {
      Base::set_conformation(C);
      for(typename Base::Bond_iterator it = Base::bonds_begin(); it != Base::bonds_end(); it++)
	this->set_bond_length(*it, (*it).get_bond_length());
      for(typename Base::Bond_angle_iterator it = Base::bond_angles_begin(); it != Base::bond_angles_end(); it++)
	this->set_valence_angle(*it, (*it).get_valence_angle());
      for(typename Base::Dihedral_angle_iterator it = Base::dihedral_angles_begin(); it != Base::dihedral_angles_end(); it++)
	this->set_dihedral_angle(*it, (*it).get_dihedral_angle());
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    void
    T_Polypeptide_chain_with_mutable_internal_coordinates<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    add_rigid_body(unsigned resn)
    {
      Rigid_body rigid_body;
      for(typename Base::Residue_atoms_const_iterator it = Base::atoms_begin(Base::get_residue(resn)); it != Base::atoms_end(Base::get_residue(resn)); it++)
	rigid_body.push_back(Base::get_particle_rep(*it));
      this->m_cc.add_rigid_body(rigid_body);
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    void
    T_Polypeptide_chain_with_mutable_internal_coordinates<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    add_rigid_body(unsigned begin, unsigned end)
    {
      Rigid_body rigid_body;
      for(unsigned resn = begin; resn != end; resn++)
	for(typename Base::Residue_atoms_const_iterator it = Base::atoms_begin(Base::get_residue(resn)); it != Base::atoms_end(Base::get_residue(resn)); it++)
	  rigid_body.push_back(Base::get_particle_rep(*it));
      this->m_cc.add_rigid_body(rigid_body);
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    template <class InputIterator>
    void
    T_Polypeptide_chain_with_mutable_internal_coordinates<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    add_rigid_body(InputIterator begin, InputIterator end)
    {
      Rigid_body rigid_body;
      for(InputIterator it = begin; it != end; it++)
	for(typename Base::Residue_atoms_const_iterator jt = Base::atoms_begin(Base::get_residue(*it)); jt != Base::atoms_end(Base::get_residue(*it)); jt++)
	  rigid_body.push_back(Base::get_particle_rep(*jt));
      this->m_cc.add_rigid_body(rigid_body);
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    void
    T_Polypeptide_chain_with_mutable_internal_coordinates<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    add_rigid_body(const Secondary_structure_element& ss)
    {
      Rigid_body rigid_body;
      for(typename Base::SS_residues_const_iterator jt = Base::residues_of_ss_begin(ss); jt != Base::residues_of_ss_end(ss); jt++)
	for(typename Base::Residue_atoms_const_iterator kt = Base::atoms_begin(*jt); kt != Base::atoms_end(*jt); kt++)
	  rigid_body.push_back(Base::get_particle_rep(*kt));
      this->m_cc.add_rigid_body(rigid_body);
    }
    
    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    void
    T_Polypeptide_chain_with_mutable_internal_coordinates<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    rigidify_secondary_structures()
    {
      for(typename Base::Helices_const_iterator it = Base::helices_begin(); it != Base::helices_end(); it++)
	this->add_rigid_body(*it);
	      
      for(typename Base::Sheets_const_iterator it = Base::sheets_begin(); it != Base::sheets_end(); it++)
	for(typename Base::Strands_const_iterator jt = Base::strands_begin(*it); jt != Base::strands_end(*it); jt++)
	  this->add_rigid_body(*jt);
    }
    
    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    void
    T_Polypeptide_chain_with_mutable_internal_coordinates<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    set_bond_length(const Bond& b, const FT& length, bool recompute)
    {
      Bond_rep rep = Base::get_covalent_structure().get_bond_rep
	(Base::get_particle_rep(b.get_first_atom()),
	 Base::get_particle_rep(b.get_second_atom())).second;
         rep = Base::get_covalent_structure().get_cannonized_rep(rep);
      this->m_lengths_map[rep] = length;
      if(recompute)
	this->recompute_conformation();
    }
    
    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    void
    T_Polypeptide_chain_with_mutable_internal_coordinates<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    set_valence_angle(const Bond_angle& a, const FT& angle, bool recompute)
    {
      Bond_rep rep1 = Base::get_covalent_structure().get_bond_rep
	(Base::get_particle_rep(a.get_left_atom()),
	 Base::get_particle_rep(a.get_center_atom())).second;
      Bond_rep rep2 = Base::get_covalent_structure().get_bond_rep
	(Base::get_particle_rep(a.get_center_atom()),
	 Base::get_particle_rep(a.get_right_atom())).second;
      Bond_angle_rep rep = Base::get_covalent_structure().get_bond_angle_rep(rep1, rep2).second;
         rep = Base::get_covalent_structure().get_cannonized_rep(rep);
      this->m_bond_angles_map[rep] = angle;
      if(recompute)
	this->recompute_conformation();
    }
    
    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    void
    T_Polypeptide_chain_with_mutable_internal_coordinates<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    set_dihedral_angle(const Dihedral_angle& d, const FT& angle, bool recompute)
    {
      Bond_rep rep1 = Base::get_covalent_structure().get_bond_rep
	(Base::get_particle_rep(d.get_left_atom()),
	 Base::get_particle_rep(d.get_left_center_atom())).second;
      Bond_rep rep2 = Base::get_covalent_structure().get_bond_rep
	(Base::get_particle_rep(d.get_left_center_atom()),
	 Base::get_particle_rep(d.get_right_center_atom())).second;
      Bond_rep rep3 = Base::get_covalent_structure().get_bond_rep
	(Base::get_particle_rep(d.get_right_center_atom()),
	 Base::get_particle_rep(d.get_right_atom())).second;
      Torsion_angle_rep rep = Base::get_covalent_structure().get_torsion_angle_rep(rep1, rep2, rep3).second;
         rep = Base::get_covalent_structure().get_cannonized_rep(rep);
      this->m_dihedral_angles_map[rep] = angle;
      if(recompute)
	this->recompute_conformation();
    }
    
    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    void
    T_Polypeptide_chain_with_mutable_internal_coordinates<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    recompute_conformation(void)
    {
      Base::set_conformation(this->m_cc(this->m_lengths_map, this->m_bond_angles_map, this->m_dihedral_angles_map, Base::get_conformation()));
    }
    
  }//end namespace CSB
}//end namespace SBL

#endif
