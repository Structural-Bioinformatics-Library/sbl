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
//                 Romain Tetley <romain.tetley@inria.fr>
//                
//                

#ifndef _SBL_CSB_POLYPEPTIDE_CHAIN_REPRESENTATION_HPP_
#define _SBL_CSB_POLYPEPTIDE_CHAIN_REPRESENTATION_HPP_

#ifndef _ESBTL_DEFAULT_H_
#define _ESBTL_DEFAULT_H_
#include <ESBTL/default.h>
#endif

#ifndef _ESBTL_CGAL_EPIC_KERNEL_WITH_ATOM_H_
#define _ESBTL_CGAL_EPIC_KERNEL_WITH_ATOM_H_
#include <ESBTL/CGAL/EPIC_kernel_with_atom.h>
#endif

#ifndef _BOOST_ITERATOR_FILTER_ITERATOR_HPP_
#define _BOOST_ITERATOR_FILTER_ITERATOR_HPP_
#include <boost/iterator/filter_iterator.hpp>
#endif

#ifndef _CGAL_CARTESIAN_D_H
#include <CGAL/Cartesian_d.h>
#endif

#ifndef _SBL_CSB_MOLECULAR_PRIMITIVE_INTERNAL_COORDINATES_HPP_
#include <SBL/CSB/Molecular_primitive_internal_coordinates.hpp>
#endif

#ifndef _SBL_CSB_MOLECULAR_COVALENT_STRUCTURE_HPP_
#include <SBL/CSB/Molecular_covalent_structure.hpp>
#endif

#ifndef _SBL_PARTICLE_INFO_FOR_PROTEINS_HPP_
#include <SBL/CSB/Particle_info_for_proteins.hpp>
#endif

#ifndef _SBL_CSB_PROTEIN_REPRESENTATION_HPP_
#include <SBL/CSB/Protein_representation.hpp>
#endif

/** \file Polypeptide_chain_representation.hpp
   \brief A convenient wrapper for accessing all important protein information such as: the covalent structure,
   the conformation, the hierarchical info (residues, secondary structure elements, etc...).
   \author Frederic Cazals and Romain Tetley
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
    class T_Polypeptide_chain_representation;

    /**
       \sbl_add_package_main_class{Protein_representation, T_Polypeptide_chain_representation,
       Reprenstation of a single polypeptidic chain within a protein representation,
       \tparam ParticleTraits Traits class providing the particle type\, see package \sbl_ref_package{ParticleTraits}

       \tparam MolecularCovalentStructure Graph representation of a covalent structure.

       \tparam ConformationType Representation of a conformation as a point in dimension D\, where D is three times the number of particles in the conformation.

       }
    */
    template <class ParticleTraits,
              class MolecularCovalentStructure = SBL::CSB::T_Molecular_covalent_structure<SBL::CSB::T_Particle_info_for_proteins<ParticleTraits> >,
              class ConformationType = std::vector<ESBTL::CGAL::EPIC_kernel_with_atom::FT> >
    class T_Polypeptide_chain_representation
    {

      template <class T> friend class T_Protein_representation;

      //Types

    public:

      //! Traits class defining types related to a particle, see \sbl_ref_package{ParticleTraits}.
      typedef ParticleTraits                                                        Particle_traits;

      //! \copydoc SBL::CSB::T_Molecular_covalent_structure
      typedef MolecularCovalentStructure                                            Molecular_covalent_structure;

      //! Representation of a conformation, see package \sbl_ref_package{ConformationTraits}
      typedef ConformationType                                                      Conformation_type;

      //! The class itself
      typedef T_Polypeptide_chain_representation<Particle_traits,
                                                 Molecular_covalent_structure,
                                                 Conformation_type>                 Self;

    private:

      //Internal Classes

      class Is_Calpha;

      class Is_Phi_angle;

      class Is_Psi_angle;

      class Is_Omega_angle;

    public:

      //! \class Bond
      //! \brief Representation of a bond between two atoms.
      class Bond;

      //! \class Bond_angle
      //! \brief Representation of a valence angle between three atoms.
      class Bond_angle;

      //! \class Dihedral_angle
      //! \brief Representation of a proper dihedral angle between four atoms.
      class Dihedral_angle;

      //! \class Incident_atoms_iterator
      //! \brief Iterator through bonded atoms to an input atom.
      class Incident_atoms_iterator;

      //! \class Incident_atoms_const_iterator
      //! \brief Iterator through bonded atoms to an input atom (const).
      class Incident_atoms_const_iterator;

      //! \class Backbone_iterator
      //! \brief Iterator through the atoms of the polypeptide chain backbone.
      class Backbone_iterator;

      //! \class Backbone_const_iterator
      //! \brief Iterator through the atoms of the polypeptide chain backbone (const).
      class Backbone_const_iterator;

      //! \class Residue_atoms_iterator
      //! \brief Iterator through all the atoms of an input residue.
      class Residue_atoms_iterator;
      
      //! \class Residue_atoms_const_iterator
      //! \brief Iterator through all the atoms of an input residue (const).
      class Residue_atoms_const_iterator;

      //! \class Bond_iterator
      //! \brief Iterator through all the bonds in the polypeptide chain.
      class Bond_iterator;

      //! \class Bond_const_iterator
      //! \brief Iterator through all the bonds in the polypeptide chain (const).
      class Bond_const_iterator;

      //! \class Bond_angle_iterator
      //! \brief Iterator through all the valence angles in the polypeptide chain.
      class Bond_angle_iterator;

      //! \class Bond_angle_const_iterator
      //! \brief Iterator through all the valence angles in the polypeptide chain (const).
      class Bond_angle_const_iterator;

      //! \class Dihedral_angle_iterator
      //! \brief Iterator through all the proper dihedral angles in the polypeptide chain.
      class Dihedral_angle_iterator;

      //! \class Dihedral_angle_const_iterator
      //! \brief Iterator through all the proper dihedral angles in the polypeptide chain (const).
      class Dihedral_angle_const_iterator;

      //Internal types

    private:

      typedef SBL::Models::T_Conformation_traits<ConformationType>                  Conformation_traits;

      typedef typename Molecular_covalent_structure::Particle_info_traits           Particle_info_traits;

      typedef typename Molecular_covalent_structure::Particle_rep                   Particle_rep;

      typedef typename Molecular_covalent_structure::Bond_rep                       Bond_rep;

      typedef typename Molecular_covalent_structure::Bond_angle_rep                 Bond_angle_rep;

      typedef typename Molecular_covalent_structure::Torsion_angle_rep              Torsion_angle_rep;

      typedef typename Molecular_covalent_structure::Particles_iterator             Particles_iterator;

      typedef typename Molecular_covalent_structure::Incident_bonds_iterator        Incident_bonds_iterator;

      typedef std::pair<Particle_rep, Particle_rep>                                 Bond_pair;

      typedef typename std::map<unsigned, Particle_rep>                             Model_to_covalent_structure_map;

      typedef SBL::CSB::T_Molecular_primitive_internal_coordinates
      <Conformation_type, Molecular_covalent_structure>                             Internal_coordinates;

      //Public types

    public:

      //! Representation of the number type
      typedef typename ESBTL::CGAL::EPIC_kernel_with_atom::FT                       FT;

      //! Geometric representation of an atom, i.E a 3D point
      typedef typename  ESBTL::CGAL::EPIC_kernel_with_atom::Point_3                 Point_3;

      //! Biophysical representation of an atom
      typedef typename Particle_traits::Particle_type                               Atom;

      //! Biophysical representation of a protein, from \ESBTL
      typedef typename ParticleTraits::Molecular_system                             Molecular_system;
      
      //! Biophysical representation of a model of the protein, from \ESBTL
      typedef typename Molecular_system::Model                                      Molecular_model;

      //! Biophysical representation of a secondary structure, from \ESBTL
      typedef typename Molecular_system::Secondary_structure_element                Secondary_structure_element;

      //! Iterator through the helices, from \ESBTL
      typedef typename Molecular_system::Helices_const_iterator                     Helices_const_iterator;

      //! Iterator through the sheets, from \ESBTL
      typedef typename Molecular_system::Sheet_identifiers_const_iterator           Sheets_const_iterator;

      //! Iterator through a sheet, from \ESBTL
      typedef typename Molecular_system::Sheet_const_iterator                       Strands_const_iterator;

      //! Iterator through a sheet, from \ESBTL
      typedef typename Secondary_structure_element::Residues_const_iterator         SS_residues_const_iterator;

      //! Biophysical representation of a residue, from \ESBTL
      typedef typename Molecular_system::Residue                                    Residue;

      //! Iterator through all residues within the polypetide chain
      typedef typename Molecular_model::Residues_iterator                           Residues_iterator;

      //! Iterator through all residues within the polypetide chain (const)
      typedef typename Molecular_model::Residues_const_iterator                     Residues_const_iterator;

      //! Iterator through all atoms within the polypeptide chain
      typedef typename Molecular_model::Chain::Atoms_iterator                       Atoms_iterator;

      //! Iterator through all atoms within the polypeptide chain (const)
      typedef typename Molecular_model::Chain::Atoms_const_iterator                 Atoms_const_iterator;

      //! Iterator through all the c-alpha atoms within the polypeptide chain
      typedef boost::filter_iterator<Is_Calpha, Atoms_iterator>                     Calpha_iterator;

      //! Iterator through all the c-alpha atoms within the polypeptide chain (const)
      typedef boost::filter_iterator<Is_Calpha, Atoms_const_iterator>               Calpha_const_iterator;

      //! Iterator through all the phi dihedral angles within the polypeptide chain
      typedef boost::filter_iterator<Is_Phi_angle, Dihedral_angle_iterator>         Phi_iterator;

      //! Iterator through all the phi dihedral angles within the polypeptide chain (const)
      typedef boost::filter_iterator<Is_Phi_angle, Dihedral_angle_const_iterator>   Phi_const_iterator;

      //! Iterator through all the psi dihedral angles within the polypeptide chain
      typedef boost::filter_iterator<Is_Psi_angle, Dihedral_angle_iterator>         Psi_iterator;

      //! Iterator through all the psi dihedral angles within the polypeptide chain (const)
      typedef boost::filter_iterator<Is_Psi_angle, Dihedral_angle_const_iterator>   Psi_const_iterator;

      //! Iterator through all the omega dihedral angles within the polypeptide chain
      typedef boost::filter_iterator<Is_Omega_angle, Dihedral_angle_iterator>       Omega_iterator;

      //! Iterator through all the omega dihedral angles within the polypeptide chain (const)
      typedef boost::filter_iterator<Is_Omega_angle, Dihedral_angle_const_iterator> Omega_const_iterator;
      
      //! \name Attributes
      //! @{

    private:

      //! Contains the hierarchical info for proteins (SSE, Residues, Atoms)
      Molecular_model&                            m_model;

      //! The covalent structure of the protein
      Molecular_covalent_structure&               m_structure;

      //! The conformation of the protein
      Conformation_type                           m_conformation;

      //! The mapping from an ESBTL atom to its vertex in the covalent structure
      Model_to_covalent_structure_map             m_atom_map;

      //! The N-terminal residue of the chain
      const Residue*                              m_N_terminal;

      //! The C-terminal residue of the chain
      const Residue*                              m_C_terminal;

      //! The chain ID
      char                                        m_chain_id;

      //! The components of this chain, when there are multiple connected components
      std::vector<Molecular_covalent_structure>   m_components;

      //! The bounding residue ids for each component
      std::vector<std::pair<std::pair<int, char>, std::pair<int, char> > >           m_components_resids;

      //! @}
      //! \name Constructors
      //! @{

    public:

      /** \fn T_Polypeptide_chain_representation()
	  \brief Builds an empty polypeptide chain*/
      T_Polypeptide_chain_representation();

      /** \fn T_Polypeptide_chain_representation(Molecular_model& m, Molecular_covalent_structure& s, const Conformation_type& c)
	  \brief Builds a polypeptide chain based on the biophysical information from the input model, the topology from the input covalent structure, and the geometry from the input conformation
	  \param m input biophysical model from the ESBTL
	  \param s input covalent structure
	  \param c input geometrical conformation
      */
      T_Polypeptide_chain_representation(Molecular_model& m, Molecular_covalent_structure& s, const Conformation_type& c);

      //! @}
      //! \name Operators
      //! @{

    private:

      /** \fn Atom* operator[](const Particle_rep& p)
	  \brief Operator for allowing access to a particle given it's index in the covalent structure.
	  \param p Reference to the representation of the particle (or index) in the covalent structure.
	  \return Return a pointer to the particle in question. This in terms allows access to all the particle information through it's dedicated accessors.*/
      inline Atom* operator[](const Particle_rep& p); 

      /** \fn const Atom* operator[](const Particle_rep& p) const
	  \brief Operator for allowing access to a particle given it's index in the covalent structure.
	  \param p Reference to the representation of the particle (or index) in the covalent structure.
	  \return Return a pointer to the particle in question. This in terms allows access to all the particle information through it's dedicated accessors.*/
      inline const Atom* operator[](const Particle_rep& p) const; 

      //! \fn Bond_pair get_particles(const Bond_rep& b) const
      //! \brief Function to get the particle representations from a bond.
      //! \param b Reference to the representation of a bond
      //! in the covalent structure.
      //! \return Return a pair of particle representations (which are ment to be handled internally)
      inline Bond_pair get_particles(const Bond_rep& b) const;

      //! \fn Atom& get_atom(const std::string& atom_name, Residue& res)
      //! \brief Function to get the specified atom from the specified residue
      //! \param atom_name The name of the atom one wishes to get
      //! \param res The residue from which one wishes to get the atom
      //! \return Return a const reference toward the specified atom
      inline Atom& get_atom(const std::string& atom_name, Residue& res);

      //! \fn const Atom& get_atom(const std::string& atom_name, const Residue& res) const
      //! \brief Function to get the specified atom from the specified residue
      //! \param atom_name The name of the atom one wishes to get
      //! \param res The residue from which one wishes to get the atom
      //! \return Return a const reference toward the specified atom
      inline const Atom& get_atom(const std::string& atom_name, const Residue& res) const;

      //! @}
      //! \name Accessors
      //! @{

    public:
      
      //! \fn const Residue& get_residue(unsigned resn) const
      //! \brief Function to get the residue specified by its residue sequence number
      inline const Residue& get_residue(unsigned resn) const;

      
      //! \fn char get_chain_id() const
      //! \return Return the polypeptide chain ID
      char get_chain_id()const;

      //! \fn FT get_x(const Atom& a) const
      //! \brief Operator for allowing access to the x coordinate of a particle
      //! in the current conformation
      //! \param a Reference to the particle in question 
      //! \return Return it's x coordinate as float type
      inline FT get_x(const Atom& a)const;

      //! \fn FT get_y(const Atom& a) const
      //! \brief Operator for allowing access to the y coordinate of a particle
      //! in the current conformation
      //! \param a Reference to the particle in question 
      //! \return Return it's y coordinate as float type
      inline FT get_y(const Atom& a)const;

      //! \fn FT get_z(const Atom& a) const
      //! \brief Operator for allowing access to the z coordinate of a particle
      //! in the current conformation
      //! \param a Reference to the particle in question 
      //! \return Return it's z coordinate as float type
      inline FT get_z(const Atom& a)const;

      //! \fn FT& get_x(const Atom& a)
      //! \brief Operator for allowing access to the x coordinate of a particle
      //! in the current conformation
      //! \param a Reference to the particle in question 
      //! \return Return it's x coordinate as float type
      inline FT& get_x(const Atom& a);

      //! \fn FT& get_y(const Atom& a)
      //! \brief Operator for allowing access to the y coordinate of a particle
      //! in the current conformation
      //! \param a Reference to the particle in question 
      //! \return Return it's y coordinate as float type
      inline FT& get_y(const Atom& a);

      //! \fn FT& get_z(const Atom& a)
      //! \brief Operator for allowing access to the z coordinate of a particle
      //! in the current conformation
      //! \param a Reference to the particle in question 
      //! \return Return it's z coordinate as float type
      inline FT& get_z(const Atom& a);

      //! \fn Point_3 get_coordinates(const Atom& a) const
      //! \brief Operator for allowing access to the coordinates of a particle
      //! in the current conformation
      //! \param a Reference to the particle in question 
      //! \return Return it's coordinates as a CGAL::Point_3
      inline Point_3 get_coordinates(const Atom& a)const;


      //! \fn Point_3 compute_heavy_atoms_center_of_mass(int cc = -1)const
      //! \brief Compute the center of mass of heavy atoms of the whole chain or of a connected component
      //! \return Return the COM as a CGAL::Point_3
      inline Point_3 compute_heavy_atoms_center_of_mass(int cc = -1)const;


      //! \fn unsigned get_number_of_embedded_particles(int cc = -1)const
      //! \brief Return the number of embedded particles in the chain or in one component
      //! \return Return the particle count as an unsigned
      inline unsigned get_number_of_embedded_particles(int cc = -1)const;

      //! \fn bool is_fully_embedded(int cc = -1)const
      //! \brief Return true iff all particles in the chain or in a component are embedded
      //! \return Return true iff all particles are embedded
      inline bool is_fully_embedded(int cc = -1)const;

      //! \fn FT get_phi_angle(const Residue& res) const 
      //! \brief Return the phi angle associated to a residue.
      //! \param res A const ref to the residue in question.
      //! \return Return phi value as float type
      inline FT get_phi_angle(const Residue& res) const;

      //! \fn FT get_psi_angle(const Residue& res) const 
      //! \brief Return the psi angle associated to a residue.
      //! \param res A const ref to the residue in question.
      //! \return Return psi value as float type
      inline FT get_psi_angle(const Residue& res) const;

      //! \fn FT get_omega_angle(const Residue& res) const 
      //! \brief Return the omega angle associated to a residue.
      //! \param res A const ref to the residue in question.
      //! \return Return omega value as float type
      inline FT get_omega_angle(const Residue& res) const;

      //! \fn FT get_phi_angle(unsigned resn) const 
      //! \brief Return the phi angle associated to a residue.
      //! \param resn The residue sequence number of the residue in question
      //! \return Return phi value as float type
      inline FT get_phi_angle(unsigned resn) const;

      //! \fn FT get_psi_angle(unsigned resn) const 
      //! \brief Return the psi angle associated to a residue.
      //! \param resn The residue sequence number of the residue in question
      //! \return Return psi value as float type
      inline FT get_psi_angle(unsigned resn) const;

      //! \fn FT get_omega_angle(unsigned resn) const 
      //! \brief Return the omega angle associated to a residue.
      //! \param resn The residue sequence number of the residue in question
      //! \return Return omega value as float type
      inline FT get_omega_angle(unsigned resn) const;

      //! \fn unsigned get_number_of_bonds(int cc = -1)const
      //! \brief Return the number of bonds in the chain or in a component
      //! \return Return the bond count as an unsigned
      inline unsigned get_number_of_bonds(int cc = -1)const;

      //! \fn unsigned get_number_of_embedded_bonds(int cc = -1)const
      //! \brief Return the number of embedded bonds in the chain or in a component
      //! \return Return the bond count as an unsigned
      inline unsigned get_number_of_embedded_bonds(int cc = -1)const;

      //! \fn unsigned get_number_of_particles(int cc = -1)const
      //! \brief Return the total number of particles
      //! \return Return the particle count as an unsigned
      inline unsigned get_number_of_particles(int cc = -1)const;

      //! \fn unsigned get_number_of_components()const
      //! \brief Return the number of connected components
      //! \return Return the number of connected components
      inline unsigned get_number_of_components()const;

      //! \fn const Residue& get_first_residue(int cc = -1)const
      //! \brief Return the first residue of the chain or of the component
      //! \return Return the first residue
      inline const Residue& get_first_residue(int cc = -1)const;

      //! \fn const Residue& get_last_residue(int cc = -1)const
      //! \brief Return the last residue of the chain or of the component
      //! \return Return the last residue
      inline const Residue& get_last_residue(int cc = -1)const;

      //! \fn Particle_rep get_particle_rep(const Atom& a)const
      //! \brief (deprecated) Return the atom representation of the input within the covalent structure
      //! \param a Input atom
      //! \return Atom representation within the covalent structure
      inline Particle_rep get_particle_rep(const Atom& a)const;

      //! \fn const Molecular_covalent_structure& get_covalent_structure()const
      //! \brief Return the underlying covalent structure
      //! \return Underlying covalent structure
      inline const Molecular_covalent_structure& get_covalent_structure()const;

      //! \fn const Molecular_covalent_structure& get_covalent_structure_component(int cc)const
      //! \brief Return the ith underlying covalent structure component
      //! \return ith Underlying covalent structure component
      inline const Molecular_covalent_structure& get_covalent_structure_component(int cc)const;

      //! \fn const Conformation_type& get_conformation()const
      //! \brief Return the underlying geometrical conformation
      //! \return Underlying conformation
      inline const Conformation_type& get_conformation()const;

      //! @}
      //! \name Modifiers
      //! @{

    public:

      //! \fn void set_conformation(const Conformation_type& C)
      //! \brief Modify the conformation
      //! \param C Reference to the new conformation 
      inline void set_conformation(const Conformation_type& C);

      //! @}
      //! \name Internal modifiers
      //! @{

    private:

      //! \fn void build_model_to_covalent_structure_mapping()
      //! \brief Build the mapping from the ESBTL atoms to their vertices in the
      //! covalent structure
      inline void build_model_to_covalent_structure_mapping();

      //! \fn void find_N_and_C_terminal_residues()
      //! \brief Find the N and C terminal residues for later computations
      inline void find_N_and_C_terminal_residues();

      //! @}
      //! \name Iterators
      //! @{

    private:

      //! \fn Particles_iterator particles_begin()const
      //! \brief For simplifying access to the covalent structure
      //! iterators.
      //! \return Return the begin iterator for particles from the covalent structure.
      inline Particles_iterator particles_begin()const;

      //! \fn Particles_iterator particles_end()const
      //! \brief For simplifying access to the covalent structure
      //! iterators.
      //! \return Return the end iterator for particles from the covalent structure.
      inline Particles_iterator particles_end()const;

      //! \fn Incident_atoms_iterator incident_atoms_begin(const Particle_rep& p) 
      //! \brief Internal function to initialize incident atoms iterator with a particle rep.
      //! \param p Reference to the representation of a particle
      //! in question.
      //! \return Return the begin iterator for the incident atoms of p
      inline Incident_atoms_iterator incident_atoms_begin(const Particle_rep& p);

      //! \fn Incident_atoms_iterator incident_atoms_end(const Particle_rep& p) 
      //! \brief Internal function to initialize incident atoms iterator with a particle rep.
      //! \param p Reference to the representation of a particle
      //! in question.
      //! \return Return the end iterator for the incident atoms of p
      inline Incident_atoms_iterator incident_atoms_end(const Particle_rep& p);


      //! \fn Incident_atoms_const_iterator incident_atoms_begin(const Particle_rep& p) const 
      //! \brief Internal function to initialize incident atoms iterator with a particle rep.
      //! \param p Reference to the representation of a particle
      //! in question.
      //! \return Return the begin iterator for the incident atoms of p
      inline Incident_atoms_const_iterator incident_atoms_begin(const Particle_rep& p) const;

      //! \fn Incident_atoms_const_iterator incident_atoms_end(const Particle_rep& p) const 
      //! \brief Internal function to initialize incident atoms iterator with a particle rep.
      //! \param p Reference to the representation of a particle
      //! in question.
      //! \return Return the end iterator for the incident atoms of p
      inline Incident_atoms_const_iterator incident_atoms_end(const Particle_rep& p) const;


    public:

      //! \fn Incident_atoms_iterator incident_atoms_begin(const Atom& a)
      //! \brief Function to initialize incident atoms iterator.
      //! \param a Reference to the atom in question.
      //! \return Return the begin iterator for the incident atoms of a
      inline Incident_atoms_iterator incident_atoms_begin(const Atom& a);

      //! \fn Incident_atoms_iterator incident_atoms_end(const Atom& a)
      //! \brief Function to initialize incident atoms iterator.
      //! \param a Reference to the atom in question.
      //! \return Return the end iterator for the incident atoms of a
      inline Incident_atoms_iterator incident_atoms_end(const Atom& a);

      //! \fn Incident_atoms_const_iterator incident_atoms_begin(const Atom& a) const 
      //! \brief Function to initialize incident atoms iterator.
      //! \param a Reference to the atom in question.
      //! \return Return the begin iterator for the incident atoms of a
      inline Incident_atoms_const_iterator incident_atoms_begin(const Atom& a) const;

      //! \fn Incident_atoms_const_iterator incident_atoms_end(const Atom& a) const 
      //! \brief Function to initialize incident atoms iterator.
      //! \param a Reference to the atom in question.
      //! \return Return the end iterator for the incident atoms of a
      inline Incident_atoms_const_iterator incident_atoms_end(const Atom& a) const;

      //! \fn Residues_iterator residues_begin()
      //! \brief Function to initialize residues iterator
      //! \return Return the begin iterator for the residues from the molecular chain.
      inline Residues_iterator residues_begin();

      //! \fn Residues_iterator residues_end()
      //! \brief Function to initialize residues iterator
      //! \return Return the end iterator for the residues from the molecular chain.
      inline Residues_iterator residues_end();

      //! \fn Residues_const_iterator residues_begin()const
      //! \brief Function to initialize residues iterator
      //! \return Return the begin iterator for the residues from the molecular chain.
      inline Residues_const_iterator residues_begin()const;

      //! \fn Residues_const_iterator residues_end()const
      //! \brief Function to initialize residues iterator
      //! \return Return the end iterator for the residues from the molecular chain.
      inline Residues_const_iterator residues_end()const;

      //! \fn Helices_const_iterator helices_begin()const
      //! \brief Function to initialize helices iterator
      //! \return Return the begin iterator for the helices from the molecular chain.
      inline Helices_const_iterator helices_begin()const;

      //! \fn Helices_const_iterator helices_end()const
      //! \brief Function to initialize helices iterator
      //! \return Return the end iterator for the helices from the molecular chain.
      inline Helices_const_iterator helices_end()const;

      //! \fn Sheets_const_iterator sheets_begin()const
      //! \brief Function to initialize sheets iterator
      //! \return Return the begin iterator for the sheets from the molecular chain.
      inline Sheets_const_iterator sheets_begin()const;

      //! \fn Sheets_const_iterator sheets_end()const
      //! \brief Function to initialize sheets iterator
      //! \return Return the end iterator for the shets from the molecular chain.
      inline Sheets_const_iterator sheets_end()const;

      //! \fn Strands_const_iterator strands_begin(const std::string& sheet_id)const
      //! \brief Function to initialize strands of a sheet iterator
      //! \return Return the begin iterator for the strands of a sheet from the molecular chain.
      inline Strands_const_iterator strands_begin(const std::string& sheet_id)const;

      //! \fn Strands_const_iterator strands_end(const std::string& sheet_id)const
      //! \brief Function to initialize strands of a sheet iterator
      //! \return Return the end iterator for the strands of a sheet from the molecular chain.
      inline Strands_const_iterator strands_end(const std::string& sheet_id)const;

      //! \fn SS_residues_const_iterator residues_of_ss_begin(const Secondary_structure_element& ss)const
      //! \brief Function to initialize residues of secondary structure iterator
      //! \return Return the begin iterator for the residues of a secondary structure from the molecular chain.
      inline SS_residues_const_iterator residues_of_ss_begin(const Secondary_structure_element& ss)const;

      //! \fn SS_residues_const_iterator residues_of_ss_end(const Secondary_structure_element& ss)const
      //! \brief Function to initialize residues of secondary structure iterator
      //! \return Return the end iterator for the residues of a secondary structure from the molecular chain.
      inline SS_residues_const_iterator residues_of_ss_end(const Secondary_structure_element& ss)const;

      //! \fn Atoms_iterator atoms_begin()
      //! \brief For iterating on atoms.
      //! \return Return the begin iterator for atoms.
      inline Atoms_iterator atoms_begin(); 

      //! \fn Atoms_iterator atoms_end()
      //! \brief For iterating on atoms.
      //! \return Return the end iterator for atoms.
      inline Atoms_iterator atoms_end(); 

      //! \fn Atoms_const_iterator atoms_begin()const
      //! \brief For iterating on atoms.
      //! \return Return the begin iterator for atoms.
      inline Atoms_const_iterator atoms_begin()const; 

      //! \fn Atoms_const_iterator atoms_end()const
      //! \brief For iterating on atoms.
      //! \return Return the end iterator for atoms.
      inline Atoms_const_iterator atoms_end()const; 

      //! \fn Residue_atoms_iterator atoms_begin(Residue& res)
      //! \brief For iterating on atoms of a residue.
      //! \return Return the begin iterator for atoms.
      inline Residue_atoms_iterator atoms_begin(Residue& res); 

      //! \fn Residue_atoms_iterator atoms_end(Residue& res)
      //! \brief For iterating on atoms of a residue.
      //! \return Return the end iterator for atoms.
      inline Residue_atoms_iterator atoms_end(Residue& res); 

      //! \fn Residue_atoms_const_iterator atoms_begin(const Residue& res) const
      //! \brief For iterating on atoms of a residue.
      //! \return Return the begin iterator for atoms.
      inline Residue_atoms_const_iterator atoms_begin(const Residue& res) const; 

      //! \fn Residue_atoms_const_iterator atoms_end(const Residue& res) const
      //! \brief For iterating on atoms of a residue.
      //! \return Return the end iterator for atoms.
      inline Residue_atoms_const_iterator atoms_end(const Residue& res) const; 

      //! \fn Backbone_iterator backbone_begin(int cc = -1)
      //! \brief For iterating on the back bone of the chain or its component.
      //! \return Return the begin iterator for the back bone.
      inline Backbone_iterator backbone_begin(int cc = -1);

      //! \fn Backbone_iterator backbone_end(int cc = -1)
      //! \brief For iterating on the back bonee of the chain or its component.
      //! \return Return the end iterator for the back bone.
      inline Backbone_iterator backbone_end(int cc = -1); 

      //! \fn Backbone_const_iterator backbone_begin(int cc = -1) const
      //! \brief For iterating on the back bonee of the chain or its component.
      //! \return Return the begin iterator for the back bone.
      inline Backbone_const_iterator backbone_begin(int cc = -1) const;

      //! \fn Backbone_iterator backbone_end(int cc = -1) const
      //! \brief For iterating on the back bonee of the chain or its component.
      //! \return Return the end iterator for the back bone.
      inline Backbone_const_iterator backbone_end(int cc = -1) const; 

      //! \fn Calpha_iterator calphas_begin() 
      //! \brief For iterating on the calphas of the protein.
      //! \return Return the begin iterator for the calphas.
      inline Calpha_iterator calphas_begin();

      //! \fn Calpha_iterator calphas_end() 
      //! \brief For iterating on the calphas of the protein.
      //! \return Return the end iterator for the calphas.
      inline Calpha_iterator calphas_end(); 

      //! \fn Calpha_const_iterator calphas_begin() const
      //! \brief For iterating on the calphas of the protein.
      //! \return Return the begin iterator for the calphas.
      inline Calpha_const_iterator calphas_begin() const;

      //! \fn Calpha_const_iterator calphas_end() const
      //! \brief For iterating on the calphas of the protein.
      //! \return Return the end iterator for the calphas.
      inline Calpha_const_iterator calphas_end() const; 

      //! \fn Bond_iterator bonds_begin()
      //! \brief For iterating on the bonds of the protein.
      //! \return Return the begin iterator for the bonds.
      inline Bond_iterator bonds_begin();

      //! \fn Bond_iterator bonds_end()
      //! \brief For iterating on the bonds of the protein.
      //! \return Return the end iterator for the bonds.
      inline Bond_iterator bonds_end(); 

      //! \fn Bond_const_iterator bonds_begin() const
      //! \brief For iterating on the bonds of the protein.
      //! \return Return the begin iterator for the bonds.
      inline Bond_const_iterator bonds_begin() const;

      //! \fn Bond_const_iterator bonds_end() const
      //! \brief For iterating on the bonds of the protein.
      //! \return Return the end iterator for the bonds.
      inline Bond_const_iterator bonds_end() const; 

      //! \fn Bond_angle_iterator bond_angles_begin()
      //! \brief For iterating on the bond angles of the protein.
      //! \return Return the begin iterator for the bond angles.
      inline Bond_angle_iterator bond_angles_begin();

      //! \fn Bond_angle_iterator bond_angles_end()
      //! \brief For iterating on the bond angles of the protein.
      //! \return Return the end iterator for the bond angles.
      inline Bond_angle_iterator bond_angles_end(); 

      //! \fn Bond_angle_const_iterator bond_angles_begin() const
      //! \brief For iterating on the bond angles of the protein.
      //! \return Return the begin iterator for the bond angles.
      inline Bond_angle_const_iterator bond_angles_begin() const;

      //! \fn Bond_angle_const_iterator bond_angles_end() const
      //! \brief For iterating on the bond angles of the protein.
      //! \return Return the end iterator for the bond angles.
      inline Bond_angle_const_iterator bond_angles_end() const; 

      //! \fn Dihedral_angle_iterator dihedral_angles_begin()
      //! \brief For iterating on the dihedral angles of the protein.
      //! \return Return the begin iterator for the dihedral angles.
      inline Dihedral_angle_iterator dihedral_angles_begin();

      //! \fn Dihedral_angle_iterator dihedral_angles_end()
      //! \brief For iterating on the dihedral angles of the protein.
      //! \return Return the end iterator for the dihedral angles.
      inline Dihedral_angle_iterator dihedral_angles_end(); 

      //! \fn Dihedral_angle_const_iterator dihedral_angles_begin() const
      //! \brief For iterating on the dihedral angles of the protein.
      //! \return Return the begin iterator for the dihedral angles.
      inline Dihedral_angle_const_iterator dihedral_angles_begin() const;

      //! \fn Dihedral_angle_const_iterator dihedral_angles_end() const
      //! \brief For iterating on the dihedral angles of the protein.
      //! \return Return the end iterator for the dihedral angles.
      inline Dihedral_angle_const_iterator dihedral_angles_end() const; 

      //! \fn Phi_iterator phi_angles_begin() 
      //! \brief For iterating on the phi angles of the protein.
      //! \return Return the begin iterator for the phi angles.
      inline Phi_iterator phi_angles_begin();

      //! \fn Phi_iterator phi_angles_end()
      //! \brief For iterating on the phi angles of the protein.
      //! \return Return the end iterator for the phi angles.
      inline Phi_iterator phi_angles_end();

      //! \fn Phi_const_iterator phi_angles_begin() const
      //! \brief For iterating on the phi angles of the protein.
      //! \return Return the begin iterator for the phi angles.
      inline Phi_const_iterator phi_angles_begin() const;

      //! \fn Phi_const_iterator phi_angles_end() const
      //! \brief For iterating on the phi angles of the protein.
      //! \return Return the end iterator for the phi angles.
      inline Phi_const_iterator phi_angles_end() const;

      //! \fn Psi_iterator psi_angles_begin() 
      //! \brief For iterating on the psi angles of the protein.
      //! \return Return the begin iterator for the psi angles.
      inline Psi_iterator psi_angles_begin();

      //! \fn Psi_iterator psi_angles_end()
      //! \brief For iterating on the psi angles of the protein.
      //! \return Return the end iterator for the phi angles.
      inline Psi_iterator psi_angles_end();

      //! \fn Psi_const_iterator psi_angles_begin() const
      //! \brief For iterating on the psi angles of the protein.
      //! \return Return the begin iterator for the psi angles.
      inline Psi_const_iterator psi_angles_begin() const;

      //! \fn Psi_const_iterator psi_angles_end() const
      //! \brief For iterating on the psi angles of the protein.
      //! \return Return the end iterator for the phi angles.
      inline Psi_const_iterator psi_angles_end() const;

      //! \fn Omega_iterator omega_angles_begin() 
      //! \brief For iterating on the omega angles of the protein.
      //! \return Return the begin iterator for the omega angles.
      inline Omega_iterator omega_angles_begin();

      //! \fn Omega_iterator omega_angles_end() 
      //! \brief For iterating on the omega angles of the protein.
      //! \return Return the end iterator for the omega angles.
      inline Omega_iterator omega_angles_end();

      //! \fn Omega_const_iterator omega_angles_begin() const
      //! \brief For iterating on the omega angles of the protein.
      //! \return Return the begin iterator for the omega angles.
      inline Omega_const_iterator omega_angles_begin() const;

      //! \fn Omega_const_iterator omega_angles_end() const
      //! \brief For iterating on the omega angles of the protein.
      //! \return Return the end iterator for the omega angles.
      inline Omega_const_iterator omega_angles_end() const;

    };//end class T_Polypeptide_chain_representation

    //Implementation

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    class T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::Bond
    {

    private:

      friend class T_Polypeptide_chain_representation;

      const Self* m_P;

      boost::tuple<const Atom&, const Atom&> m_bond;

      Bond(const Atom& a, const Atom& b, const Self* P)
        : m_P(P),
          m_bond(a, b)
      { }

    public:

      Bond(const Bond& other)
        : m_P(other.m_P),
          m_bond(boost::get<0>(other.m_bond), boost::get<1>(other.m_bond))
      { }

      //! Access to the first atom in the bond
      const Atom& get_first_atom() const
      {
        return boost::get<0>(this->m_bond);
      }

      //! Access to the second atom in the bond
      const Atom& get_second_atom() const
      {
        return boost::get<1>(this->m_bond);
      }

      //! Access to the length of the bond
      FT get_bond_length() const
      {
        const Atom& a = boost::get<0>(this->m_bond);
        const Atom& b = boost::get<1>(this->m_bond);
        return CGAL::sqrt(CGAL::squared_distance(this->m_P->get_coordinates(a), this->m_P->get_coordinates(b)));
      }

      //! Lexicographical order on bonds
      bool operator<(const Bond& other) const
      {
	Particle_rep a1 = this->m_P->get_particle_rep(boost::get<0>(this->m_bond));
	Particle_rep b1 = this->m_P->get_particle_rep(boost::get<1>(this->m_bond));
	if(b1 < a1)
	  std::swap(a1, b1);
	Particle_rep a2 = other.m_P->get_particle_rep(boost::get<0>(other.m_bond));
	Particle_rep b2 = other.m_P->get_particle_rep(boost::get<1>(other.m_bond));
	if(b2 < a2)
	  std::swap(a2, b2);
	if(a1 != a2)
	  return a1 < a2;
	else
	  return b1 < b2;
      }
    };//end class Bond

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    class T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::Is_Calpha
    {
    public:

      bool operator()(const Atom& a)const
      {
        return a.atom_name().compare("CA") == 0;
      }
    };//end class Is_Calpha

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    class T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::Is_Phi_angle
    {
    public:

      bool operator()(const Dihedral_angle& t)const
      {
        return ((t.get_left_atom().atom_name().compare("C") == 0) && (t.get_left_center_atom().atom_name().compare("N") == 0) && (t.get_right_center_atom().atom_name().compare("CA") == 0) && (t.get_right_atom().atom_name().compare("C") == 0));
      }
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    class T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::Is_Psi_angle
    {
    public:

      bool operator()(const Dihedral_angle& t)const
      {
        return ((t.get_left_atom().atom_name().compare("CA") == 0) && (t.get_left_center_atom().atom_name().compare("C") == 0) && (t.get_right_center_atom().atom_name().compare("N") == 0) && (t.get_right_atom().atom_name().compare("CA") == 0));
      }
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    class T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::Is_Omega_angle
    {
    public:

      bool operator()(const Dihedral_angle& t)const
      {
        return ((t.get_left_atom().atom_name().compare("N") == 0) && (t.get_left_center_atom().atom_name().compare("CA") == 0) && (t.get_right_center_atom().atom_name().compare("C") == 0) && (t.get_right_atom().atom_name().compare("N") == 0));
      }
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    class T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::Bond_angle
    {

    private:

      friend class T_Polypeptide_chain_representation;

      const Self* m_P;

      boost::tuple<const Atom&, const Atom&, const Atom&> m_bond_angle;

      Internal_coordinates m_ic;

      Bond_angle(const Atom& a, const Atom& b, const Atom& c, const Self* P)
        : m_P(P),
          m_bond_angle(a, b, c)
      {}


    public:

      Bond_angle(const Bond_angle& other)
        : m_P(other.m_P),
          m_bond_angle(boost::get<0>(other.m_bond_angle), boost::get<1>(other.m_bond_angle), boost::get<1>(other.m_bond_angle))
      {}

      //! Return the bond at the left of the angle.
      Bond get_left_bond() 
      {
        return Bond(boost::get<0>(this->m_bond_angle), boost::get<1>(this->m_bond_angle));
      }

      //! Return the bond at the right of the angle.
      Bond get_right_bond() 
      {
        return Bond(boost::get<1>(this->m_bond_angle), boost::get<2>(this->m_bond_angle));
      }

      //! Return the leftmost atom.
      const Atom& get_left_atom() const
      {
        return boost::get<0>(this->m_bond_angle);
      }

      //! Return the central atom.
      const Atom& get_center_atom() const
      {
        return boost::get<1>(this->m_bond_angle);
      }

      //! Return the rightmost atom.
      const Atom& get_right_atom() const
      {
        return boost::get<2>(this->m_bond_angle);
      }

      //! Return the value of this angle.
      FT get_valence_angle() const
      {
        //get the internal particle reps
        Particle_rep a = this->m_P->m_atom_map.at(boost::get<0>(this->m_bond_angle).atom_serial_number());
        Particle_rep b = this->m_P->m_atom_map.at(boost::get<1>(this->m_bond_angle).atom_serial_number());
        Particle_rep c = this->m_P->m_atom_map.at(boost::get<2>(this->m_bond_angle).atom_serial_number());

        //get the interal bond reps
        std::pair<bool, Bond_rep> bond1 = this->m_P->m_structure.get_bond_rep(a, b);
        std::pair<bool, Bond_rep> bond2 = this->m_P->m_structure.get_bond_rep(b, c);
        assert(bond1.first && bond2.first);

        //get the internal bond angle rep
        std::pair<bool, Bond_angle_rep> bond_angle = this->m_P->m_structure.get_bond_angle_rep(bond1.second, bond2.second);

        //return the valence angle
        return this->m_ic.get_valence_angle(this->m_P->m_conformation, this->m_P->m_structure, bond_angle.second);
      }

      //! Lexicographical order on bond angles
      bool operator<(const Bond_angle& other) const
      {
	Particle_rep a1 = this->m_P->get_particle_rep(boost::get<0>(this->m_bond_angle));
	Particle_rep b1 = this->m_P->get_particle_rep(boost::get<1>(this->m_bond_angle));
	Particle_rep c1 = this->m_P->get_particle_rep(boost::get<2>(this->m_bond_angle));
	if(c1 < a1)
	  std::swap(a1, c1);
	Particle_rep a2 = other.m_P->get_particle_rep(boost::get<0>(other.m_bond_angle));
	Particle_rep b2 = other.m_P->get_particle_rep(boost::get<1>(other.m_bond_angle));
	Particle_rep c2 = other.m_P->get_particle_rep(boost::get<2>(other.m_bond_angle));
	if(c2 < a2)
	  std::swap(a2, c2);
	if(a1 != a2)
	  return a1 < a2;
	else if(b1 != b2)
	  return b1 < b2;
	else
	  return c1 < c2;
      }

    };//end class Bond_angle

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    class T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::Dihedral_angle
    {

    private:

      friend class T_Polypeptide_chain_representation;

      const Self* m_P;

      boost::tuple<const Atom&, const Atom&, const Atom&, const Atom&> m_dihedral_angle;

      Internal_coordinates m_ic;

      Dihedral_angle(const Atom& a, const Atom& b, const Atom& c, const Atom& d, const Self* P)
        : m_P(P),
          m_dihedral_angle(a, b, c, d)
      {}


    public:

      Dihedral_angle(const Dihedral_angle& other)
        : m_P(other.m_P),
          m_dihedral_angle(boost::get<0>(other.m_dihedral_angle), boost::get<1>(other.m_dihedral_angle), boost::get<1>(other.m_dihedral_angle), boost::get<3>(other.m_dihedral_angle))
      {}

      //! Return the leftmost bond
      Bond get_left_bond()  
      {
        return Bond(boost::get<0>(this->m_dihedral_angle), boost::get<1>(this->m_dihedral_angle));
      }

      //! Return the central bond
      Bond get_center_bond() 
      {
        return Bond(boost::get<1>(this->m_dihedral_angle), boost::get<2>(this->m_dihedral_angle));
      }

      //! Return the rightmost bond
      Bond get_right_bond() 
      {
        return Bond(boost::get<2>(this->m_dihedral_angle), boost::get<3>(this->m_dihedral_angle));
      }

      //! Return the leftmost atom
      const Atom& get_left_atom() const
      {
        return boost::get<0>(this->m_dihedral_angle);
      }

      //! Return the second left atom
      const Atom& get_left_center_atom() const
      {
        return boost::get<1>(this->m_dihedral_angle);
      }

      //! Return the second right atom
      const Atom& get_right_center_atom() const
      {
        return boost::get<2>(this->m_dihedral_angle);
      }

      //! Return the rightmost atom
      const Atom& get_right_atom() const
      {
        return boost::get<3>(this->m_dihedral_angle);
      }

      //! Return the value of this angle
      FT get_dihedral_angle() const
      {
        //get the internal particle reps
        Particle_rep a = this->m_P->m_atom_map.at(boost::get<0>(this->m_dihedral_angle).atom_serial_number());
        Particle_rep b = this->m_P->m_atom_map.at(boost::get<1>(this->m_dihedral_angle).atom_serial_number());
        Particle_rep c = this->m_P->m_atom_map.at(boost::get<2>(this->m_dihedral_angle).atom_serial_number());
        Particle_rep d = this->m_P->m_atom_map.at(boost::get<3>(this->m_dihedral_angle).atom_serial_number());

        //get the interal bond reps
        std::pair<bool, Bond_rep> bond1 = this->m_P->m_structure.get_bond_rep(a, b);
        std::pair<bool, Bond_rep> bond2 = this->m_P->m_structure.get_bond_rep(b, c);
        std::pair<bool, Bond_rep> bond3 = this->m_P->m_structure.get_bond_rep(c, d);
        assert(bond1.first && bond2.first && bond3.first);

        //get the internal bond angle rep
        std::pair<bool, Torsion_angle_rep> dihedral_angle = this->m_P->m_structure.get_torsion_angle_rep(bond1.second, bond2.second, bond3.second);

        //return the valence angle
        return this->m_ic.get_dihedral_angle(this->m_P->m_conformation, this->m_P->m_structure, dihedral_angle.second);
      }

      //! Lexicographical order on dihedral angles
      bool operator<(const Dihedral_angle& other) const
      {
	Particle_rep a1 = this->m_P->get_particle_rep(boost::get<0>(this->m_dihedral_angle));
	Particle_rep b1 = this->m_P->get_particle_rep(boost::get<1>(this->m_dihedral_angle));
	Particle_rep c1 = this->m_P->get_particle_rep(boost::get<2>(this->m_dihedral_angle));
	Particle_rep d1 = this->m_P->get_particle_rep(boost::get<3>(this->m_dihedral_angle));
	if(d1 < a1){
	  std::swap(a1, d1);
	  std::swap(b1, c1);
	}
	Particle_rep a2 = other.m_P->get_particle_rep(boost::get<0>(other.m_dihedral_angle));
	Particle_rep b2 = other.m_P->get_particle_rep(boost::get<1>(other.m_dihedral_angle));
	Particle_rep c2 = other.m_P->get_particle_rep(boost::get<2>(other.m_dihedral_angle));
	Particle_rep d2 = other.m_P->get_particle_rep(boost::get<3>(other.m_dihedral_angle));
	if(d2 < a2){
	  std::swap(a2, d2);
	  std::swap(b2, c2);
	}
	if(a1 != a2)
	  return a1 < a2;
	else if(b1 != b2)
	  return b1 < b2;
	else if(c1 != c2)
	  return c1 < c2;
	else
	  return d1 < d2;
      }

    };//end class Dihedral_angle

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    class T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::Residue_atoms_iterator
    {
    public:

      typedef std::ptrdiff_t                   difference_type; //almost always ptrdif_t
      typedef Atom                             value_type; //almost always T
      typedef Atom                             reference; //almost always T& or const T&
      typedef Atom*                            pointer; //almost always T* or const T*
      typedef std::forward_iterator_tag        iterator_category;  //usually std::forward_iterator_tag or similar

      typedef typename Residue::Atoms_iterator Base_iterator;

    private:

      friend class T_Polypeptide_chain_representation;

      Self* m_P;

      Base_iterator m_a_it;

      Base_iterator m_end_it;

      Residue_atoms_iterator(Self* P, Residue& r)
        : Residue_atoms_iterator(P, r.atoms_begin(), r.atoms_end())
      {}

      Residue_atoms_iterator(Self* P, const Base_iterator& a_it, const Base_iterator& end_it)
        : m_P(P),
          m_a_it(a_it),
          m_end_it(end_it)
      {}

    public:

      Residue_atoms_iterator(const Residue_atoms_iterator& it)
        : m_P(it.m_P),
          m_a_it(it.m_a_it),
          m_end_it(it.m_end_it)
      {}

      Residue_atoms_iterator& operator=(const Residue_atoms_iterator& it)
      {
        this->m_P = it.m_P;
        this->m_a_it = it.m_a_it;
        this->m_end_it = it.m_end_it;
        return *this;
      }

      bool operator==(const Residue_atoms_iterator& it)const
      {
        return ((this->m_a_it == this->m_end_it && it.m_a_it == it.m_end_it) || (this->m_a_it == it.m_a_it));
      }

      bool operator!=(const Residue_atoms_iterator& it)const
      {
        return !(*this == it);
      }

      Residue_atoms_iterator& operator++()
      {
        if(this->m_a_it == this->m_end_it)
          return *this;

        this->m_a_it++;
        return *this;
      }

      friend Residue_atoms_iterator& operator++(Residue_atoms_iterator& it, int)
      {
        return ++it;
      }

      reference operator*() const
      {
        assert(this->m_a_it != this->m_end_it);
        return *this->m_a_it;
      }

    };//end class Residue_atoms_iterator

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    class T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::Residue_atoms_const_iterator
    {
    public:

      typedef std::ptrdiff_t                difference_type; //almost always ptrdif_t
      typedef Atom                          value_type; //almost always T
      typedef const Atom&                   reference; //almost always T& or const T&
      typedef Atom*                         pointer; //almost always T* or const T*
      typedef std::forward_iterator_tag     iterator_category;  //usually std::forward_iterator_tag or similar

      typedef typename Residue::Atoms_const_iterator Base_iterator;
      
    private:

      friend class T_Polypeptide_chain_representation;

      const Self* m_P;

      Base_iterator m_a_it;

      Base_iterator m_end_it;

      Residue_atoms_const_iterator(const Self* P, const Residue& r)
        : Residue_atoms_const_iterator(P, r.atoms_begin(), r.atoms_end())
      {}

      Residue_atoms_const_iterator(const Self* P, const Base_iterator& a_it, const Base_iterator& end_it)
        : m_P(P),
          m_a_it(a_it),
          m_end_it(end_it)
      {}

    public:

      Residue_atoms_const_iterator(const Residue_atoms_const_iterator& it)
        : m_P(it.m_P),
          m_a_it(it.m_a_it),
          m_end_it(it.m_end_it)
      {}

      Residue_atoms_const_iterator& operator=(const Residue_atoms_const_iterator& it)
      {
        this->m_P = it.m_P;
        this->m_a_it = it.m_a_it;
        this->m_end_it = it.m_end_it;
        return *this;
      }

      bool operator==(const Residue_atoms_const_iterator& it)const
      {
        return ((this->m_a_it == this->m_end_it && it.m_a_it == it.m_end_it) || (this->m_a_it == it.m_a_it));
      }

      bool operator!=(const Residue_atoms_const_iterator& it)const
      {
        return !(*this == it);
      }

      Residue_atoms_const_iterator& operator++()
      {
        if(this->m_a_it == this->m_end_it)
          return *this;

        this->m_a_it++;
        return *this;
      }

      friend Residue_atoms_const_iterator& operator++(Residue_atoms_const_iterator& it, int)
      {
        return ++it;
      }

      reference operator*() const
      {
        assert(this->m_a_it != this->m_end_it);
        return *this->m_a_it;
      }

    };//end class Residue_atoms_const_iterator

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    class T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::Incident_atoms_iterator
    {
    public:

      typedef std::ptrdiff_t            difference_type; //almost always ptrdif_t
      typedef Atom                      value_type; //almost always T
      typedef Atom                      reference; //almost always T& or const T&
      typedef Atom*                     pointer; //almost always T* or const T*
      typedef std::forward_iterator_tag iterator_category;  //usually std::forward_iterator_tag or similar

    private:

      friend class T_Polypeptide_chain_representation;

      Self* m_P;

      const Particle_rep& m_particle; 

      Incident_bonds_iterator m_b_it;

      Incident_bonds_iterator m_end_it;

      Incident_atoms_iterator(Self* P, const Particle_rep& particle)
        : Incident_atoms_iterator(P, particle, P->m_structure.incident_bonds_begin(particle), P->m_structure.incident_bonds_end(particle))
      {}

      Incident_atoms_iterator(Self* P, const Particle_rep& particle, Incident_bonds_iterator b_it, Incident_bonds_iterator end_it)
        : m_P(P),
          m_particle(particle),
          m_b_it(b_it),
          m_end_it(end_it)
      {}

    public:

      Incident_atoms_iterator(const Incident_atoms_iterator& it)
        : m_P(it.m_P),
          m_particle(it.m_particle),
          m_b_it(it.m_b_it),
          m_end_it(it.m_end_it)
      {}

      Incident_atoms_iterator& operator=(const Incident_atoms_iterator& it)
      {
        this->m_P = it.m_P;
        this->m_particle = it.m_particle;
        this->m_b_it = it.m_b_it;
        this->m_end_it = it.m_end_it;
        return *this;
      }

      static Incident_atoms_iterator make_end(Self* P, const Particle_rep& particle)
      {
        return Incident_atoms_iterator(P, particle, P->m_structure.incident_bonds_end(particle), P->m_structure.incident_bonds_end(particle));
      }

      bool operator==(const Incident_atoms_iterator& it)const
      {
        return ((this->m_b_it == this->m_end_it && it.m_b_it == it.m_end_it && this->m_particle == it.m_particle) || (this->m_b_it == it.m_b_it && this->m_particle == it.m_particle));
      }

      bool operator!=(const Incident_atoms_iterator& it)const
      {
        return !(*this == it);
      }

      Incident_atoms_iterator& operator++()
      {
        if(this->m_b_it == this->m_end_it)
          return *this;

        this->m_b_it++;
        return *this;
      }

      friend Incident_atoms_iterator& operator++(Incident_atoms_iterator& it, int)
      {
        return ++it;
      }

      reference operator*() const
      {
        assert(this->m_b_it != this->m_end_it);
        Bond_pair bp = this->m_P->get_particles(*this->m_b_it);
        if(bp.first != this->m_particle)
          return *(*this->m_P)[bp.first];
        return *(*this->m_P)[bp.second];
      }

    };//end class Incident_atoms_iterator


    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    class T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::Incident_atoms_const_iterator
    {
    public:

      typedef std::ptrdiff_t            difference_type; //almost always ptrdif_t
      typedef Atom                      value_type; //almost always T
      typedef Atom                      reference; //almost always T& or const T&
      typedef Atom*                     pointer; //almost always T* or const T*
      typedef std::forward_iterator_tag iterator_category;  //usually std::forward_iterator_tag or similar

    private:

      friend class T_Polypeptide_chain_representation;
      
      const Self* m_P;

      const Particle_rep& m_particle; 

      Incident_bonds_iterator m_b_it;

      Incident_bonds_iterator m_end_it;

      Incident_atoms_const_iterator(const Self* P, const Particle_rep& particle)
        : Incident_atoms_const_iterator(P, particle, P->m_structure.incident_bonds_begin(particle), P->m_structure.incident_bonds_end(particle))
      {}

      Incident_atoms_const_iterator(const Self* P, const Particle_rep& particle, Incident_bonds_iterator b_it, Incident_bonds_iterator end_it)
        : m_P(P),
          m_particle(particle),
          m_b_it(b_it),
          m_end_it(end_it)
      {}

    public:

      Incident_atoms_const_iterator(const Incident_atoms_const_iterator& it)
        : m_P(it.m_P),
          m_particle(it.m_particle),
          m_b_it(it.m_b_it),
          m_end_it(it.m_end_it)
      {}

      Incident_atoms_const_iterator& operator=(const Incident_atoms_const_iterator& it)
      {
        this->m_P = it.m_P;
        this->m_particle = it.m_particle;
        this->m_b_it = it.m_b_it;
        this->m_end_it = it.m_end_it;
        return *this;
      }

      static Incident_atoms_const_iterator make_end(const Self* P, const Particle_rep& particle)
      {
        return Incident_atoms_const_iterator(P, particle, P->m_structure.incident_bonds_end(particle), P->m_structure.incident_bonds_end(particle));
      }

      bool operator==(const Incident_atoms_const_iterator& it)const
      {
        return ((this->m_b_it == this->m_end_it && it.m_b_it == it.m_end_it && this->m_particle == it.m_particle) || (this->m_b_it == it.m_b_it && this->m_particle == it.m_particle));
      }

      bool operator!=(const Incident_atoms_const_iterator& it)const
      {
        return !(*this == it);
      }

      Incident_atoms_const_iterator& operator++()
      {
        if(this->m_b_it == this->m_end_it)
          return *this;

        this->m_b_it++;
        return *this;
      }

      friend Incident_atoms_const_iterator& operator++(Incident_atoms_const_iterator& it, int)
      {
        return ++it;
      }

      reference operator*() const
      {
        assert(this->m_b_it != this->m_end_it);
        Bond_pair bp = this->m_P->get_particles(*this->m_b_it);
        if(bp.first != this->m_particle)
          return *(*this->m_P)[bp.first];
        return *(*this->m_P)[bp.second];
      }

    };//end class Incident_atoms_const_iterator


    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    class T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::Backbone_iterator
    {
    public:

      typedef std::ptrdiff_t            difference_type; //almost always ptrdif_t
      typedef Atom                      value_type; //almost always T
      typedef Atom                      reference; //almost always T& or const T&
      typedef Atom*                     pointer; //almost always T* or const T*
      typedef std::forward_iterator_tag iterator_category;  //usually std::forward_iterator_tag or similar

    private:

      friend class T_Polypeptide_chain_representation;

      Self* m_P;

      Particle_rep m_current;

      Particle_rep m_end;

      int  m_cc;

      Backbone_iterator(Self* P, Particle_rep current, Particle_rep end, int cc = -1)
        : m_P(P),
          m_current(current),
          m_end(end),
	  m_cc(cc)
      {}

    public:

      Backbone_iterator(const Backbone_iterator& it)
        : m_P(it.m_P),
          m_current(it.m_current),
          m_end(it.m_end),
	  m_cc(it.m_cc)
      {}

      Backbone_iterator& operator=(const Backbone_iterator& it)
      {
        this->m_P = it.m_P;
        this->m_current = it.m_current;
        this->m_end = it.m_end;
        this->m_cc = it.m_cc;
        return *this;
      }

      static Backbone_iterator make_begin(Self* P, int cc = -1)
      {
        Particle_rep begin, end;
	const Residue* res = NULL;
	int n = P->m_components.size();
	if(cc < 0 || cc >= n)
	  res = P->m_N_terminal;
	else
	  res = &P->m_model.get_chain(P->m_chain_id).get_residue(P->m_components_resids[cc].first.first, P->m_components_resids[cc].first.second);
	
	for(typename Residue::Atoms_const_iterator a_it = res->atoms_begin();
	    a_it != res->atoms_end();
	    a_it++)
	  if(a_it->atom_name().compare("N") == 0)
	    begin = P->m_atom_map.at(a_it->atom_serial_number());

	if(cc < 0 || cc >= n)
	  end = boost::num_vertices(P->get_covalent_structure().get_graph());
	else
	  {
	    res = &P->m_model.get_chain(P->m_chain_id).get_residue(P->m_components_resids[cc].second.first, P->m_components_resids[cc].second.second);
	    end = P->m_atom_map.at((*res->atoms_begin()).atom_serial_number());
	    while(end < boost::num_vertices(P->get_covalent_structure().get_graph()) &&
		  Particle_info_traits::residue_sequence_number(P->m_structure.get_graph()[end]) == res->residue_sequence_number())
	      end++;
	    end--;
	  }
	
	return Backbone_iterator(P, begin, end, cc);
      }

      static Backbone_iterator make_end(Self* P, int cc = -1)
      {
	int n = P->m_components.size();
	Particle_rep end ;
	if(cc < 0 || cc >= n)
	  end =  boost::num_vertices(P->get_covalent_structure().get_graph());
	else
	  {
	    const Residue* res = &P->m_model.get_chain(P->m_chain_id).get_residue(P->m_components_resids[cc].second.first, P->m_components_resids[cc].second.second);
	    end = P->m_atom_map.at((*res->atoms_begin()).atom_serial_number());
	    while(end < boost::num_vertices(P->get_covalent_structure().get_graph()) &&
		  Particle_info_traits::residue_sequence_number(P->m_structure.get_graph()[end]) == res->residue_sequence_number())
	      end++;
	    end--;
	  }

        return Backbone_iterator(P, end, end, cc);
      }

      bool operator==(const Backbone_iterator& it)const
      {
        return ((this->m_current >= this->m_end && it.m_current >= it.m_end) || (this->m_current == it.m_current));
      }

      bool operator!=(const Backbone_iterator& it)const
      {
        return !(*this == it);
      }

      Backbone_iterator& operator++()
      {
        if(this->m_current >= this->m_end)
          return *this;

        //We get the current atom name
        std::string current_atom = (*this->m_P)[this->m_current]->atom_name();
        std::string next_atom;

        //We want to iterate on the back bone in the correct order
        if(current_atom.compare("N") == 0)
          next_atom = "CA";
        else if(current_atom.compare("CA") == 0)
          next_atom = "C";
        else
          next_atom = "N";

        //to check if there was an increment
        bool increment = false;

        for(Incident_atoms_iterator a_it = this->m_P->incident_atoms_begin(m_current);
            a_it != this->m_P->incident_atoms_end(m_current);
            a_it++)
          {
            if(next_atom.compare((*a_it).atom_name()) == 0)
              {
                this->m_current = this->m_P->m_atom_map.at((*a_it).atom_serial_number());
                increment = true;
                break;
              }
          }

        // if we did not increment the iterator
        if(!increment)
          {
            //either we have reached the end
            if((*this->m_P)[m_current]->residue_sequence_number() == this->m_P->m_C_terminal->residue_sequence_number())
              this->m_current = this->m_end;
            //either we have reached a break in the chain, we must find the nearest particle with a model
            else
              {
                Particle_rep p = this->m_current + 1;
                while(p < this->m_P->get_covalent_structure().get_number_of_particles() &&
                      !(this->m_P->get_covalent_structure().has_model(p) && next_atom.compare((*this->m_P)[p]->atom_name()) == 0))
                  {
                    //This would mean that the break occurs at the end of the PDB, should not happen (the covalent structure would not be built)
                    assert(p != this->m_P->get_covalent_structure().get_number_of_particles());
                    p++;
                  }
                this->m_current = p;
              }
          }
        return *this;
      }

      friend Backbone_iterator& operator++(Backbone_iterator& it, int)
      {
        return ++it;
      }

      reference operator*() const
      {
        assert(this->m_current < this->m_end);
	assert((*this->m_P)[m_current] != NULL);
	return *(*this->m_P)[m_current];
      }

    };//end class Backbone_iterator


    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    class T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::Backbone_const_iterator
    {
    public:

      typedef std::ptrdiff_t            difference_type; //almost always ptrdif_t
      typedef Atom                      value_type; //almost always T
      typedef Atom                      reference; //almost always T& or const T&
      typedef Atom*                     pointer; //almost always T* or const T*
      typedef std::forward_iterator_tag iterator_category;  //usually std::forward_iterator_tag or similar

    private:

      friend class T_Polypeptide_chain_representation;

      const Self* m_P;

      Particle_rep m_current;

      Particle_rep m_end;

      int  m_cc;

      Backbone_const_iterator(const Self* P, Particle_rep current, Particle_rep end, int cc = -1)
        : m_P(P),
          m_current(current),
          m_end(end),
	  m_cc(cc)
      {}

    public:

      Backbone_const_iterator(const Backbone_const_iterator& it)
        : m_P(it.m_P),
          m_current(it.m_current),
          m_end(it.m_end),
	  m_cc(it.m_cc)
      {}

      Backbone_const_iterator& operator=(const Backbone_const_iterator& it)
      {
        this->m_P = it.m_P;
        this->m_current = it.m_current;
        this->m_end = it.m_end;
        this->m_cc = it.m_cc;
        return *this;
      }

      static Backbone_const_iterator make_begin(const Self* P, int cc = -1)
      {
        Particle_rep begin, end;
	const Residue* res = NULL;
	int n = P->m_components.size();
	if(cc < 0 || cc >= n)
	  res = P->m_N_terminal;
	else
	  res = &P->m_model.get_chain(P->m_chain_id).get_residue(P->m_components_resids[cc].first.first, P->m_components_resids[cc].first.second);
	
	for(typename Residue::Atoms_const_iterator a_it = res->atoms_begin();
	    a_it != res->atoms_end();
	    a_it++)
	  if(a_it->atom_name().compare("N") == 0)
	    begin = P->m_atom_map.at(a_it->atom_serial_number());

	if(cc < 0 || cc >= n)
	  end = boost::num_vertices(P->get_covalent_structure().get_graph());
	else
	  {
	    res = &P->m_model.get_chain(P->m_chain_id).get_residue(P->m_components_resids[cc].second.first, P->m_components_resids[cc].second.second);
	    end = P->m_atom_map.at((*res->atoms_begin()).atom_serial_number());
	    while(end < boost::num_vertices(P->get_covalent_structure().get_graph()) &&
		  Particle_info_traits::residue_sequence_number(P->m_structure.get_graph()[end]) == res->residue_sequence_number())
	      end++;
	    end--;
	  }
	
        return Backbone_const_iterator(P, begin, end, cc);
      }

      static Backbone_const_iterator make_end(const Self* P, int cc = -1)
      {
	int n = P->m_components.size();
	Particle_rep end ;
	if(cc < 0 || cc >= n)
	  end =  boost::num_vertices(P->get_covalent_structure().get_graph());
	else
	  {
	    const Residue* res = &P->m_model.get_chain(P->m_chain_id).get_residue(P->m_components_resids[cc].second.first, P->m_components_resids[cc].second.second);
	    end = P->m_atom_map.at((*res->atoms_begin()).atom_serial_number());
	    while(end < boost::num_vertices(P->get_covalent_structure().get_graph()) &&
		  Particle_info_traits::residue_sequence_number(P->m_structure.get_graph()[end]) == res->residue_sequence_number())
	      end++;
	    end--;
	  }

        return Backbone_const_iterator(P, end, end, cc);
      }

      bool operator==(const Backbone_const_iterator& it)const
      {
        return ((this->m_current == this->m_end && it.m_current == it.m_end) || (this->m_current == it.m_current));
      }

      bool operator!=(const Backbone_const_iterator& it)const
      {
        return !(*this == it);
      }

      Backbone_const_iterator& operator++()
      {
        if(this->m_current == this->m_end)
          return *this;

        //We get the current atom name
        std::string current_atom = (*this->m_P)[this->m_current]->atom_name();
        std::string next_atom;

        //We want to iterate on the back bone in the correct order
        if(current_atom.compare("N") == 0)
          next_atom = "CA";
        else if(current_atom.compare("CA") == 0)
          next_atom = "C";
        else
          next_atom = "N";

        //to check if there was an increment
        bool increment = false;

        for(Incident_atoms_iterator a_it = this->m_P->incident_atoms_begin(m_current);
            a_it != this->m_P->incident_atoms_end(m_current);
            a_it++)
          {
            if(next_atom.compare((*a_it).atom_name()) == 0)
              {
                this->m_current = this->m_P->m_atom_map.at((*a_it).atom_serial_number());
                increment = true;
                break;
              }
          }

        // if we did not increment the iterator
        if(!increment)
          {
            //either we have reached the end
            if((*this->m_P)[m_current]->residue_sequence_number() == this->m_P->m_C_terminal->residue_sequence_number())
              this->m_current = this->m_end;
            //either we have reached a break in the chain, we must find the nearest particle with a model
            else
              {
                Particle_rep p = this->m_current + 1;
                while(p < this->m_P->get_covalent_structure().get_number_of_particles() &&
                      !(this->m_P->get_covalent_structure().has_model(p) && next_atom.compare((*this->m_P)[p]->atom_name()) == 0))
                  {
                    //This would mean that the break occurs at the end of the PDB, should not happen (the covalent structure would not be built)
                    assert(p != this->m_P->get_covalent_structure().get_number_of_particles());
                    p++;
                  }

                this->m_current = p;
              }
          }
        return *this;
      }

      friend Backbone_const_iterator& operator++(Backbone_const_iterator& it, int)
      {
        return ++it;
      }

      reference operator*() const
      {
        assert(this->m_current != this->m_end);
        return *(*this->m_P)[m_current];
      }

    };//end class Backbone_const_iterator

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    class T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::Bond_iterator
    {
    public:

      typedef std::ptrdiff_t            difference_type; //almost always ptrdif_t
      typedef Bond                      value_type; //almost always T
      typedef Bond                      reference; //almost always T& or const T&
      typedef Bond*                     pointer; //almost always T* or const T*
      typedef std::forward_iterator_tag iterator_category;  //usually std::forward_iterator_tag or similar

      typedef typename Molecular_covalent_structure::Bonds_iterator Base_iterator;

    private:

      friend class T_Polypeptide_chain_representation;

      Self* m_P;

      Base_iterator m_current;

      Base_iterator m_end;

      Bond_iterator(Self* P, Base_iterator current, Base_iterator end)
        : m_P(P),
          m_current(current),
          m_end(end)
      {}

    public:

      Bond_iterator(const Bond_iterator& it)
        : m_P(it.m_P),
          m_current(it.m_current),
          m_end(it.m_end)
      {}

      Bond_iterator& operator=(const Bond_iterator& it)
      {
        this->m_P = it.m_P;
        this->m_current = it.m_current;
        this->m_end = it.m_end;
        return *this;
      }

      bool operator==(const Bond_iterator& it)const
      {
        return ((this->m_current == this->m_end && it.m_current == it.m_end) || (this->m_current == it.m_current));
      }

      bool operator!=(const Bond_iterator& it)const
      {
        return !(*this == it);
      }

      Bond_iterator& operator++()
      {
        if(this->m_current == this->m_end)
          return *this;

        this->m_current++;
        return *this;
      }

      friend Bond_iterator& operator++(Bond_iterator& it, int)
      {
        return ++it;
      }

      reference operator*() const
      {
        assert(this->m_current != this->m_end);
        Bond_pair bp = this->m_P->get_particles(*this->m_current);
        return Bond(*(*this->m_P)[bp.first], *(*this->m_P)[bp.second], this->m_P);
      }

    };//end class Bond_iterator


    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    class T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::Bond_const_iterator
    {
    public:

      typedef std::ptrdiff_t            difference_type; //almost always ptrdif_t
      typedef Bond                      value_type; //almost always T
      typedef Bond                      reference; //almost always T& or const T&
      typedef Bond*                     pointer; //almost always T* or const T*
      typedef std::forward_iterator_tag iterator_category;  //usually std::forward_iterator_tag or similar

      typedef typename Molecular_covalent_structure::Bonds_iterator Base_iterator;

    private:

      friend class T_Polypeptide_chain_representation;

      const Self* m_P;

      Base_iterator m_current;

      Base_iterator m_end;

      Bond_const_iterator(const Self* P, Base_iterator current, Base_iterator end)
        : m_P(P),
          m_current(current),
          m_end(m_end)
      {}

    public:

      Bond_const_iterator(const Bond_const_iterator& it)
        : m_P(it.m_P),
          m_current(it.m_current),
          m_end(it.m_end)
      {}

      Bond_const_iterator& operator=(const Bond_const_iterator& it)
      {
        this->m_P = it.m_P;
        this->m_current = it.m_current;
        this->m_end = it.m_end;
        return *this;
      }

      bool operator==(const Bond_const_iterator& it)const
      {
        return ((this->m_current == this->m_end && it.m_current == it.m_end) || (this->m_current == it.m_current));
      }

      bool operator!=(const Bond_const_iterator& it)const
      {
        return !(*this == it);
      }

      Bond_const_iterator& operator++()
      {
        if(this->m_current == this->m_end)
          return *this;

        this->m_current++;
      }

      friend Bond_const_iterator& operator++(Bond_const_iterator& it, int)
      {
        return ++it;
      }

      reference operator*() const
      {
        assert(this->m_current != this->m_end);
        Bond_pair bp = this->m_P->get_particles(*this->m_current);
        return Bond(*(*this->m_P)[bp.first], *(*this->m_P)[bp.second], this->m_P);
      }

    };//end class Bond_const_iterator


    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    class T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::Bond_angle_iterator
    {
    public:

      typedef std::ptrdiff_t            difference_type; //almost always ptrdif_t
      typedef Bond_angle                value_type; //almost always T
      typedef Bond_angle                reference; //almost always T& or const T&
      typedef Bond_angle*               pointer; //almost always T* or const T*
      typedef std::forward_iterator_tag iterator_category;  //usually std::forward_iterator_tag or similar

      typedef typename Molecular_covalent_structure::Bond_angles_iterator Base_iterator;


    private:

      friend class T_Polypeptide_chain_representation;

      Self* m_P;

      Base_iterator m_current;

      Base_iterator m_end;

      Bond_angle_iterator(Self* P, Base_iterator current, Base_iterator end)
        : m_P(P),
          m_current(current),
          m_end(end)
      {}

    public:

      Bond_angle_iterator(const Bond_angle_iterator& it)
        : m_P(it.m_P),
          m_current(it.m_current),
          m_end(it.m_end)
      {}

      Bond_angle_iterator& operator=(const Bond_angle_iterator& it)
      {
        this->m_P = it.m_P;
        this->m_current = it.m_current;
        this->m_end = it.m_end;
        return *this;
      }

      bool operator==(const Bond_angle_iterator& it)const
      {
        return ((this->m_current == this->m_end && it.m_current == it.m_end) || (this->m_current == it.m_current));
      }

      bool operator!=(const Bond_angle_iterator& it)const
      {
        return !(*this == it);
      }

      Bond_angle_iterator& operator++()
      {
        if(this->m_current == this->m_end)
          return *this;

        this->m_current++;
        return *this;
      }

      friend Bond_angle_iterator& operator++(Bond_angle_iterator& it, int)
      {
        return ++it;
      }

      reference operator*() const
      {
        assert(this->m_current != this->m_end);
        Bond_rep l_bond = boost::get<0>(*this->m_current);
        Bond_rep r_bond = boost::get<1>(*this->m_current);
        Bond_pair bp1 = this->m_P->get_particles(l_bond);
        Bond_pair bp2 = this->m_P->get_particles(r_bond);

        //The bond angle is always left atom - middle atom - right atom
        return Bond_angle(*(*this->m_P)[bp1.first], *(*this->m_P)[bp1.second],  *(*this->m_P)[bp2.second], this->m_P);
      }

    };//end class Bond_angles_iterator


    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    class T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::Bond_angle_const_iterator
    {
    public:

      typedef std::ptrdiff_t            difference_type; //almost always ptrdif_t
      typedef Bond_angle                value_type; //almost always T
      typedef Bond_angle                reference; //almost always T& or const T&
      typedef Bond_angle*               pointer; //almost always T* or const T*
      typedef std::forward_iterator_tag iterator_category;  //usually std::forward_iterator_tag or similar

      typedef typename Molecular_covalent_structure::Bond_angles_iterator Base_iterator;


    private:

      friend class T_Polypeptide_chain_representation;

      const Self* m_P;

      Base_iterator m_current;

      Base_iterator m_end;

      Bond_angle_const_iterator(const Self* P, Base_iterator current, Base_iterator end)
        : m_P(P),
          m_current(current),
          m_end(m_end)
      {}

    public:

      Bond_angle_const_iterator(const Bond_angle_const_iterator& it)
        : m_P(it.m_P),
          m_current(it.m_current),
          m_end(it.m_end)
      {}

      Bond_angle_const_iterator& operator=(const Bond_angle_const_iterator& it)
      {
        this->m_P = it.m_P;
        this->m_current = it.m_current;
        this->m_end = it.m_end;
        return *this;
      }

      bool operator==(const Bond_angle_const_iterator& it)const
      {
        return ((this->m_current == this->m_end && it.m_current == it.m_end) || (this->m_current == it.m_current));
      }

      bool operator!=(const Bond_angle_const_iterator& it)const
      {
        return !(*this == it);
      }

      Bond_angle_const_iterator& operator++()
      {
        if(this->m_current == this->m_end)
          return *this;

        this->m_current++;
      }

      friend Bond_angle_const_iterator& operator++(Bond_angle_const_iterator& it, int)
      {
        return ++it;
      }

      reference operator*() const
      {
        assert(this->m_current != this->m_end);
        Bond_rep l_bond = boost::get<0>(*this->m_current);
        Bond_rep r_bond = boost::get<1>(*this->m_current);
        Bond_pair bp1 = this->m_P->get_particles(l_bond);
        Bond_pair bp2 = this->m_P->get_particles(r_bond);

        //The bond angle is always left atom - middle atom - right atom
        return Bond_angle(*(*this->m_P)[bp1.first], *(*this->m_P)[bp1.second],  *(*this->m_P)[bp2.second], this->m_P);
      }

    };//end class Bond_angle_const_iterator

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    class T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::Dihedral_angle_iterator
    {
    public:

      typedef std::ptrdiff_t            difference_type; //almost always ptrdif_t
      typedef Dihedral_angle             value_type; //almost always T
      typedef Dihedral_angle             reference; //almost always T& or const T&
      typedef Dihedral_angle*            pointer; //almost always T* or const T*
      typedef std::forward_iterator_tag iterator_category;  //usually std::forward_iterator_tag or similar

      typedef typename Molecular_covalent_structure::Dihedral_angles_iterator Base_iterator;

    private:

      friend class T_Polypeptide_chain_representation;

      Self* m_P;

      Base_iterator m_current;

      Base_iterator m_end;

      Dihedral_angle_iterator(Self* P, Base_iterator current, Base_iterator end)
        : m_P(P),
          m_current(current),
          m_end(end)
      {}

    public:

      Dihedral_angle_iterator(const Dihedral_angle_iterator& it)
        : m_P(it.m_P),
          m_current(it.m_current),
          m_end(it.m_end)
      {}

      Dihedral_angle_iterator& operator=(const Dihedral_angle_iterator& it)
      {
        this->m_P = it.m_P;
        this->m_current = it.m_current;
        this->m_end = it.m_end;
        return *this;
      }

      bool operator==(const Dihedral_angle_iterator& it)const
      {
        return ((this->m_current == this->m_end && it.m_current == it.m_end) || (this->m_current == it.m_current));
      }

      bool operator!=(const Dihedral_angle_iterator& it)const
      {
        return !(*this == it);
      }
      
      Dihedral_angle_iterator& operator++()
      {
        if(this->m_current == this->m_end)
          return *this;
        
        this->m_current++;
        return *this;
      }

      friend Dihedral_angle_iterator& operator++(Dihedral_angle_iterator& it, int)
      {
        return ++it;
      }

      reference operator*() const
      {
        assert(this->m_current != this->m_end);
        Bond_rep l_bond = boost::get<0>(*this->m_current);
        Bond_rep c_bond = boost::get<1>(*this->m_current);
        Bond_rep r_bond = boost::get<2>(*this->m_current);
        Bond_pair bp1 = this->m_P->get_particles(l_bond);
        Bond_pair bp2 = this->m_P->get_particles(c_bond);
        Bond_pair bp3 = this->m_P->get_particles(r_bond);

        //The dihedral angle is always left atom - center left atom - center right - right atom
        return Dihedral_angle(*(*this->m_P)[bp1.first], *(*this->m_P)[bp1.second],  *(*this->m_P)[bp2.second], *(*this->m_P)[bp3.second], this->m_P);
      }

    };//end class Dihedral_angle_iterator


    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    class T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::Dihedral_angle_const_iterator
    {
    public:

      typedef std::ptrdiff_t            difference_type; //almost always ptrdif_t
      typedef Dihedral_angle             value_type; //almost always T
      typedef Dihedral_angle             reference; //almost always T& or const T&
      typedef Dihedral_angle*            pointer; //almost always T* or const T*
      typedef std::forward_iterator_tag iterator_category;  //usually std::forward_iterator_tag or similar

      typedef typename Molecular_covalent_structure::Dihedral_angles_iterator Base_iterator;

    private:

      friend class T_Polypeptide_chain_representation;

      const Self* m_P;

      Base_iterator m_current;

      Base_iterator m_end;

      Dihedral_angle_const_iterator(const Self* P, Base_iterator current, Base_iterator end)
        : m_P(P),
          m_current(current),
          m_end(m_end)
      {}

    public:

      Dihedral_angle_const_iterator(const Dihedral_angle_const_iterator& it)
        : m_P(it.m_P),
          m_current(it.m_current),
          m_end(it.m_end)
      {}

      Dihedral_angle_const_iterator& operator=(const Dihedral_angle_const_iterator& it)
      {
        this->m_P = it.m_P;
        this->m_current = it.m_current;
        this->m_end = it.m_end;
        return *this;
      }

      bool operator==(const Dihedral_angle_const_iterator& it)const
      {
        return ((this->m_current == this->m_end && it.m_current == it.m_end) || (this->m_current == it.m_current));
      }

      bool operator!=(const Dihedral_angle_const_iterator& it)const
      {
        return !(*this == it);
      }
      
      Dihedral_angle_const_iterator& operator++()
      {
        if(this->m_current == this->m_end)
          return *this;
        
        this->m_current++;
      }

      friend Dihedral_angle_const_iterator& operator++(Dihedral_angle_const_iterator& it, int)
      {
        return ++it;
      }

      reference operator*() const
      {
        assert(this->m_current != this->m_end);
        Bond_rep l_bond = boost::get<0>(*this->m_current);
        Bond_rep c_bond = boost::get<1>(*this->m_current);
        Bond_rep r_bond = boost::get<2>(*this->m_current);
        Bond_pair bp1 = this->m_P->get_particles(l_bond);
        Bond_pair bp2 = this->m_P->get_particles(c_bond);
        Bond_pair bp3 = this->m_P->get_particles(r_bond);

        //The dihedral angle is always left atom - center left atom - center right - right atom
        return Dihedral_angle(*(*this->m_P)[bp1.first], *(*this->m_P)[bp1.second],  *(*this->m_P)[bp2.second], *(*this->m_P)[bp3.second], this->m_P);
      }

    };//end class Dihedral_angle_const_iterator

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    T_Polypeptide_chain_representation()
    {
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    T_Polypeptide_chain_representation(Molecular_model& m,
				       Molecular_covalent_structure& s,
				       const Conformation_type& c)
        : m_model(m),
          m_structure(s),
          m_conformation(c)
      {
        this->build_model_to_covalent_structure_mapping();
        this->find_N_and_C_terminal_residues();
        this->m_chain_id = m.chains_begin()->chain_identifier();
	std::vector<Particle_rep> ccs;
	this->m_structure.get_molecules(std::back_inserter(ccs));
	for(std::size_t i = 0; i < ccs.size(); i++)
	  {
	    this->m_components.push_back(Molecular_covalent_structure());
	    this->m_structure.get_molecule(ccs[i], this->m_components[i]);
	    this->m_components_resids.push_back(std::make_pair(std::make_pair(-1, ' '), std::make_pair(-1, ' ')));
	    for(typename Molecular_covalent_structure::Particles_iterator it = this->m_components[i].particles_begin(); it != this->m_components[i].particles_end(); it++)
	      {
		if(this->m_components_resids[i].first.first < 0 ||
		   Particle_info_traits::residue_sequence_number(this->m_components[i].get_graph()[*it]) <
		   this->m_components_resids[i].first.first)
		  this->m_components_resids[i].first =
		    std::make_pair(Particle_info_traits::residue_sequence_number(this->m_components[i].get_graph()[*it]),
				   Particle_info_traits::insertion_code(this->m_components[i].get_graph()[*it]));
		if(this->m_components_resids[i].second.first < 0 ||
		   Particle_info_traits::residue_sequence_number(this->m_components[i].get_graph()[*it]) >=
		   this->m_components_resids[i].second.first)
		  this->m_components_resids[i].second = std::make_pair
		    (Particle_info_traits::residue_sequence_number(this->m_components[i].get_graph()[*it]),
		     Particle_info_traits::insertion_code(this->m_components[i].get_graph()[*it]));
	      }
	    
	  }
	  
      }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    void
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    build_model_to_covalent_structure_mapping()
    {
      for(Particles_iterator it = this->particles_begin();
          it != this->particles_end();
          it++)
        this->m_atom_map[(*this)[*it]->atom_serial_number()] = *it;
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    void
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    find_N_and_C_terminal_residues()
    {
      Residues_iterator r_it = this->m_model.residues_begin();
      const Residue* r_begin = &*r_it;
      const Residue* r_end = &*r_it;
      r_it++;

      //We cannot guarantee that the model will iterate on residues in the correct order.
      //We therefore have to do this to insure we keep the beginning and ending of the chain.
      for(; r_it != this->m_model.residues_end(); r_it++)
        {
          if(r_it->residue_sequence_number() < r_begin->residue_sequence_number())
            r_begin = &*r_it;

          if(r_it->residue_sequence_number() > r_end->residue_sequence_number())
            r_end = &*r_it;
        }
      this->m_N_terminal = r_begin;
      this->m_C_terminal = r_end;
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Residues_iterator
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    residues_begin()
    {
      return this->m_model.residues_begin();
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Residues_iterator
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    residues_end()
    {
      return this->m_model.residues_end();
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Residues_const_iterator
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    residues_begin()const
    {
      return this->m_model.residues_begin();
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Residues_const_iterator
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    residues_end()const
    {
      return this->m_model.residues_end();
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Helices_const_iterator
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    helices_begin()const
    {
      return this->m_model.system().helices_begin();      
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Helices_const_iterator 
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    helices_end()const
    {
      return this->m_model.system().helices_end();    
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Sheets_const_iterator 
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    sheets_begin()const
    {
      return this->m_model.system().sheet_identifiers_begin();    
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Sheets_const_iterator
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    sheets_end()const
    {
      return this->m_model.system().sheet_identifiers_end(); 
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Strands_const_iterator
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    strands_begin(const std::string& sheet_id)const
    {
      return this->m_model.system().sheet_begin(sheet_id);  
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Strands_const_iterator
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    strands_end(const std::string& sheet_id)const
    {
      return this->m_model.system().sheet_end(sheet_id);  
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    SS_residues_const_iterator
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    residues_of_ss_begin(const Secondary_structure_element& ss)const
    {
      return ss.residues_begin(this->m_model.model_number());      
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    SS_residues_const_iterator
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    residues_of_ss_end(const Secondary_structure_element& ss)const
    {
      return ss.residues_end(this->m_model.model_number());
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Residue_atoms_iterator
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    atoms_begin(Residue& res)
    {
      return Residue_atoms_iterator(this, res);
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Residue_atoms_iterator
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    atoms_end(Residue& res)
    {
      return Residue_atoms_iterator(this, res.atoms_end(), res.atoms_end());
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Residue_atoms_const_iterator
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    atoms_begin(const Residue& res) const
    {
      return Residue_atoms_const_iterator(this, res);
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Residue_atoms_const_iterator
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    atoms_end(const Residue& res) const
    {
      return Residue_atoms_const_iterator(this, res.atoms_end(), res.atoms_end());
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Atoms_iterator
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    atoms_begin()
    {
      return this->m_model.get_or_create_chain(this->m_chain_id).atoms_begin();
      //return Atoms_iterator(this);
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Atoms_iterator
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    atoms_end() 
    {
      return this->m_model.get_or_create_chain(this->m_chain_id).atoms_end();
      //return Atoms_iterator(this, this->particles_end(), this->particles_end());
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Atoms_const_iterator
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    atoms_begin() const
    {
      return this->m_model.get_chain(this->m_chain_id).atoms_begin();
      //return Atoms_iterator(this);
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Atoms_const_iterator
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    atoms_end() const
    {
      return this->m_model.get_chain(this->m_chain_id).atoms_end();
      //return Atoms_iterator(this, this->particles_end(), this->particles_end());
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Particles_iterator
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    particles_begin() const
    {
      return this->m_structure.particles_begin();
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Particles_iterator
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    particles_end() const
    {
      return this->m_structure.particles_end();
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Incident_atoms_iterator
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    incident_atoms_begin(const Particle_rep& p)
    {
      return Incident_atoms_iterator(this, p);
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Incident_atoms_iterator
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    incident_atoms_end(const Particle_rep& p)
    {
      return Incident_atoms_iterator::make_end(this, p);
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Incident_atoms_const_iterator
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    incident_atoms_begin(const Particle_rep& p) const
    {
      return Incident_atoms_const_iterator(this, p);
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Incident_atoms_const_iterator
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    incident_atoms_end(const Particle_rep& p) const
    {
      return Incident_atoms_const_iterator::make_end(this, p);
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Incident_atoms_iterator
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    incident_atoms_begin(const Atom& a)
    {
      return Incident_atoms_iterator(this, this->m_atom_map.at(a.atom_serial_number()));
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Incident_atoms_iterator
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    incident_atoms_end(const Atom& a)
    {
      return Incident_atoms_iterator::make_end(this, this->m_atom_map.at(a.atom_serial_number()));
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Incident_atoms_const_iterator
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    incident_atoms_begin(const Atom& a) const
    {
      return Incident_atoms_const_iterator(this, this->m_atom_map.at(a.atom_serial_number()));
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Incident_atoms_const_iterator
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    incident_atoms_end(const Atom& a) const
    {
      return Incident_atoms_const_iterator::make_end(this, this->m_atom_map.at(a.atom_serial_number()));
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Backbone_iterator
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    backbone_begin(int cc)
    {
      return Backbone_iterator::make_begin(this, cc);
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Backbone_iterator
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    backbone_end(int cc)
    {
      return Backbone_iterator::make_end(this, cc);
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Backbone_const_iterator
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    backbone_begin(int cc) const
    {
      return Backbone_const_iterator::make_begin(this, cc);
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Backbone_const_iterator
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    backbone_end(int cc) const
    {
      return Backbone_const_iterator::make_end(this, cc);
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Calpha_iterator
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    calphas_begin()
    {
      return Calpha_iterator(Is_Calpha(), this->atoms_begin(), this->atoms_end());
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Calpha_iterator
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    calphas_end()
    {
      return Calpha_iterator(Is_Calpha(), this->atoms_end(), this->atoms_end());
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Calpha_const_iterator
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    calphas_begin() const
    {
      return Calpha_const_iterator(Is_Calpha(), this->atoms_begin(), this->atoms_end());
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Calpha_const_iterator
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    calphas_end() const
    {
      return Calpha_const_iterator(Is_Calpha(), this->atoms_end(), this->atoms_end());
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Bond_iterator
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    bonds_begin()
    {
      return Bond_iterator(this, this->m_structure.bonds_begin(), this->m_structure.bonds_end());
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Bond_iterator
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    bonds_end()
    {
      return Bond_iterator(this, this->m_structure.bonds_end(), this->m_structure.bonds_end());
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Bond_const_iterator
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    bonds_begin() const
    {
      return Bond_const_iterator(this, this->m_structure.bonds_begin(), this->m_structure.bonds_end());
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Bond_const_iterator
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    bonds_end() const
    {
      return Bond_const_iterator(this, this->m_structure.bonds_end(), this->m_structure.bonds_end());
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Bond_angle_iterator
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    bond_angles_begin()
    {
      return Bond_angle_iterator(this, this->m_structure.bond_angles_begin(), this->m_structure.bond_angles_end());
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Bond_angle_iterator
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    bond_angles_end()
    {
      return Bond_angle_iterator(this, this->m_structure.bond_angles_end(), this->m_structure.bond_angles_end());
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Bond_angle_const_iterator
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    bond_angles_begin() const
    {
      return Bond_angle_const_iterator(this, this->m_structure.bond_angles_begin(), this->m_structure.bond_angles_end());
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Bond_angle_const_iterator
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    bond_angles_end() const
    {
      return Bond_angle_const_iterator(this, this->m_structure.bond_angles_end(), this->m_structure.bond_angles_end());
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Dihedral_angle_iterator
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    dihedral_angles_begin()
    {
      return Dihedral_angle_iterator(this, this->m_structure.dihedral_angles_begin(), this->m_structure.dihedral_angles_end());
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Dihedral_angle_iterator
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    dihedral_angles_end()
    {
      return Dihedral_angle_iterator(this, this->m_structure.dihedral_angles_end(), this->m_structure.dihedral_angles_end());
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Dihedral_angle_const_iterator
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    dihedral_angles_begin() const
    {
      return Dihedral_angle_const_iterator(this, this->m_structure.dihedral_angles_begin(), this->m_structure.dihedral_angles_end());
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Dihedral_angle_const_iterator
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    dihedral_angles_end() const
    {
      return Dihedral_angle_const_iterator(this, this->m_structure.dihedral_angles_end(), this->m_structure.dihedral_angles_end());
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Phi_iterator
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    phi_angles_begin()
    {
      return Phi_iterator(Is_Phi_angle(), this->dihedral_angles_begin(), this->dihedral_angles_end());
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Phi_iterator
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    phi_angles_end()
    {
      return Phi_iterator(Is_Phi_angle(), this->dihedral_angles_end(), this->dihedral_angles_end());
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Phi_const_iterator
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    phi_angles_begin() const
    {
      return Phi_const_iterator(Is_Phi_angle(), this->dihedral_angles_begin(), this->dihedral_angles_end());
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Phi_const_iterator
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    phi_angles_end() const
    {
      return Phi_const_iterator(Is_Phi_angle(), this->dihedral_angles_end(), this->dihedral_angles_end());
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Psi_iterator
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    psi_angles_begin()
    {
      return Psi_iterator(Is_Psi_angle(), this->dihedral_angles_begin(), this->dihedral_angles_end());
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Psi_iterator
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    psi_angles_end()
    {
      return Psi_iterator(Is_Psi_angle(), this->dihedral_angles_end(), this->dihedral_angles_end());
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Psi_const_iterator
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    psi_angles_begin() const
    {
      return Psi_const_iterator(Is_Psi_angle(), this->dihedral_angles_begin(), this->dihedral_angles_end());
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Psi_const_iterator
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    psi_angles_end() const
    {
      return Psi_const_iterator(Is_Psi_angle(), this->dihedral_angles_end(), this->dihedral_angles_end());
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Omega_iterator
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    omega_angles_begin()
    {
      return Omega_iterator(Is_Omega_angle(), this->dihedral_angles_begin(), this->dihedral_angles_end());
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Omega_iterator
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    omega_angles_end()
    {
      return Omega_iterator(Is_Omega_angle(), this->dihedral_angles_end(), this->dihedral_angles_end());
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Omega_const_iterator
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    omega_angles_begin() const
    {
      return Omega_iterator(Is_Omega_angle(), this->dihedral_angles_begin(), this->dihedral_angles_end());
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Omega_const_iterator
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    omega_angles_end() const
    {
      return Omega_iterator(Is_Omega_angle(), this->dihedral_angles_end(), this->dihedral_angles_end());
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Atom*
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    operator[](const Particle_rep& p)
    {
      return this->m_structure.get_graph()[p].atom; 
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    const typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Atom*
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    operator[](const Particle_rep& p) const
    {
      return this->m_structure.get_graph()[p].atom; 
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    char
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    get_chain_id()const
    {
      return this->m_chain_id;
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    FT
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    get_x(const Atom& a)const
    {
      if(this->m_atom_map.find(a.atom_serial_number()) == this->m_atom_map.end())
	std::cerr << "Warning : atom not found in covalent structure. Possible causes are : (i) the atom has not been properly loaded, (ii) the atom is not embedded, or (iii) the residue is missing." << std::endl;
      assert(this->m_atom_map.find(a.atom_serial_number()) != this->m_atom_map.end());
      Particle_rep p = this->m_atom_map.at(a.atom_serial_number());
      return this->m_structure.get_x(this->m_conformation, p);
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    FT
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    get_y(const Atom& a)const
    {
      if(this->m_atom_map.find(a.atom_serial_number()) == this->m_atom_map.end())
	std::cerr << "Warning : atom not found in covalent structure. Possible causes are : (i) the atom has not been properly loaded, (ii) the atom is not embedded, or (iii) the residue is missing." << std::endl;
      assert(this->m_atom_map.find(a.atom_serial_number()) != this->m_atom_map.end());
      Particle_rep p = this->m_atom_map.at(a.atom_serial_number());
      return this->m_structure.get_y(this->m_conformation, p);
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    FT
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    get_z(const Atom& a)const
    {
      if(this->m_atom_map.find(a.atom_serial_number()) == this->m_atom_map.end())
	std::cerr << "Warning : atom not found in covalent structure. Possible causes are : (i) the atom has not been properly loaded, (ii) the atom is not embedded, or (iii) the residue is missing." << std::endl;
      assert(this->m_atom_map.find(a.atom_serial_number()) != this->m_atom_map.end());
      Particle_rep p = this->m_atom_map.at(a.atom_serial_number());
      return this->m_structure.get_z(this->m_conformation, p);
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    FT&
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    get_x(const Atom& a)
    {
      if(this->m_atom_map.find(a.atom_serial_number()) == this->m_atom_map.end())
	std::cerr << "Warning : atom not found in covalent structure. Possible causes are : (i) the atom has not been properly loaded, (ii) the atom is not embedded, or (iii) the residue is missing." << std::endl;
      assert(this->m_atom_map.find(a.atom_serial_number()) != this->m_atom_map.end());
      Particle_rep p = this->m_atom_map.at(a.atom_serial_number());
      return this->m_structure.get_x(this->m_conformation, p);
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    FT&
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    get_y(const Atom& a)
    {
      if(this->m_atom_map.find(a.atom_serial_number()) == this->m_atom_map.end())
	std::cerr << "Warning : atom not found in covalent structure. Possible causes are : (i) the atom has not been properly loaded, (ii) the atom is not embedded, or (iii) the residue is missing." << std::endl;
      assert(this->m_atom_map.find(a.atom_serial_number()) != this->m_atom_map.end());
      Particle_rep p = this->m_atom_map.at(a.atom_serial_number());
      return this->m_structure.get_y(this->m_conformation, p);
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    FT&
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    get_z(const Atom& a)
    {
      if(this->m_atom_map.find(a.atom_serial_number()) == this->m_atom_map.end())
	std::cerr << "Warning : atom not found in covalent structure. Possible causes are : (i) the atom has not been properly loaded, (ii) the atom is not embedded, or (iii) the residue is missing." << std::endl;
      Particle_rep p = this->m_atom_map.at(a.atom_serial_number());
      return this->m_structure.get_z(this->m_conformation, p);
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Point_3
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    get_coordinates(const Atom& a)const
    {
      return Point_3(this->get_x(a), this->get_y(a), this->get_z(a));
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Atom&
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    get_atom(const std::string& atom_name, Residue& res)
    {
      for(Residue_atoms_iterator it = this->atoms_begin(res); it != this->atoms_end(res); it++)
        if((*it).atom_name().compare(atom_name) == 0)
          return *it;
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    const typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Atom&
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    get_atom(const std::string& atom_name, const Residue& res) const
    {
      for(Residue_atoms_iterator it = this->atoms_begin(res); it != this->atoms_end(res); it++)
        if((*it).atom_name().compare(atom_name) == 0)
          return *it;
    }
    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    const typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Residue&
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    get_residue(unsigned resn)const
    {
      //There is only one chain
      return this->m_model.get_residue(this->m_chain_id, resn);
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    FT
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    get_phi_angle(unsigned resn) const
    {
      //There is only one chain
      return this->get_phi_angle(this->m_model.get_residue(this->m_chain_id, resn));
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    FT
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    get_psi_angle(unsigned resn) const
    {
      //There is only one chain
      return this->get_psi_angle(this->m_model.get_residue(this->m_chain_id, resn));
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    FT
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    get_omega_angle(unsigned resn) const
    {
      //There is only one chain
      return this->get_omega_angle(this->m_model.get_residue(this->m_chain_id, resn));
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    FT
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    get_phi_angle(const Residue& res) const
    {
      if(res.residue_sequence_number() == m_N_terminal->residue_sequence_number())
	std::cerr << "Warning : trying to compute phi angle on the N terminal residue" << std::endl;
      assert(res.residue_sequence_number() != m_N_terminal->residue_sequence_number());
      Internal_coordinates ic;
      Particle_rep c1, n, ca, c2;

      for(typename Residue::Atoms_const_iterator it = res.atoms_begin(); it != res.atoms_end(); it++)
        {
          if((*it).atom_name().compare("N") == 0)
            n = this->m_atom_map.at(it->atom_serial_number());
          if((*it).atom_name().compare("CA") == 0)
            ca = this->m_atom_map.at(it->atom_serial_number());
          if((*it).atom_name().compare("C") == 0)
            c2 = this->m_atom_map.at(it->atom_serial_number());
        }

      //The first Carbon is contained in the previous residue, hence the incident atoms iterator
      for(Incident_atoms_const_iterator it = this->incident_atoms_begin(*(*this)[n]); it != this->incident_atoms_end(*(*this)[n]); it++)
        {
          if((*it).atom_name().compare("C") == 0)
            c1 = this->m_atom_map.at((*it).atom_serial_number());
        }
      //get the interal bond reps
      std::pair<bool, Bond_rep> bond1 = this->m_structure.get_bond_rep(c1, n);
      std::pair<bool, Bond_rep> bond2 = this->m_structure.get_bond_rep(n, ca);
      std::pair<bool, Bond_rep> bond3 = this->m_structure.get_bond_rep(ca, c2);
      assert(bond1.first && bond2.first && bond3.first);

      //get the internal bond angle rep
      std::pair<bool, Torsion_angle_rep> dihedral_angle = this->m_structure.get_torsion_angle_rep(bond1.second, bond2.second, bond3.second);

      //return the valence angle
      return ic.get_dihedral_angle(this->m_conformation, this->m_structure, dihedral_angle.second);
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    FT
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    get_psi_angle(const Residue& res) const
    {
      Internal_coordinates ic;
      Particle_rep n1, ca, c, n2;

      for(typename Residue::Atoms_const_iterator it = res.atoms_begin(); it != res.atoms_end(); it++)
        {
          if((*it).atom_name().compare("N") == 0)
            n1 = this->m_atom_map.at(it->atom_serial_number());
          if((*it).atom_name().compare("CA") == 0)
            ca = this->m_atom_map.at(it->atom_serial_number());
          if((*it).atom_name().compare("C") == 0)
            c = this->m_atom_map.at(it->atom_serial_number());
        }

      //The second N is contained in the next residue, hence the incident atoms iterator
      for(Incident_atoms_const_iterator it = this->incident_atoms_begin(*(*this)[c]); it != this->incident_atoms_end(*(*this)[c]); it++)
        {
          if((*it).atom_name().compare("N") == 0)
            n2 = this->m_atom_map.at((*it).atom_serial_number());
        }

      //get the interal bond reps
      std::pair<bool, Bond_rep> bond1 = this->m_structure.get_bond_rep(n1, ca);
      std::pair<bool, Bond_rep> bond2 = this->m_structure.get_bond_rep(ca, c);
      std::pair<bool, Bond_rep> bond3 = this->m_structure.get_bond_rep(c, n2);
      assert(bond1.first && bond2.first && bond3.first);

      //get the internal bond angle rep
      std::pair<bool, Torsion_angle_rep> dihedral_angle = this->m_structure.get_torsion_angle_rep(bond1.second, bond2.second, bond3.second);

      //return the valence angle
      return ic.get_dihedral_angle(this->m_conformation, this->m_structure, dihedral_angle.second);
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    FT
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    get_omega_angle(const Residue& res) const
    {
      Internal_coordinates ic;
      Particle_rep ca1, c, n, ca2;

      for(typename Residue::Atoms_const_iterator it = res.atoms_begin(); it != res.atoms_end(); it++)
        {
          if((*it).atom_name().compare("CA") == 0)
            ca1 = this->m_atom_map.at(it->atom_serial_number());
          if((*it).atom_name().compare("C") == 0)
            c = this->m_atom_map.at(it->atom_serial_number());
        }

      //The N and second CA are contained in the next residue, hence the incident atoms iterator
      for(Incident_atoms_const_iterator it = this->incident_atoms_begin(*(*this)[c]); it != this->incident_atoms_end(*(*this)[c]); it++)
        {
          if((*it).atom_name().compare("N") == 0)
            n = this->m_atom_map.at((*it).atom_serial_number());
        }

      //The first Carbon is contained in the previous residue, hence the incident atoms iterator
      for(Incident_atoms_const_iterator it = this->incident_atoms_begin(*(*this)[c]); it != this->incident_atoms_end(*(*this)[c]); it++)
        {
          if((*it).atom_name().compare("N") == 0)
            n = this->m_atom_map.at((*it).atom_serial_number());
        }

      for(Incident_atoms_const_iterator it = this->incident_atoms_begin(*(*this)[n]); it != this->incident_atoms_end(*(*this)[n]); it++)
        {
          if((*it).atom_name().compare("CA") == 0)
            ca2 = this->m_atom_map.at((*it).atom_serial_number());
        }

      //get the interal bond reps
      std::pair<bool, Bond_rep> bond1 = this->m_structure.get_bond_rep(ca1, c);
      std::pair<bool, Bond_rep> bond2 = this->m_structure.get_bond_rep(c, n);
      std::pair<bool, Bond_rep> bond3 = this->m_structure.get_bond_rep(n, ca2);
      assert(bond1.first && bond2.first && bond3.first);

      //get the internal bond angle rep
      std::pair<bool, Torsion_angle_rep> dihedral_angle = this->m_structure.get_torsion_angle_rep(bond1.second, bond2.second, bond3.second);

      //return the valence angle
      return ic.get_dihedral_angle(this->m_conformation, this->m_structure, dihedral_angle.second);
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Point_3
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    compute_heavy_atoms_center_of_mass(int cc)const
    {
      const Molecular_covalent_structure* S = &this->m_structure;
      int n = this->m_components.size();
      if(cc >= 0 && cc < n)
	S = &this->m_components[cc];
      
      double com_x = 0, com_y = 0, com_z = 0, num_heavy_atoms = 0; 
      for(Particles_iterator it = S->particles_begin(); it != S->particles_end(); it++)
        {
          if(S->get_graph()[*it].atom->element().compare("H") == 0)
            continue;

          com_x += this->get_x(*S->get_graph()[*it].atom);
          com_y += this->get_y(*S->get_graph()[*it].atom);
          com_z += this->get_z(*S->get_graph()[*it].atom);

          num_heavy_atoms += 1;
        }
      com_x /= num_heavy_atoms;
      com_y /= num_heavy_atoms;
      com_z /= num_heavy_atoms;

      return Point_3(com_x, com_y, com_z);
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    unsigned
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>:: 
    get_number_of_embedded_particles(int cc)const
    {
      int n = this->m_components.size();
      if(cc < 0 || cc >= n)
	return this->m_structure.get_number_of_embedded_particles();
      else
	return this->m_components[cc].get_number_of_embedded_particles();
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    bool
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>:: 
    is_fully_embedded(int cc)const
    {
      int n = this->m_components.size();
      if(cc < 0 || cc >= n)
	return this->m_structure.is_fully_embedded();
      else
	return this->m_components[cc].is_fully_embedded();
    }


    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    unsigned
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>:: 
    get_number_of_particles(int cc)const
    {
      int n = this->m_components.size();
      if(cc < 0 || cc >= n)
	return this->m_structure.get_number_of_particles();
      else
	return this->m_components[cc].get_number_of_particles();
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    unsigned
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>:: 
    get_number_of_components()const
    {
      return this->m_components.size();
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    const typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::Residue&
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>:: 
    get_first_residue(int cc)const
    {
      int n = this->m_components.size();
      if(cc >= 0 && cc < n)
	{
	  return this->m_model.get_chain(this->m_chain_id).get_residue(this->m_components_resids[cc].first.first, this->m_components_resids[cc].first.second);
	}
      else
	return *this->m_N_terminal;
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    const typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::Residue&
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>:: 
    get_last_residue(int cc)const
    {
      int n = this->m_components.size();
      if(cc >= 0 && cc < n)
	{
	  return this->m_model.get_chain(this->m_chain_id).get_residue(this->m_components_resids[cc].second.first, this->m_components_resids[cc].second.second);
	}
      else
	return *this->m_C_terminal;
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    unsigned
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>:: 
    get_number_of_embedded_bonds(int cc)const
    {
      int n = this->m_components.size();
      if(cc < 0 || cc >= n)
	return this->m_structure.get_number_of_embedded_bonds();
      else
	return this->m_components[cc].get_number_of_embedded_bonds();
    }


    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    unsigned
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>:: 
    get_number_of_bonds(int cc)const
    {
      int n = this->m_components.size();
      if(cc < 0 || cc >= n)
	return this->m_structure.get_number_of_bonds();
      else
	return this->m_components[cc].get_number_of_bonds();
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Bond_pair
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    get_particles(const Bond_rep& b) const
    {
      return this->m_structure.get_particles(b);
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Particle_rep
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    get_particle_rep(const Atom& a)const
    {
      assert(this->m_atom_map.find(a.atom_serial_number()) != this->m_atom_map.end());
      return this->m_atom_map.at(a.atom_serial_number());
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    const typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Molecular_covalent_structure&
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    get_covalent_structure()const
    {
      return this->m_structure;
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    const typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Molecular_covalent_structure&
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    get_covalent_structure_component(int cc)const
    {
      return this->m_components[cc];
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    const typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Conformation_type&
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    get_conformation()const
    {
      return this->m_conformation;
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    void
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    set_conformation(const Conformation_type& C)
    {
      this->m_conformation = C;
    };

  }//end namespace CSB
}//end namespace SBL

#endif
