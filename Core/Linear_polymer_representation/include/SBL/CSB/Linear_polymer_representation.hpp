#pragma once

#include <algorithm>
#include <boost/iterator/filter_iterator.hpp>

#include <CGAL/Cartesian_d.h>

#include <SBL/CSB/Molecular_primitive_internal_coordinates.hpp>
#include <SBL/CSB/Molecular_covalent_structure.hpp>
#include <SBL/CSB/Particle_info_biomolecules.hpp>

#include <SBL/CSB/CGAL/EPIC_kernel_with_atom.h>

/** \file Linear_polymer_representation.hpp
   \brief A convenient wrapper for accessing all important chain information such as: the covalent structure,
   the conformation, the hierarchical info (residues, secondary structure elements, etc...).
   \author Frederic Cazals and Charles Robert
   \details
   <b>Namespace</b>: None\n
   <b>Dependency level</b>: 0\n
   <b>Dependency list</b>: None\n
   <b>External Dependency list</b> : None\n

*/

namespace SBL {
  namespace CSB {
    //List of classes
    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>    class T_Linear_polymer_representation;


    /**
       \sbl_add_package_main_class{Linear_polymer_representation, T_Biopolymer_chain_representation,
       Representation of a single biopolymer chain,
       \tparam ParticleTraits Traits class providing the particle type\, see package \sbl_ref_package{ParticleTraits}
       \tparam MolecularCovalentStructure Graph representation of a covalent structure.
       \tparam ConformationType Representation of a conformation as a point in dimension D\, where D is three times the number of particles in the conformation.

       }
    */

    // Contains all the generic stuff in a chain: iterations on atoms, residues, neighbors, etc
   template <class ParticleTraits,
              class MolecularCovalentStructure = SBL::CSB::T_Molecular_covalent_structure<SBL::CSB::T_Particle_info_biomolecules<ParticleTraits> >,
              class ConformationType = std::vector<SBL::CSB::EPIC_kernel_with_atom::FT>,
              class DAMT = std::map<void, boost::tuple<std::string, std::string, std::string, std::string>> >
    class T_Linear_polymer_representation
    {
      // template <class T> friend class T_Nucleic_acid_representation;

      //Types
    public:
      //! Traits class defining types related to a particle, see \sbl_ref_package{ParticleTraits}.
      typedef ParticleTraits                                                        Particle_traits;
      //! \copydoc SBL::CSB::T_Molecular_covalent_structure
      typedef MolecularCovalentStructure                                            Molecular_covalent_structure;
      //! Representation of a conformation, see package \sbl_ref_package{Molecular_conformation}
      typedef ConformationType                                                      Conformation_type;

      typedef DAMT                                           Dihedral_angles_map_type;
      typedef typename Dihedral_angles_map_type::key_type    DA_key_type; // names or enum
      typedef typename Dihedral_angles_map_type::mapped_type DA_valueType;// 4-tuples

      //! The class itself
      typedef T_Linear_polymer_representation<Particle_traits, Molecular_covalent_structure,Conformation_type,Dihedral_angles_map_type>     Self;

    protected:

      //Internal Classes
      class Is_Heavy;

    public:
      // Public class to be instantiated with the names of the angles used
      class Is_Chosen_angle;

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
      //! \brief Iterator through the atoms of the chain backbone.
      class Backbone_iterator;

      //! \class Backbone_const_iterator
      //! \brief Iterator through the atoms of the chain backbone (const).
      class Backbone_const_iterator;

      //! \class Residue_atoms_iterator
      //! \brief Iterator through all the atoms of an input residue.
      class Residue_atoms_iterator;

      //! \class Residue_atoms_const_iterator
      //! \brief Iterator through all the atoms of an input residue (const).
      class Residue_atoms_const_iterator;

      //! \class Bond_iterator
      //! \brief Iterator through all the bonds in the chain.
      class Bond_iterator;

      //! \class Bond_const_iterator
      //! \brief Iterator through all the bonds in the chain (const).
      class Bond_const_iterator;

      //! \class Bond_angle_iterator
      //! \brief Iterator through all the valence angles in the chain.
      class Bond_angle_iterator;

      //! \class Bond_angle_const_iterator
      //! \brief Iterator through all the valence angles in the chain (const).
      class Bond_angle_const_iterator;

      //! \class Dihedral_angle_iterator
      //! \brief Iterator through all the proper dihedral angles in the chain.
      class Dihedral_angle_iterator;

      //! \class Dihedral_angle_const_iterator
      //! \brief Iterator through all the proper dihedral angles in the chain (const).
      class Dihedral_angle_const_iterator;

      //! \class Ordered_chain_iterator
      //! \brief Generic dihedral angle iterator for arbitrary ordred atom chain
      class Ordered_chain_iterator;

      //! \class Ordered_chain_cosnt_iterator
      //! \brief Generic dihedral angle iterator for arbitrary ordred atom chain (const)
      class Ordered_chain_const_iterator;

      //Internal types

    protected:
      typedef SBL::CSB::T_Conformation_traits<ConformationType>                  Conformation_traits;
      typedef typename Molecular_covalent_structure::Particle_info_traits           Particle_info_traits;
      typedef typename Molecular_covalent_structure::Particle_rep                   Particle_rep;
      typedef typename Molecular_covalent_structure::Bond_rep                       Bond_rep;
      typedef typename Molecular_covalent_structure::Bond_angle_rep                 Bond_angle_rep;
      typedef typename Molecular_covalent_structure::Torsion_angle_rep              Torsion_angle_rep;
      typedef typename Molecular_covalent_structure::Particles_iterator             Particles_iterator;
      typedef typename Molecular_covalent_structure::Incident_bonds_iterator        Incident_bonds_iterator;
      typedef std::pair<Particle_rep, Particle_rep>                                 Bond_pair;
      typedef typename std::map<unsigned, Particle_rep>                             AtomId_to_particleRep_map_type;

      typedef SBL::CSB::T_Molecular_primitive_internal_coordinates
      <Conformation_type, Molecular_covalent_structure>                             Internal_coordinates;

      //Public types

    public:
      //! Representation of the number type
      typedef typename SBL::CSB::EPIC_kernel_with_atom::FT                       FT;

      //! Geometric representation of an atom, i.E a 3D point
      typedef typename  SBL::CSB::EPIC_kernel_with_atom::Point_3                 Point_3;

      //! Biophysical representation of a linear polymer
      typedef typename ParticleTraits::Molecular_system                             Molecular_system;

      //! Biophysical representation of a model of the linear polymer
      typedef typename Molecular_system::Model                                      Molecular_model;

      //! Biophysical representation of chain of a model of the linear polymer
      typedef typename Molecular_system::Chain                                      Chain;

      //! Biophysical representation of a residue
      typedef typename Molecular_system::Residue                                    Residue;

      //! Biophysical representation of an atom
      typedef typename Residue::Atom                               Atom;

      //! Iterator through all residues within the polypetide chain
      typedef typename Chain::Residues_iterator                           Residues_iterator;

      //! Iterator through all residues within the polypetide chain (const)
      typedef typename Chain::Residues_const_iterator                     Residues_const_iterator;

      //! Iterator through all atoms within the chain
      typedef typename Molecular_model::Chain::Atoms_iterator                              Atoms_iterator;

      //! Iterator through all atoms within the chain (const)
      typedef typename Molecular_model::Chain::Atoms_const_iterator                        Atoms_const_iterator;

      //! Iterator through all the c-alpha atoms within the chain
      typedef boost::filter_iterator<Is_Heavy, Atoms_iterator>                      Heavy_iterator;

      //! Iterator through all the c-alpha atoms within the chain (const)
      typedef boost::filter_iterator<Is_Heavy, Atoms_const_iterator>                Heavy_const_iterator;

      //! Iterator through all dihedral angles of a chosen type within the polypeptide chain
      typedef boost::filter_iterator<Is_Chosen_angle, Dihedral_angle_iterator>         Chosen_angle_iterator;

      //! Iterator through all dihedral angles of a chosen type within the polypeptide chain (const)
      typedef boost::filter_iterator<Is_Chosen_angle,  Dihedral_angle_const_iterator>   Chosen_angle_const_iterator;

      //! \name Attributes
      //! @{


    protected:

      //! The N-terminal residue of the chain
      const Residue*                              m_first_residue;
      //! The C-terminal residue of the chain
      const Residue*                              m_last_residue;

      std::vector<std::string> m_backbone_trace;
      unsigned m_backbone_trace_size; // size(m_backbone_trace)

      //! Contains the hierarchical info for polymers (Residues, Atoms) but not the SSE
      Chain&                                      m_chain;

      //! The covalent structure of the chain
      Molecular_covalent_structure&               m_covalent_structure;

      //! The conformation of the chain
      Conformation_type                           m_conformation;

      //! The mapping from an atom serial number to its vertex id in the graph of the covalent structure
      AtomId_to_particleRep_map_type             m_atomId_to_particleRep;

      //! The chain ID
      char                                        m_chain_id;

	  // chr adds
      //! The chain type
      std::string                                 m_chain_type;

      //! The components of this chain, when there are multiple connected components
      std::vector<Molecular_covalent_structure>   m_components;

      //! The bounding residue ids for each component
      std::vector<std::pair<std::pair<int, char>, std::pair<int, char> > >           m_components_resids;

      // The static map created by the derived class
      static Dihedral_angles_map_type s_da_map;

      //! @}
      //! \name Constructors
      //! @{

    public:

      /** \fn T_Linear_polymer_representation()
	  \brief Builds an empty polymer chain*/
      T_Linear_polymer_representation();

      /** \fn T_Linear_polymer_representation(Chain& c, Molecular_covalent_structure& s, const Conformation_type& c)
	  \brief Builds a polymer  chain based on the biophysical information from the input model, the topology from the input covalent structure, and the geometry from the input conformation
	  \param m input chain from a biophysical  model
	  \param s input covalent structure
	  \param c input geometrical conformation
      */
      T_Linear_polymer_representation(Chain& c, Molecular_covalent_structure& s, const Conformation_type& mc);

      //! @}
      //! \name Operators
      //! @{

  T_Linear_polymer_representation& operator = (const T_Linear_polymer_representation& other)
        {
          return *this;
        }

    public:

     /** \fn const Atom* operator[](const Particle_rep& p) const
	  \brief Operator for allowing access to a particle given it's index in the covalent structure.
	  \param p Reference to the representation of the particle (or index) in the covalent structure.
	  \return Return a pointer to the particle in question. This in terms allows access to all the particle information through its dedicated accessors.*/
      inline const Atom* operator[](const Particle_rep& p) const;

      //! \fn Bond_pair get_particles(const Bond_rep& b) const
      //! \brief Function to get the particle representations from a bond.
      //! \param b Reference to the representation of a bond
      //! in the covalent structure.
      //! \return Return a pair of particle representations (which are ment to be handled internally)
      inline Bond_pair get_particles(const Bond_rep& b) const;

      //! \fn std::pair<bool, const Atom*> get_atom(const std::string& atom_name, const Residue& res) const
      //! \brief Function to get the specified atom from the specified residue
      //! \param atom_name The name of the atom
      //! \param res The residue containing wanted atom
      //! \return Return a pair with (false, nullptr) if the atom is not present or (true, atom) if it is
      inline std::pair<bool, const Atom*> get_atom(const std::string& atom_name, const Residue& res) const;

      //! \fn std::pair<bool, const Atom*> get_incident_atom(std::string incident_atom_name, Residue& res) const
      //! \brief Function to get the specified atom from the incident atoms of another atom
      //! \param incident_atom_name The name of the atom
      //! \param atom The atom incident to the wanted atom
      //! \return Return a pair with (false, nullptr) if the atom is not present or (true, atom) if it is
      inline std::pair<bool, const Atom*> get_incident_atom(const std::string& incident_atom_name, const Atom* atom) const;

      //! \fn  std::pair<bool, FT> get_backbone_torsion_angle(int offset_starting_atom, const Residue& res) const;
      //! \brief Function to get the backbone torsion angle specificied with an offset from a residue
      //! \param offset_starting_atom offset describing the torsion angle
      //! \param res The residue from which the offset is applied to find the torsion angle
      //! \return Return a pair with (false, min_FT) if the torsion angle is not present or (true, angle) if it is
      inline std::pair<bool, FT> get_backbone_torsion_angle(int offset_starting_atom, const Residue& res) const;

      //! @}
      //! \name Accessors
      //! @{

public:

      //! \fn char get_chain_id() const
      //! \return Return the chain ID
      char get_chain_id()const;

      // chr adds
      //! \fn void set_chain_type()
      //! \brief Set the linear chain type specifier m_chain_type.
      //! \param (none).
      //! \return (none)
      inline void set_chain_type();

      // chr adds
      //! \fn std::string get_chain_type()
      //! \brief Set the linear chain type specifier m_chain_type.
      //! \param (none).
      //! \return (none)
      std::string get_chain_type();

      // chr adds
      //! \fn char get_res_backbone_size() const
      //! \return Return the chain ID
      int get_res_backbone_size()const;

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

    public:

      //! \fn unsigned get_number_of_residues()const
      //! \brief Return the number of residues in the chain or in a component
      //! \return Return the residue count as an unsigned
      inline unsigned get_number_of_residues()const{
	return std::distance<Residues_const_iterator>(this->residues_begin(), this->residues_end());}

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

      //! \fn const Conformation_type& get_conformation()const
      //! \brief Return the underlying geometrical conformation
      //! \return Underlying conformation
      inline const Conformation_type& get_conformation()const;

      //! @}
      //! \name Modifiers
      //! @{
    private:
      //! \fn void build_model_to_covalent_structure_mapping()
      //! \brief Build the mapping from the Molecular_system atoms to their vertices in the
      //! covalent structure
      inline void build_model_to_covalent_structure_mapping();


      // a pure virtual function that will be implemented by derived classes
      inline void find_first_and_last_residues();

    public:

      //! \fn void set_conformation(Conformation_type& C)
      //! \brief Modify the conformation
      //! \param C Reference to the new conformation
      inline void set_conformation(Conformation_type& C);

      //! @}
      //! \name Internal modifiers
      //! @{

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

      //! \fn Calpha_iterator heavy_begin()
      //! \brief For iterating on the heavy atoms of the polymer.
      //! \return Return the begin iterator for the heavy atoms.
      inline Heavy_iterator heavy_begin();

      //! \fn Calpha_iterator heavy_end()
      //! \brief For iterating on the heavy atoms of the polymer.
      //! \return Return the end iterator for the heavy atoms.
      inline Heavy_iterator heavy_end();

      //! \fn Calpha_const_iterator heavy_begin() const
      //! \brief For iterating on the heavy atoms of the polymer.
      //! \return Return the begin iterator for the heavy atoms.
      inline Heavy_const_iterator heavy_begin() const;

      //! \fn Calpha_const_iterator heavy_end() const
      //! \brief For iterating on the heavy atoms of the polymer.
      //! \return Return the end iterator for the heavy atoms.
      inline Heavy_const_iterator heavy_end() const;

      // CHR declare Chosen_angle_iterators
      //! \fn Chosen_angle_iterator chosen_angles_begin()
      //! \brief For iterating on the phi angles of the polymer.
      //! \return Return the begin iterator for the phi angles.
      inline Chosen_angle_iterator chosen_angles_begin(Is_Chosen_angle is_angle_predicate);

      //! \fn Chosen_angle_iterator chosen_angles_end()
      //! \brief For iterating on the phi angles of the polymer.
      //! \return Return the end iterator for the phi angles.
      inline Chosen_angle_iterator chosen_angles_end(Is_Chosen_angle is_angle_predicate);

      //! \fn Chosen_angle_iterator chosen_angles_begin() const
      //! \brief For iterating on the phi angles of the polymer.
      //! \return Return the begin iterator for the phi angles.
      inline Chosen_angle_const_iterator chosen_angles_begin(Is_Chosen_angle is_angle_predicate) const;

      //! \fn Chosen_angle_iterator chosen_angles_end() const
      //! \brief For iterating on the phi angles of the polymer.
      //! \return Return the end iterator for the phi angles.
      inline Chosen_angle_const_iterator chosen_angles_end(Is_Chosen_angle is_angle_predicate) const;

      //! \fn Bond_iterator bonds_begin()
      //! \brief For iterating on the bonds of the polymer.
      //! \return Return the begin iterator for the bonds.
      inline Bond_iterator bonds_begin();

      //! \fn Bond_iterator bonds_end()
      //! \brief For iterating on the bonds of the polymer.
      //! \return Return the end iterator for the bonds.
      inline Bond_iterator bonds_end();

      //! \fn Bond_const_iterator bonds_begin() const
      //! \brief For iterating on the bonds of the polymer.
      //! \return Return the begin iterator for the bonds.
      inline Bond_const_iterator bonds_begin() const;

      //! \fn Bond_const_iterator bonds_end() const
      //! \brief For iterating on the bonds of the polymer.
      //! \return Return the end iterator for the bonds.
      inline Bond_const_iterator bonds_end() const;

      //! \fn Bond_angle_iterator bond_angles_begin()
      //! \brief For iterating on the bond angles of the polymer.
      //! \return Return the begin iterator for the bond angles.
      inline Bond_angle_iterator bond_angles_begin();

      //! \fn Bond_angle_iterator bond_angles_end()
      //! \brief For iterating on the bond angles of the polymer.
      //! \return Return the end iterator for the bond angles.
      inline Bond_angle_iterator bond_angles_end();

      //! \fn Bond_angle_const_iterator bond_angles_begin() const
      //! \brief For iterating on the bond angles of the polymer.
      //! \return Return the begin iterator for the bond angles.
      inline Bond_angle_const_iterator bond_angles_begin() const;

      //! \fn Bond_angle_const_iterator bond_angles_end() const
      //! \brief For iterating on the bond angles of the polymer.
      //! \return Return the end iterator for the bond angles.
      inline Bond_angle_const_iterator bond_angles_end() const;

      //! \fn Dihedral_angle_iterator dihedral_angles_begin()
      //! \brief For iterating on the dihedral angles of the polymer.
      //! \return Return the begin iterator for the dihedral angles.
      Dihedral_angle_iterator dihedral_angles_begin();

      //! \fn Dihedral_angle_iterator dihedral_angles_end()
      //! \brief For iterating on the dihedral angles of the polymer.
      //! \return Return the end iterator for the dihedral angles.
      inline Dihedral_angle_iterator dihedral_angles_end();

      //! \fn Dihedral_angle_const_iterator dihedral_angles_begin() const
      //! \brief For iterating on the dihedral angles of the polymer.
      //! \return Return the begin iterator for the dihedral angles.
      inline Dihedral_angle_const_iterator dihedral_angles_begin() const;

      //! \fn Dihedral_angle_const_iterator dihedral_angles_end() const
      //! \brief For iterating on the dihedral angles of the polymer.
      //! \return Return the end iterator for the dihedral angles.
      inline Dihedral_angle_const_iterator dihedral_angles_end() const;

    };

    //Implementation
    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    class T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::Bond
    {

    private:
	  // friend class T_Linear_polymer_representation;
      const Self* m_P; // the chain giving the context
      boost::tuple<const Atom&, const Atom&> m_bond;

    public:

      Bond(const Atom& a, const Atom& b, const Self* P)
        : m_P(P),
          m_bond(a, b)
      { }

      Bond(const Bond& other)
        : m_P(other.m_P),
          m_bond(boost::get<0>(other.m_bond), boost::get<1>(other.m_bond))
      { }

      //! Access to the first atom in the bond
      const Atom& get_first_atom() const      {        return boost::get<0>(this->m_bond);      }

      //! Access to the second atom in the bond
      const Atom& get_second_atom() const      {        return boost::get<1>(this->m_bond);      }

      //! Access to the length of the bond
      FT get_bond_length() const
      {
        const Atom& a = boost::get<0>(this->m_bond);
        const Atom& b = boost::get<1>(this->m_bond);
        return CGAL::sqrt(CGAL::squared_distance(this->m_P->get_coordinates(a), this->m_P->get_coordinates(b)));
      }
    };//end class Bond

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    class T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::Is_Heavy
    {
    public:
      bool operator()(const Atom& a)const {return a.element().compare("H") != 0;      }
    };//end class Is_Heavy


    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    class T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::Is_Chosen_angle
    {
    private:
      typedef typename DAMT::key_type    DA_key_type;
      DA_key_type chosen_angle;

    public:
      Is_Chosen_angle(DA_key_type angle) : chosen_angle(angle) {}
      bool operator()(const Dihedral_angle& t)const{ return t.has_type(chosen_angle);}
    };// end class Is_Chosen_angle


    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    class T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::Bond_angle
    {
    private:
      // friend class T_Linear_polymer_representation;
      const Self* m_P; // the chain giving the context
      boost::tuple<const Atom&, const Atom&, const Atom&> m_bond_angle;
      Internal_coordinates m_ic;

    public:

      Bond_angle(const Atom& a, const Atom& b, const Atom& c, const Self* P)
        : m_P(P),
          m_bond_angle(a, b, c)
      {}

      Bond_angle(const Bond_angle& other)
        : m_P(other.m_P),
          m_bond_angle(boost::get<0>(other.m_bond_angle), boost::get<1>(other.m_bond_angle), boost::get<1>(other.m_bond_angle))
      {}

      //! Return the bond at the left of the angle.
      Bond get_left_bond()
      {
        return Bond(boost::get<0>(this->m_bond_angle), boost::get<1>(this->m_bond_angle), this->m_P);
      }

      //! Return the bond at the right of the angle.
      Bond get_right_bond()
      {
        return Bond(boost::get<1>(this->m_bond_angle), boost::get<2>(this->m_bond_angle), this->m_P);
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
        Particle_rep a = this->m_P->m_atomId_to_particleRep.at(boost::get<0>(this->m_bond_angle).atom_serial_number());
        Particle_rep b = this->m_P->m_atomId_to_particleRep.at(boost::get<1>(this->m_bond_angle).atom_serial_number());
        Particle_rep c = this->m_P->m_atomId_to_particleRep.at(boost::get<2>(this->m_bond_angle).atom_serial_number());

        //get the interal bond reps
        std::pair<bool, Bond_rep> bond1 = this->m_P->m_covalent_structure.get_bond_rep(a, b);
        std::pair<bool, Bond_rep> bond2 = this->m_P->m_covalent_structure.get_bond_rep(b, c);
        assert(bond1.first && bond2.first);

        //get the internal bond angle rep
        std::pair<bool, Bond_angle_rep> bond_angle = this->m_P->m_covalent_structure.get_bond_angle_rep(bond1.second, bond2.second);

        //return the valence angle
        return this->m_ic.get_valence_angle(this->m_P->m_conformation, this->m_P->m_covalent_structure, bond_angle.second);
      }

    };//end class Bond_angle


    // Class Dihedral_angle
    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMapType>
    class T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType,DAMapType>::Dihedral_angle
    {
    private:
      // friend class T_Linear_polymer_representation;
      const Self* m_P; // the chain giving the context
      boost::tuple<const Atom&, const Atom&, const Atom&, const Atom&> m_dihedral_angle;
      Internal_coordinates m_ic;


    public:
     bool has_type(DA_key_type da_type) const{
	// grab the names of the 4 atoms and get the corresponding DA name from the map
	std::string n1 = boost::get<0>(m_dihedral_angle).atom_name();
	std::string n2 = boost::get<1>(m_dihedral_angle).atom_name();
	std::string n3 = boost::get<2>(m_dihedral_angle).atom_name();
	std::string n4 = boost::get<3>(m_dihedral_angle).atom_name();

	auto it = Self::s_da_map.find(da_type);
	assert(it != s_da_map.end());
	return it->second == std::make_tuple(n1,n2,n3,n4);
      }

      Dihedral_angle(const Atom& a, const Atom& b, const Atom& c, const Atom& d, const Self* P)
        : m_P(P),
          m_dihedral_angle(a, b, c, d)
      {}

      Dihedral_angle(const Dihedral_angle& other)
        : m_P(other.m_P),
          m_dihedral_angle(boost::get<0>(other.m_dihedral_angle), boost::get<1>(other.m_dihedral_angle), boost::get<1>(other.m_dihedral_angle), boost::get<3>(other.m_dihedral_angle))
      {}

      //! Return the leftmost bond
      Bond get_left_bond()  {return Bond(boost::get<0>(this->m_dihedral_angle), boost::get<1>(this->m_dihedral_angle), this->m_P);    }

      //! Return the central bond
      Bond get_center_bond() {return Bond(boost::get<1>(this->m_dihedral_angle), boost::get<2>(this->m_dihedral_angle), this->m_P); }

      //! Return the rightmost bond
      Bond get_right_bond()  {return Bond(boost::get<2>(this->m_dihedral_angle), boost::get<3>(this->m_dihedral_angle), this->m_P); }

      //! Return the leftmost atom
      const Atom& get_left_atom() const {return boost::get<0>(this->m_dihedral_angle); }

      //! Return the second left atom
      const Atom& get_left_center_atom() const {return boost::get<1>(this->m_dihedral_angle);  }

      //! Return the second right atom
      const Atom& get_right_center_atom() const {return boost::get<2>(this->m_dihedral_angle); }

      //! Return the rightmost atom
      const Atom& get_right_atom() const {return boost::get<3>(this->m_dihedral_angle); }

      //! Return the value of this angle
      FT get_dihedral_angle() const
      {
        //get the internal particle reps
        Particle_rep a = this->m_P->m_atomId_to_particleRep.at(boost::get<0>(this->m_dihedral_angle).atom_serial_number());
        Particle_rep b = this->m_P->m_atomId_to_particleRep.at(boost::get<1>(this->m_dihedral_angle).atom_serial_number());
        Particle_rep c = this->m_P->m_atomId_to_particleRep.at(boost::get<2>(this->m_dihedral_angle).atom_serial_number());
        Particle_rep d = this->m_P->m_atomId_to_particleRep.at(boost::get<3>(this->m_dihedral_angle).atom_serial_number());

        //get the interal bond reps
        std::pair<bool, Bond_rep> bond1 = this->m_P->m_covalent_structure.get_bond_rep(a, b);
        std::pair<bool, Bond_rep> bond2 = this->m_P->m_covalent_structure.get_bond_rep(b, c);
        std::pair<bool, Bond_rep> bond3 = this->m_P->m_covalent_structure.get_bond_rep(c, d);
        assert(bond1.first && bond2.first && bond3.first);

        //get the internal bond angle rep
        std::pair<bool, Torsion_angle_rep> dihedral_angle = this->m_P->m_covalent_structure.get_torsion_angle_rep(bond1.second, bond2.second, bond3.second);

        //return the valence angle
        return this->m_ic.get_dihedral_angle(this->m_P->m_conformation, this->m_P->m_covalent_structure, dihedral_angle.second);
      }
    };//end class Dihedral_angle



    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    class T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::Residue_atoms_iterator
    {
    public:

      typedef std::ptrdiff_t                   difference_type; //almost always ptrdif_t
      typedef Atom                             value_type; //almost always T
      typedef const Atom&                            reference; //almost always T& or const T&
      typedef const Atom*                            pointer; //almost always T* or const T*
      typedef std::forward_iterator_tag        iterator_category;  //usually std::forward_iterator_tag or similar

      typedef typename Residue::Atoms_iterator Base_iterator;

    private:

      //friend class T_Linear_polymer_representation;
      Self* m_P; // the chain giving the context
      Base_iterator m_a_it;
      Base_iterator m_end_it;

    public:

      Residue_atoms_iterator(Self* P, Residue& r)
        : Residue_atoms_iterator(P, r.atoms_begin(), r.atoms_end())
      {}

      Residue_atoms_iterator(Self* P, const Base_iterator& a_it, const Base_iterator& end_it)
        : m_P(P),
          m_a_it(a_it),
          m_end_it(end_it)
      {}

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

      reference operator*()
      {
        assert(this->m_a_it != this->m_end_it);
        //Sanity check that the atom is loaded in the covalent structure
        return *(*this->m_P)[this->m_P->m_covalent_structure.get_atom_serial_number_particle(this->m_a_it->atom_serial_number())];
      }

    };//end class Residue_atoms_iterator

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    class T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::Residue_atoms_const_iterator
    {
    public:

      typedef std::ptrdiff_t                difference_type; //almost always ptrdif_t
      typedef Atom                          value_type; //almost always T
      typedef const Atom&                         reference; //almost always T& or const T&
      typedef const Atom*                         pointer; //almost always T* or const T*
      typedef std::forward_iterator_tag     iterator_category;  //usually std::forward_iterator_tag or similar

      typedef typename Residue::Atoms_const_iterator Base_iterator;

    private:

      //friend class T_Linear_polymer_representation;
      const Self* m_P; // the chain giving the context
      Base_iterator m_a_it;
      Base_iterator m_end_it;

    public:

      Residue_atoms_const_iterator(const Self* P, const Residue& r)
        : Residue_atoms_const_iterator(P, r.atoms_begin(), r.atoms_end())
      {}

      Residue_atoms_const_iterator(const Self* P, const Base_iterator& a_it, const Base_iterator& end_it)
        : m_P(P),
          m_a_it(a_it),
          m_end_it(end_it)
      {}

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
        //Sanity check that the atom is loaded in the covalent structure
        return *(*this->m_P)[this->m_P->m_covalent_structure.get_atom_serial_number_particle(this->m_a_it->atom_serial_number())];
      }

    };//end class Residue_atoms_const_iterator

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    class T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::Incident_atoms_iterator
    {
    public:

      typedef std::ptrdiff_t            difference_type; //almost always ptrdif_t
      typedef Atom                      value_type; //almost always T
      typedef const Atom&                     reference; //almost always T& or const T&
      typedef const Atom*                     pointer; //almost always T* or const T*
      typedef std::forward_iterator_tag iterator_category;  //usually std::forward_iterator_tag or similar

    private:

      //friend class T_Linear_polymer_representation;
      Self* m_P; // the chain giving the context
      const Particle_rep& m_particle;
      Incident_bonds_iterator m_b_it;
      Incident_bonds_iterator m_end_it;

    public:

      Incident_atoms_iterator(Self* P, const Particle_rep& particle)
        : Incident_atoms_iterator(P, particle, P->m_covalent_structure.incident_bonds_begin(particle), P->m_covalent_structure.incident_bonds_end(particle))
      {}

      Incident_atoms_iterator(Self* P, const Particle_rep& particle, Incident_bonds_iterator b_it, Incident_bonds_iterator end_it)
        : m_P(P),
          m_particle(particle),
          m_b_it(b_it),
          m_end_it(end_it)
      {}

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
        return Incident_atoms_iterator(P, particle, P->m_covalent_structure.incident_bonds_end(particle), P->m_covalent_structure.incident_bonds_end(particle));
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

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    class T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::Incident_atoms_const_iterator
    {
    public:

      typedef std::ptrdiff_t            difference_type; //almost always ptrdif_t
      typedef Atom                      value_type; //almost always T
      typedef const Atom&                     reference; //almost always T& or const T&
      typedef const Atom*                     pointer; //almost always T* or const T*
      typedef std::forward_iterator_tag iterator_category;  //usually std::forward_iterator_tag or similar

    private:

      //friend class T_Linear_polymer_representation;

      const Self* m_P; // the chain giving the context
      const Particle_rep& m_particle;
      Incident_bonds_iterator m_b_it;
      Incident_bonds_iterator m_end_it;

    public:

      Incident_atoms_const_iterator(const Self* P, const Particle_rep& particle)
        : Incident_atoms_const_iterator(P, particle, P->m_covalent_structure.incident_bonds_begin(particle), P->m_covalent_structure.incident_bonds_end(particle))
      {}

      Incident_atoms_const_iterator(const Self* P, const Particle_rep& particle, Incident_bonds_iterator b_it, Incident_bonds_iterator end_it)
        : m_P(P),
          m_particle(particle),
          m_b_it(b_it),
          m_end_it(end_it)
      {}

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
        return Incident_atoms_const_iterator(P, particle, P->m_covalent_structure.incident_bonds_end(particle), P->m_covalent_structure.incident_bonds_end(particle));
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

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    class T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::Backbone_iterator
    {
    public:

      typedef std::ptrdiff_t            difference_type; //almost always ptrdif_t
      typedef Atom                      value_type; //almost always T
      typedef const Atom&                     reference; //almost always T& or const T&
      typedef const Atom*                     pointer; //almost always T* or const T*
      typedef std::forward_iterator_tag iterator_category;  //usually std::forward_iterator_tag or similar

    private:

      // friend class T_Linear_polymer_representation;
      Self* m_P; // the chain giving the context
      Particle_rep m_current;
      Particle_rep m_end;
      //unsigned m_next_bb_atom_index;//disabled since init was not correct in the absence of the (few) first atoms in the backbone_trace
      int  m_cc;

    public:

      Backbone_iterator(Self* P, Particle_rep current, Particle_rep end, int cc = -1)
        : m_P(P),
          m_current(current),
          m_end(end),
	  //m_next_bb_atom_index(0),
	  m_cc(cc)
      {}

      Backbone_iterator(const Backbone_iterator& it)
        : m_P(it.m_P),
          m_current(it.m_current),
          m_end(it.m_end),
	  //m_next_bb_atom_index(0),
	  m_cc(it.m_cc)
      {}

      Backbone_iterator& operator=(const Backbone_iterator& it)
      {
        this->m_P = it.m_P;
        this->m_current = it.m_current;
        this->m_end = it.m_end;
	//this->m_next_bb_atom_index = it.m_next_bb_atom_index;
        this->m_cc = it.m_cc;
        return *this;
      }

      static Backbone_iterator make_begin(Self* P, int cc = -1)
      {
        Particle_rep begin, end;
        const Residue* res = NULL;
        int n = P->m_components.size();
        if(cc < 0 || cc >= n)
          res = P->m_first_residue;
        else
          res = &P->m_chain.get_residue(P->m_components_resids[cc].first.first, P->m_components_resids[cc].first.second);
	/* // Not complete as the (few) first atoms may be absent
        for(typename Residue::Atoms_const_iterator a_it = res->atoms_begin();  a_it != res->atoms_end();   a_it++)
          // if(a_it->atom_name().compare("N") == 0) // for proteins only: check against the N of N-CA-C
          if(a_it->atom_name().compare(P->m_backbone_trace[0]) == 0)
            begin = P->m_atomId_to_particleRep.at(a_it->atom_serial_number());
	*/
	// find the first bb atom present in the residue, exit asap
	bool found=false;
	for(unsigned ii=0; ii < P->m_backbone_trace_size; ii++){
	  for(typename Residue::Atoms_const_iterator a_it = res->atoms_begin();  a_it != res->atoms_end()&& !found;   a_it++){
	    if(a_it->atom_name().compare(P->m_backbone_trace[ii]) == 0){
	      begin = P->m_atomId_to_particleRep.at(a_it->atom_serial_number()); found=true;
	    }
	  }//atoms
	  if (found) break;
	}//backbone

        if(cc < 0 || cc >= n)
          end = boost::num_vertices(P->get_covalent_structure().get_graph());
        else
          {
            res = &P->m_chain.get_residue(P->m_components_resids[cc].second.first, P->m_components_resids[cc].second.second);
            end = P->m_atomId_to_particleRep.at((*res->atoms_begin()).atom_serial_number());
            while(end < boost::num_vertices(P->get_covalent_structure().get_graph()) &&
            Particle_info_traits::residue_sequence_number(P->m_covalent_structure.get_graph()[end]) == res->residue_sequence_number())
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
            const Residue* res = &P->m_chain.get_residue(P->m_components_resids[cc].second.first, P->m_components_resids[cc].second.second);
            end = P->m_atomId_to_particleRep.at((*res->atoms_begin()).atom_serial_number());
            while(end < boost::num_vertices(P->get_covalent_structure().get_graph()) &&
            Particle_info_traits::residue_sequence_number(P->m_covalent_structure.get_graph()[end]) == res->residue_sequence_number())
              end++;
            end--;
          }

        return Backbone_iterator(P, end, end, cc);
      }

      bool operator==(const Backbone_iterator& it)const{
        return ((this->m_current >= this->m_end && it.m_current >= it.m_end) || (this->m_current == it.m_current));
      }

      bool operator!=(const Backbone_iterator& it)const{
        return !(*this == it);
      }

    // Two main steps: infer the name of the next atom; then find it in the graph
     Backbone_iterator& operator++()
      {
        if(this->m_current == this->m_end) // was >=
          return *this;

        // Get the current atom name
        std::string current_atom_name = (*this->m_P)[this->m_current]->atom_name();
        std::string next_atom_name, next_atom_name_ori;

	// Find the next atom name: essentially (current+1) mod num_atoms_in_backbone_trace
	// m_next_bb_atom_index = (m_next_bb_atom_index+1) % m_P->m_backbone_trace.size();
	// position of current_atom_name in the bb trace
	unsigned pos=0;	for(; pos<m_P->m_backbone_trace_size; pos++) if (current_atom_name == m_P->m_backbone_trace[pos]) break;
	next_atom_name = m_P->m_backbone_trace[ (pos+1)% m_P->m_backbone_trace.size() ];
	/* NB: equivalent pedantic solution
	unsigned pos = std::distance(m_P->m_backbone_trace.begin(), 
				     std::find(m_P->m_backbone_trace.begin(), m_P->m_backbone_trace.end(), current_atom_name));
	*/
	
        // Locate this atom in the graph
        bool increment = false; // check if there was an increment
        for(Incident_atoms_iterator a_it = this->m_P->incident_atoms_begin(m_current); a_it != this->m_P->incident_atoms_end(m_current); a_it++){
            if(next_atom_name.compare((*a_it).atom_name()) == 0){
	      this->m_current = this->m_P->m_atomId_to_particleRep.at((*a_it).atom_serial_number());
	      increment = true;
	      break;
	    }
	}

        // if we did not increment the iterator
        if(!increment){
            //either we have reached the end: eg we are on C of the last residue, and N was not found
            if((*this->m_P)[m_current]->residue_sequence_number() == this->m_P->m_last_residue->residue_sequence_number())
              this->m_current = this->m_end;
            //either we have reached a break in the chain, we must find the nearest particle with a model
            else{
                Particle_rep p = this->m_current + 1;
                while(p < this->m_P->get_covalent_structure().get_number_of_particles() &&
                      !(this->m_P->get_covalent_structure().has_model(p) && next_atom_name.compare((*this->m_P)[p]->atom_name()) == 0))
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

      friend Backbone_iterator& operator++(Backbone_iterator& it, int){
        return ++it;
      }

      reference operator*() const{
        assert(this->m_current < this->m_end);
	assert((*this->m_P)[m_current] != NULL);
	return *(*this->m_P)[m_current];
      }

    };//end class Backbone_iterator


    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    class T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::Backbone_const_iterator
    {
    public:

      typedef std::ptrdiff_t            difference_type; //almost always ptrdif_t
      typedef Atom                      value_type; //almost always T
      typedef const Atom&                     reference; //almost always T& or const T&
      typedef const Atom*                     pointer; //almost always T* or const T*
      typedef std::forward_iterator_tag iterator_category;  //usually std::forward_iterator_tag or similar

    private:

      // friend class T_Linear_polymer_representation;
      const Self* m_P; // the chain giving the context
      Particle_rep m_current;
      Particle_rep m_end;
      //unsigned m_next_bb_atom_index;
      int  m_cc;

      Backbone_const_iterator(const Self* P, Particle_rep current, Particle_rep end, int cc = -1)
        : m_P(P),
          m_current(current),
          m_end(end),
	  //m_next_bb_atom_index(0),
	  m_cc(cc)
      {}

    public:

      Backbone_const_iterator(const Backbone_const_iterator& it)
        : m_P(it.m_P),
          m_current(it.m_current),
          m_end(it.m_end),
	  //m_next_bb_atom_index(0),
	  m_cc(it.m_cc)
      {}

      Backbone_const_iterator& operator=(const Backbone_const_iterator& it)
      {
        this->m_P = it.m_P;
        this->m_current = it.m_current;
        this->m_end = it.m_end;
	//this->m_next_bb_atom_index = it.m_next_bb_atom_index;
        this->m_cc = it.m_cc;
        return *this;
      }

      static Backbone_const_iterator make_begin(const Self* P, int cc = -1)
      {
        Particle_rep begin, end;
	const Residue* res = NULL;
	int n = P->m_components.size();
	if(cc < 0 || cc >= n)
	  res = P->m_first_residue;
	else
	  res = &P->m_chain.get_residue(P->m_components_resids[cc].first.first, P->m_components_resids[cc].first.second);

	/* // Not complete as the (few) first atoms may be absent
	for(typename Residue::Atoms_const_iterator a_it = res->atoms_begin();  a_it != res->atoms_end();  a_it++) 
	  //if(a_it->atom_name().compare("N") == 0) // for proteins only: check against the N of N-CA-C
	  if(a_it->atom_name().compare(P->m_backbone_trace[0]) == 0)
	    begin = P->m_atomId_to_particleRep.at(a_it->atom_serial_number());
	*/
	// find the first bb atom present in the residue, exit asap
	bool found=false;
	for(unsigned ii=0; ii < P->m_backbone_trace_size; ii++){
	  for(typename Residue::Atoms_const_iterator a_it = res->atoms_begin();  a_it != res->atoms_end()&& !found;   a_it++){
	    if(a_it->atom_name().compare(P->m_backbone_trace[ii]) == 0){
	      begin = P->m_atomId_to_particleRep.at(a_it->atom_serial_number()); found=true;
	    }
	  }//atoms
	  if (found) break;
	}//backbone

	if(cc < 0 || cc >= n)
	  end = boost::num_vertices(P->get_covalent_structure().get_graph());
	else
	  {
	    res = &P->m_chain.get_residue(P->m_components_resids[cc].second.first, P->m_components_resids[cc].second.second);
	    end = P->m_atomId_to_particleRep.at((*res->atoms_begin()).atom_serial_number());
	    while(end < boost::num_vertices(P->get_covalent_structure().get_graph()) &&
		  Particle_info_traits::residue_sequence_number(P->m_covalent_structure.get_graph()[end]) == res->residue_sequence_number())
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
	    const Residue* res = &P->m_chain.get_residue(P->m_components_resids[cc].second.first, P->m_components_resids[cc].second.second);
	    end = P->m_atomId_to_particleRep.at((*res->atoms_begin()).atom_serial_number());
	    while(end < boost::num_vertices(P->get_covalent_structure().get_graph()) &&
		  Particle_info_traits::residue_sequence_number(P->m_covalent_structure.get_graph()[end]) == res->residue_sequence_number())
	      end++;
	    end--;
	  }

        return Backbone_const_iterator(P, end, end, cc);
      }

      bool operator==(const Backbone_const_iterator& it)const{
        return ((this->m_current == this->m_end && it.m_current == it.m_end) || (this->m_current == it.m_current));
      }

      bool operator!=(const Backbone_const_iterator& it)const{
        return !(*this == it);
      }

      // Two main steps: infer the name of the next atom; then find it in the graph
      Backbone_const_iterator& operator++()
      {
        if(this->m_current == this->m_end) // was >=
          return *this;

        // Get the current atom name
        std::string current_atom_name = (*this->m_P)[this->m_current]->atom_name();
        std::string next_atom_name;

	// Find the next atom name: essentially (current+1) mod num_atoms_in_backbone_trace
	// m_next_bb_atom_index = (m_next_bb_atom_index+1) % m_P->m_backbone_trace.size();
	// next_atom_name = m_P->m_backbone_trace[m_next_bb_atom_index];
	unsigned pos=0;	for(; pos<m_P->m_backbone_trace_size; pos++) if (current_atom_name == m_P->m_backbone_trace[pos]) break;
	next_atom_name = m_P->m_backbone_trace[ (pos+1)% m_P->m_backbone_trace.size() ];
	
        // Locate this atom in the graph
        bool increment = false; // check if there was an increment
        for(Incident_atoms_iterator a_it = this->m_P->incident_atoms_begin(m_current); a_it != this->m_P->incident_atoms_end(m_current); a_it++){
            if(next_atom_name.compare((*a_it).atom_name()) == 0){
                this->m_current = this->m_P->m_atomId_to_particleRep.at((*a_it).atom_serial_number());
                increment = true;
                break;
              }
          }

        // if we did not increment the iterator
        if(!increment){
            //either we have reached the end: eg we are on C of the last residue, and N was not found
            if((*this->m_P)[m_current]->residue_sequence_number() == this->m_P->m_last_residue->residue_sequence_number())
              this->m_current = this->m_end;
            //either we have reached a break in the chain, we must find the nearest particle with a model
            else{
                Particle_rep p = this->m_current + 1;
                while(p < this->m_P->get_covalent_structure().get_number_of_particles() &&
                      !(this->m_P->get_covalent_structure().has_model(p) && next_atom_name.compare((*this->m_P)[p]->atom_name()) == 0))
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

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    class T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::Bond_iterator
    {
    public:

      typedef std::ptrdiff_t            difference_type; //almost always ptrdif_t
      typedef Bond                      value_type; //almost always T
      typedef Bond                      reference; //almost always T& or const T&
      typedef Bond*                     pointer; //almost always T* or const T*
      typedef std::forward_iterator_tag iterator_category;  //usually std::forward_iterator_tag or similar

      typedef typename Molecular_covalent_structure::Bonds_iterator Base_iterator;

    private:

      // friend class T_Linear_polymer_representation;

      Self* m_P; // the chain giving the context

      Base_iterator m_current;

      Base_iterator m_end;

    public:

      Bond_iterator(Self* P, Base_iterator current, Base_iterator end)
        : m_P(P),
          m_current(current),
          m_end(end)
      {}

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


    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    class T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::Bond_const_iterator
    {
    public:

      typedef std::ptrdiff_t            difference_type; //almost always ptrdif_t
      typedef Bond                      value_type; //almost always T
      typedef Bond                      reference; //almost always T& or const T&
      typedef Bond*                     pointer; //almost always T* or const T*
      typedef std::forward_iterator_tag iterator_category;  //usually std::forward_iterator_tag or similar

      typedef typename Molecular_covalent_structure::Bonds_iterator Base_iterator;

    private:

      // friend class T_Linear_polymer_representation;

      const Self* m_P; // the chain giving the context

      Base_iterator m_current;

      Base_iterator m_end;

    public:

      Bond_const_iterator(const Self* P, Base_iterator current, Base_iterator end)
        : m_P(P),
          m_current(current),
          m_end(end)
      {}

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
	return *this;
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


    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    class T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::Bond_angle_iterator
    {
    public:

      typedef std::ptrdiff_t            difference_type; //almost always ptrdif_t
      typedef Bond_angle                value_type; //almost always T
      typedef Bond_angle                reference; //almost always T& or const T&
      typedef Bond_angle*               pointer; //almost always T* or const T*
      typedef std::forward_iterator_tag iterator_category;  //usually std::forward_iterator_tag or similar

      typedef typename Molecular_covalent_structure::Bond_angles_iterator Base_iterator;


    private:

      // friend class T_Linear_polymer_representation;

      Self* m_P; // the chain giving the context

      Base_iterator m_current;

      Base_iterator m_end;

    public:

      Bond_angle_iterator(Self* P, Base_iterator current, Base_iterator end)
        : m_P(P),
          m_current(current),
          m_end(end)
      {}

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


    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    class T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::Bond_angle_const_iterator
    {
    public:

      typedef std::ptrdiff_t            difference_type; //almost always ptrdif_t
      typedef Bond_angle                value_type; //almost always T
      typedef Bond_angle                reference; //almost always T& or const T&
      typedef Bond_angle*               pointer; //almost always T* or const T*
      typedef std::forward_iterator_tag iterator_category;  //usually std::forward_iterator_tag or similar

      typedef typename Molecular_covalent_structure::Bond_angles_iterator Base_iterator;


    private:

      // friend class T_Linear_polymer_representation;

      const Self* m_P; // the chain giving the context

      Base_iterator m_current;

      Base_iterator m_end;

    public:

      Bond_angle_const_iterator(const Self* P, Base_iterator current, Base_iterator end)
        : m_P(P),
          m_current(current),
          m_end(end)
      {}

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

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    class T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::Dihedral_angle_iterator
    {
    public:

      typedef std::ptrdiff_t             difference_type; //almost always ptrdif_t
      typedef Dihedral_angle             value_type; //almost always T
      typedef Dihedral_angle             reference; //almost always T& or const T&
      typedef Dihedral_angle*            pointer; //almost always T* or const T*
      typedef std::forward_iterator_tag iterator_category;  //usually std::forward_iterator_tag or similar

      typedef typename Molecular_covalent_structure::Dihedral_angles_iterator Base_iterator;

    private:

      // friend class T_Linear_polymer_representation;

      Self* m_P; // the chain giving the context

      Base_iterator m_current;

      Base_iterator m_end;

    public:

      Dihedral_angle_iterator(Self* P, Base_iterator current, Base_iterator end)
        : m_P(P),
          m_current(current),
          m_end(end)
      {}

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


    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    class T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::Dihedral_angle_const_iterator
    {
    public:

      typedef std::ptrdiff_t            difference_type; //almost always ptrdif_t
      typedef Dihedral_angle             value_type; //almost always T
      typedef Dihedral_angle             reference; //almost always T& or const T&
      typedef Dihedral_angle*            pointer; //almost always T* or const T*
      typedef std::forward_iterator_tag iterator_category;  //usually std::forward_iterator_tag or similar

      typedef typename Molecular_covalent_structure::Dihedral_angles_iterator Base_iterator;

    private:

      // friend class T_Linear_polymer_representation;

      const Self* m_P; // the chain giving the context

      Base_iterator m_current;

      Base_iterator m_end;

    public:

      Dihedral_angle_const_iterator(const Self* P, Base_iterator current, Base_iterator end)
        : m_P(P),
          m_current(current),
          m_end(end)
      {}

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


 /**
\sbl_add_package_main_class{Linear_polymer_representation, Ordered_chain_iterator,
Iterative enumeration of torsion angles by finding consecutive four-tuples along the side chain,
    \tparam ParticleTraits Traits class providing the particle type\, see package \sbl_ref_package{ParticleTraits}
    \tparam MolecularCovalentStructure Graph representation of a covalent structure.
	\tparam ConformationType Representation of a conformation as a point in dimension D\, where D is three times the number of particles in the conformation.
    \tparam DAMT stand for the Dihedral_angles_map_type
}
*/
    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    class T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::Ordered_chain_iterator
    {
    private:

      Self* m_P; // the chain giving the context
      const std::vector<std::string>* m_atoms_list;
      const Atom* m_starting_atom;

      unsigned m_current_angle_index; // 0..num_angles
      unsigned m_end_angle_index;
      // Iterator end is defined as

      boost::tuple<const Atom*, const Atom*, const Atom*, const Atom*>  m_current_angle;


    protected:
      Ordered_chain_iterator(Self* P, const std::vector<std::string>* atoms_list, const Atom* starting_atom, int angle_index)
        : m_P(P),
          m_atoms_list(atoms_list),
          m_starting_atom(starting_atom),
          m_current_angle_index(angle_index)
      {
        unsigned num_atoms = m_atoms_list->size();

        this->m_end_angle_index = std::max(atoms_list->size() - 3, (size_t) 0);

        if (!starting_atom || num_atoms < 4){ // not enough to construct the first dihedral angle
          this->m_current_angle_index = this->m_end_angle_index; // set to iterator end
          return;
        }

        auto atom2 = P->get_incident_atom((*atoms_list)[1], starting_atom);
        auto atom3 = P->get_incident_atom((*atoms_list)[2], atom2.second);
        auto atom4 = P->get_incident_atom((*atoms_list)[3], atom3.second);

        if (!atom2.first || !atom3.first || !atom4.first){ //One of the atoms is not in the MCS graph
          this->m_current_angle_index = this->m_end_angle_index; // set to iterator end
          return;
        }


        this->m_current_angle = boost::tuple<const Atom*, const Atom*, const Atom*, const Atom*>(starting_atom, atom2.second, atom3.second, atom4.second);
      }

    public:
      static Ordered_chain_iterator make_begin(Self* P, const std::vector<std::string>* atoms_list, const Atom* starting_atom){
        return Ordered_chain_iterator(P, atoms_list, starting_atom, 0);
      }

      static Ordered_chain_iterator make_end(Self* P, const std::vector<std::string>* atoms_list, const Atom* starting_atom){
        return Ordered_chain_iterator(P, atoms_list, starting_atom, atoms_list->size() - 3);
      }

      Ordered_chain_iterator(const Ordered_chain_iterator& it)
        : m_P(it.m_P),
          m_atoms_list(it.m_atoms_list),
          m_starting_atom(it.m_starting_atom),
          m_current_angle_index(it.m_current_angle_index),
          m_end_angle_index(it.m_end_angle_index),
          m_current_angle(it.m_current_angle)
      {}

      Ordered_chain_iterator& operator=(const Ordered_chain_iterator& it)
      {
        this->m_P = it.m_P;
        this->m_atoms_list = it.m_atoms_list;
        this->m_starting_atom = it.m_starting_atom;
        this->m_current_angle_index = it.m_current_angle_index;
        this->m_end_angle_index = it.m_end_angle_index;
        this->m_current_angle = it.m_current_angle;
        return *this;
      }

      // same chain + same resid + same dihedral angle
      bool operator==(const Ordered_chain_iterator& it) const{
        return ((this->m_P == it.m_P) && (this->m_starting_atom == it.m_starting_atom) && (this->m_current_angle_index == it.m_current_angle_index));
      }

      bool operator!=(const Ordered_chain_iterator& it) const {return !(*this == it);}

      Ordered_chain_iterator& operator++(){

        if(this->m_current_angle_index == this->m_end_angle_index)
          return *this;

        this->m_current_angle_index++;

        if(this->m_current_angle_index == this->m_end_angle_index)
          return *this;

	      // next atoms name + find in in the graph
        std::string next_atom_name = (*m_atoms_list)[this->m_current_angle_index + 3];
        auto next_atom = this->m_P->get_incident_atom(next_atom_name, boost::get<3>(this->m_current_angle));

        if (!next_atom.first){ // next atom is not in the MCS graph
          this->m_current_angle_index = this->m_end_angle_index; // set to iterator end
          return *this;
        }

      	// permutation in the 4-tuple
        const Atom* left_center_atom = boost::get<1>(this->m_current_angle);
        const Atom* right_center_atom  = boost::get<2>(this->m_current_angle);
        const Atom* right_atom = boost::get<3>(this->m_current_angle);

      	this->m_current_angle = boost::tuple<const Atom*, const Atom*, const Atom*, const Atom*>(left_center_atom, right_center_atom, right_atom, next_atom.second);
        return *this;
      }

      friend Ordered_chain_iterator& operator++(Ordered_chain_iterator& it, int){
        return ++it;
      }

      Dihedral_angle operator*() const{

        if(this->m_current_angle_index == this->m_end_angle_index){
          throw std::runtime_error("Cannot dereference ordered chain iterator end");
        }

	      // build a dihedal angle from the atoms
        const Atom& left_atom = *boost::get<0>(this->m_current_angle);
        const Atom& left_center_atom = *boost::get<1>(this->m_current_angle);
        const Atom& right_center_atom = *boost::get<2>(this->m_current_angle);
        const Atom& right_atom = *boost::get<3>(this->m_current_angle);

        //The dihedral angle is always left atom - center left atom - center right - right atom
        return Dihedral_angle(left_atom, left_center_atom, right_center_atom, right_atom, this->m_P);
      }
    };//end class Ordered_chain_iterator



    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    class T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::Ordered_chain_const_iterator
    {
    private:

      const Self* m_P; // the chain giving the context
      const std::vector<std::string>* m_atoms_list;
      const Atom* m_starting_atom;

      unsigned m_current_angle_index; // 0..num_angles
      unsigned m_end_angle_index;

      boost::tuple<const Atom*, const Atom*, const Atom*, const Atom*>  m_current_angle;


    protected:
      Ordered_chain_const_iterator(const Self* P, const std::vector<std::string>* atoms_list, const Atom* starting_atom, int angle_index)
        : m_P(P),
          m_atoms_list(atoms_list),
          m_starting_atom(starting_atom),
          m_current_angle_index(angle_index)
      {
        unsigned num_atoms = m_atoms_list->size();

        this->m_end_angle_index = std::max(atoms_list->size() - 3, (size_t) 0);

        if (!starting_atom || num_atoms < 4){ // not enough to construct the first dihedral angle
          this->m_end_angle_index = 0;
          return;
        }

        auto atom2 = P->get_incident_atom((*atoms_list)[1], starting_atom);
        auto atom3 = P->get_incident_atom((*atoms_list)[2], atom2.second);
        auto atom4 = P->get_incident_atom((*atoms_list)[3], atom3.second);

        if (!atom2.first || !atom3.first || !atom4.first){ //One of the atoms is not in the MCS graph
          this->m_current_angle_index = this->m_end_angle_index; // set to iterator end
          return;
        }

        this->m_current_angle = boost::tuple<const Atom*, const Atom*, const Atom*, const Atom*>(starting_atom, atom2.second, atom3.second, atom4.second);
      }

    public:
      static Ordered_chain_const_iterator make_begin(const Self* P, const std::vector<std::string>* atoms_list, const Atom* starting_atom){
        return Ordered_chain_const_iterator(P, atoms_list, starting_atom, 0);
      }

      static Ordered_chain_const_iterator make_end(const Self* P, const std::vector<std::string>* atoms_list, const Atom* starting_atom){
        return Ordered_chain_const_iterator(P, atoms_list, starting_atom, atoms_list->size() - 3);
      }

      Ordered_chain_const_iterator(const Ordered_chain_const_iterator& it)
        : m_P(it.m_P),
          m_atoms_list(it.m_atoms_list),
          m_starting_atom(it.m_starting_atom),
          m_current_angle_index(it.m_current_angle_index),
          m_end_angle_index(it.m_end_angle_index),
          m_current_angle(it.m_current_angle)
      {}

      Ordered_chain_const_iterator& operator=(const Ordered_chain_const_iterator& it)
      {
        this->m_P = it.m_P;
        this->m_atoms_list = it.m_atoms_list;
        this->m_starting_atom = it.m_starting_atom;
        this->m_current_angle_index = it.m_current_angle_index;
        this->m_end_angle_index = it.m_end_angle_index;
        this->m_current_angle = it.m_current_angle;
        return *this;
      }

      // same chain + same resid + same dihedral angle
      bool operator==(const Ordered_chain_const_iterator& it) const{
        return ((this->m_P == it.m_P) && (this->m_starting_atom == it.m_starting_atom) && (this->m_current_angle_index == it.m_current_angle_index));
      }

      bool operator!=(const Ordered_chain_const_iterator& it) const {return !(*this == it);}

      Ordered_chain_const_iterator& operator++(){

        if(this->m_current_angle_index == this->m_end_angle_index)
          return *this;

        this->m_current_angle_index++;

        if(this->m_current_angle_index == this->m_end_angle_index)
          return *this;

	      // next atoms name + find in in the graph
        std::string next_atom_name = (*m_atoms_list)[this->m_current_angle_index + 3];
        const Atom* next_atom = this->m_P->get_incident_atom(next_atom_name, boost::get<3>(this->m_current_angle)).second;

      	// permutation in the 4-tuple
        const Atom* left_center_atom = boost::get<1>(this->m_current_angle);
        const Atom* right_center_atom  = boost::get<2>(this->m_current_angle);
        const Atom* right_atom = boost::get<3>(this->m_current_angle);

      	this->m_current_angle = boost::tuple<const Atom*, const Atom*, const Atom*, const Atom*>(left_center_atom, right_center_atom, right_atom, next_atom);
        return *this;
      }

      friend Ordered_chain_const_iterator& operator++(Ordered_chain_const_iterator& it, int){
        return ++it;
      }

      Dihedral_angle operator*() const{
        assert(this->m_current_angle_index != this->m_end_angle_index);

	      // build a dihedal angle from the atoms
        const Atom& left_atom = *boost::get<0>(this->m_current_angle);
        const Atom& left_center_atom = *boost::get<1>(this->m_current_angle);
        const Atom& right_center_atom = *boost::get<2>(this->m_current_angle);
        const Atom& right_atom = *boost::get<3>(this->m_current_angle);

        //The dihedral angle is always left atom - center left atom - center right - right atom
        return Dihedral_angle(left_atom, left_center_atom, right_center_atom, right_atom, this->m_P);
      }
    };//end class Ordered_chain_const_iterator




    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    std::pair<bool, typename T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::FT>
    T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    get_backbone_torsion_angle(int offset_starting_atom, const Residue& res) const
    {
      std::pair<bool, FT> fail_value(false, std::numeric_limits<FT>::lowest());

      // Check if offset is in valid range
      if (offset_starting_atom < -2 || offset_starting_atom > ((int)this->m_backbone_trace_size) - 2)
        return fail_value;

      const Atom* dihedral_atoms[4];

      for (int idx = 0; idx < 4; idx++){
        int current_offset = idx + offset_starting_atom;

        std::string atom_name = this->m_backbone_trace[(current_offset + this->m_backbone_trace_size) % this->m_backbone_trace_size];

        const Residue* atom_residue;
        if (current_offset < 0){
          // Required atom is in the previous residue
          if (!this->m_chain.has_residue(res.residue_sequence_number() - 1))
            return fail_value;

          atom_residue = &this->m_chain.get_residue(res.residue_sequence_number() - 1);
        }
        else if (current_offset >= (int) this->m_backbone_trace_size){
          // Required atom is in the next residue
          if (!this->m_chain.has_residue(res.residue_sequence_number() + 1))
            return fail_value;

          atom_residue = &this->m_chain.get_residue(res.residue_sequence_number() + 1);
        }
        else{
          // Required atom is in the current residue
          atom_residue = &res;
        }

        auto atom = get_atom(atom_name, *atom_residue);
        dihedral_atoms[idx] = atom.second;



        // chr Add check that all atoms are present
        if (!dihedral_atoms[idx])
          return fail_value;
      }


      Internal_coordinates ic;
      Particle_rep atom1, atom2, atom3, atom4;

      atom1 = this->m_atomId_to_particleRep.at(dihedral_atoms[0]->atom_serial_number());
      atom2 = this->m_atomId_to_particleRep.at(dihedral_atoms[1]->atom_serial_number());
      atom3 = this->m_atomId_to_particleRep.at(dihedral_atoms[2]->atom_serial_number());
      atom4 = this->m_atomId_to_particleRep.at(dihedral_atoms[3]->atom_serial_number());


      //get the interal bond reps
      std::pair<bool, Bond_rep> bond1 = this->m_covalent_structure.get_bond_rep(atom1, atom2);
      std::pair<bool, Bond_rep> bond2 = this->m_covalent_structure.get_bond_rep(atom2, atom3);
      std::pair<bool, Bond_rep> bond3 = this->m_covalent_structure.get_bond_rep(atom3, atom4);
      assert(bond1.first && bond2.first && bond3.first);

      //get the internal bond angle rep
      std::pair<bool, Torsion_angle_rep> dihedral_angle = this->m_covalent_structure.get_torsion_angle_rep(bond1.second, bond2.second, bond3.second);

      //return the valence angle
      return std::pair<bool, FT>(true, ic.get_dihedral_angle(this->m_conformation, this->m_covalent_structure, dihedral_angle.second));

    }



   template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    T_Linear_polymer_representation()
    {}

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    T_Linear_polymer_representation(Chain& c, Molecular_covalent_structure& s, const Conformation_type& mc)
      : m_chain(c),
        m_covalent_structure(s),
        m_conformation(mc) // m_conformation = mc
    {
      this->build_model_to_covalent_structure_mapping();
      //TODO: find does more than finding, it sets some members
      this->find_first_and_last_residues();

      this->m_chain_id = c.chain_identifier();
      std::vector<Particle_rep> ccs;
      // Retrieve one particle per connected component of the covalent structure graph
      this->m_covalent_structure.get_molecules(std::back_inserter(ccs));

      // Create a sub graph for each connected component of the chain
      for(std::size_t i = 0; i < ccs.size(); i++) {
        this->m_components.push_back(Molecular_covalent_structure());
        // Creates a subgraph (inner call to get_sub_structure)
        this->m_covalent_structure.get_molecule(ccs[i], this->m_components[i]);
        this->m_components_resids.push_back(std::make_pair(std::make_pair(-1, ' '), std::make_pair(-1, ' ')));
        for(typename Molecular_covalent_structure::Particles_iterator it = this->m_components[i].particles_begin(); it != this->m_components[i].particles_end(); it++) {
          if(this->m_components_resids[i].first.first < 0 || Particle_info_traits::residue_sequence_number(this->m_components[i].get_graph()[*it]) < this->m_components_resids[i].first.first) {
            this->m_components_resids[i].first = std::make_pair(Particle_info_traits::residue_sequence_number(this->m_components[i].get_graph()[*it]), Particle_info_traits::insertion_code(this->m_components[i].get_graph()[*it]));
          }
          if(this->m_components_resids[i].second.first < 0 || Particle_info_traits::residue_sequence_number(this->m_components[i].get_graph()[*it]) >= this->m_components_resids[i].second.first) {
            this->m_components_resids[i].second = std::make_pair(Particle_info_traits::residue_sequence_number(this->m_components[i].get_graph()[*it]), Particle_info_traits::insertion_code(this->m_components[i].get_graph()[*it]));
          }
        }
      }
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    void
    T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    build_model_to_covalent_structure_mapping()
    {
      // Iterates on the molecular covalent structure particles
      // Since the embedding of the particles is properly propagated in the get_sub_structure method of the Molecular_covalent_structure, it's possible to rely on it
      for(Particles_iterator it = m_covalent_structure.particles_begin(true); it != m_covalent_structure.particles_end(true); ++it) {
        auto* atom = this->m_covalent_structure.get_graph()[*it].atom;
        this->m_atomId_to_particleRep[atom->atom_serial_number()] = *it;
      }
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    void
    T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    find_first_and_last_residues()
    {
      Residues_const_iterator r_it = this->m_chain.residues_begin();
      const Residue* r_begin = &*r_it;
      const Residue* r_end = &*r_it;
      r_it++;

      //We cannot guarantee that the model will iterate on residues in the correct order.
      //We therefore have to do this to insure we keep the beginning and ending of the chain.
      for(; r_it != this->m_chain.residues_end(); r_it++)
        {
          if(r_it->residue_sequence_number() < r_begin->residue_sequence_number())
            r_begin = &*r_it;

          if(r_it->residue_sequence_number() > r_end->residue_sequence_number())
            r_end = &*r_it;
        }
      this->m_first_residue = r_begin;
      this->m_last_residue = r_end;
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    typename T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    Residues_iterator
    T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    residues_begin()
    {
      return this->m_chain.residues_begin();
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    typename T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    Residues_iterator
    T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    residues_end()
    {
      return this->m_chain.residues_end();
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    typename T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    Residues_const_iterator
    T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    residues_begin()const
    {
      return this->m_chain.residues_begin();
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    typename T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    Residues_const_iterator
    T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    residues_end()const
    {
      return this->m_chain.residues_end();
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    typename T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    Residue_atoms_iterator
    T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    atoms_begin(Residue& res)
    {
      return Residue_atoms_iterator(this, res);
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    typename T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    Residue_atoms_iterator
    T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    atoms_end(Residue& res)
    {
      return Residue_atoms_iterator(this, res.atoms_end(), res.atoms_end());
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    typename T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    Residue_atoms_const_iterator
    T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    atoms_begin(const Residue& res) const
    {
      return Residue_atoms_const_iterator(this, res);
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    typename T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    Residue_atoms_const_iterator
    T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    atoms_end(const Residue& res) const
    {
      return Residue_atoms_const_iterator(this, res.atoms_end(), res.atoms_end());
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    typename T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    Atoms_iterator
    T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    atoms_begin()
    {
      return this->m_chain.atoms_begin();
      //return Atoms_iterator(this);
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    typename T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    Atoms_iterator
    T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    atoms_end()
    {
      return this->m_chain.atoms_end();
      //return Atoms_iterator(this, this->particles_end(), this->particles_end());
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    typename T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    Atoms_const_iterator
    T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    atoms_begin() const
    {
      return this->m_chain.atoms_begin();
      //return Atoms_iterator(this);
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    typename T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    Atoms_const_iterator
    T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    atoms_end() const
    {
      return this->m_chain.atoms_end();
      //return Atoms_iterator(this, this->particles_end(), this->particles_end());
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    typename T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    Particles_iterator
    T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    particles_begin() const
    {
      return this->m_covalent_structure.particles_begin();
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    typename T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    Particles_iterator
    T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    particles_end() const
    {
      return this->m_covalent_structure.particles_end();
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    typename T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    Incident_atoms_iterator
    T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    incident_atoms_begin(const Particle_rep& p)
    {
      return Incident_atoms_iterator(this, p);
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    typename T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    Incident_atoms_iterator
    T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    incident_atoms_end(const Particle_rep& p)
    {
      return Incident_atoms_iterator::make_end(this, p);
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    typename T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    Incident_atoms_const_iterator
    T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    incident_atoms_begin(const Particle_rep& p) const
    {
      return Incident_atoms_const_iterator(this, p);
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    typename T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    Incident_atoms_const_iterator
    T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    incident_atoms_end(const Particle_rep& p) const
    {
      return Incident_atoms_const_iterator::make_end(this, p);
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    typename T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    Incident_atoms_iterator
    T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    incident_atoms_begin(const Atom& a)
    {
      return Incident_atoms_iterator(this, this->m_atomId_to_particleRep.at(a.atom_serial_number()));
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    typename T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    Incident_atoms_iterator
    T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    incident_atoms_end(const Atom& a)
    {
      return Incident_atoms_iterator::make_end(this, this->m_atomId_to_particleRep.at(a.atom_serial_number()));
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    typename T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    Incident_atoms_const_iterator
    T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    incident_atoms_begin(const Atom& a) const
    {
      return Incident_atoms_const_iterator(this, this->m_atomId_to_particleRep.at(a.atom_serial_number()));
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    typename T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    Incident_atoms_const_iterator
    T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    incident_atoms_end(const Atom& a) const
    {
      return Incident_atoms_const_iterator::make_end(this, this->m_atomId_to_particleRep.at(a.atom_serial_number()));
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    typename T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    Backbone_iterator
    T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    backbone_begin(int cc)
    {
      return Backbone_iterator::make_begin(this, cc);
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    typename T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    Backbone_iterator
    T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    backbone_end(int cc)
    {
      return Backbone_iterator::make_end(this, cc);
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    typename T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    Backbone_const_iterator
    T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    backbone_begin(int cc) const
    {
      return Backbone_const_iterator::make_begin(this, cc);
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    typename T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    Backbone_const_iterator
    T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    backbone_end(int cc) const
    {
      return Backbone_const_iterator::make_end(this, cc);
    };


    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    typename T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    Heavy_iterator
    T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    heavy_begin()
    {
      return Heavy_iterator(Is_Heavy(), this->atoms_begin(), this->atoms_end());
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    typename T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    Heavy_iterator
    T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    heavy_end()
    {
      return Heavy_iterator(Is_Heavy(), this->atoms_end(), this->atoms_end());
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    typename T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    Heavy_const_iterator
    T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    heavy_begin() const
    {
      return Heavy_const_iterator(Is_Heavy(), this->atoms_begin(), this->atoms_end());
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    typename T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    Heavy_const_iterator
    T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    heavy_end() const
    {
      return Heavy_const_iterator(Is_Heavy(), this->atoms_end(), this->atoms_end());
    };


    // Chosen_angle_iterators
    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    typename T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType,DAMT>::Chosen_angle_iterator
    T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    chosen_angles_begin(class Is_Chosen_angle is_angle_predicate)
    {
      return Chosen_angle_iterator(is_angle_predicate, this->dihedral_angles_begin(), this->dihedral_angles_end());
    }


    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    typename T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::Chosen_angle_iterator
    T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    chosen_angles_end(class Is_Chosen_angle is_angle_predicate)
    {
      return Chosen_angle_iterator(is_angle_predicate, this->dihedral_angles_end(), this->dihedral_angles_end());
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    typename T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::Chosen_angle_const_iterator
    T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    chosen_angles_begin(class Is_Chosen_angle is_angle_predicate) const
    {
      return Chosen_angle_const_iterator(is_angle_predicate, this->dihedral_angles_begin(), this->dihedral_angles_end());
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    typename T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::Chosen_angle_const_iterator
    T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    chosen_angles_end(class Is_Chosen_angle is_angle_predicate) const
    {
      return Chosen_angle_const_iterator(is_angle_predicate, this->dihedral_angles_end(), this->dihedral_angles_end());
    }


    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    typename T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    Bond_iterator
    T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    bonds_begin()
    {
      return Bond_iterator(this, this->m_covalent_structure.bonds_begin(), this->m_covalent_structure.bonds_end());
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    typename T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    Bond_iterator
    T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    bonds_end()
    {
      return Bond_iterator(this, this->m_covalent_structure.bonds_end(), this->m_covalent_structure.bonds_end());
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    typename T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    Bond_const_iterator
    T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    bonds_begin() const
    {
      return Bond_const_iterator(this, this->m_covalent_structure.bonds_begin(), this->m_covalent_structure.bonds_end());
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    typename T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    Bond_const_iterator
    T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    bonds_end() const
    {
      return Bond_const_iterator(this, this->m_covalent_structure.bonds_end(), this->m_covalent_structure.bonds_end());
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    typename T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    Bond_angle_iterator
    T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    bond_angles_begin()
    {
      return Bond_angle_iterator(this, this->m_covalent_structure.bond_angles_begin(), this->m_covalent_structure.bond_angles_end());
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    typename T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    Bond_angle_iterator
    T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    bond_angles_end()
    {
      return Bond_angle_iterator(this, this->m_covalent_structure.bond_angles_end(), this->m_covalent_structure.bond_angles_end());
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    typename T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    Bond_angle_const_iterator
    T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    bond_angles_begin() const
    {
      return Bond_angle_const_iterator(this, this->m_covalent_structure.bond_angles_begin(), this->m_covalent_structure.bond_angles_end());
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    typename T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    Bond_angle_const_iterator
    T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    bond_angles_end() const
    {
      return Bond_angle_const_iterator(this, this->m_covalent_structure.bond_angles_end(), this->m_covalent_structure.bond_angles_end());
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    typename T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    Dihedral_angle_iterator
    T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    dihedral_angles_begin()
    {
      return Dihedral_angle_iterator(this, this->m_covalent_structure.dihedral_angles_begin(), this->m_covalent_structure.dihedral_angles_end());
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    typename T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    Dihedral_angle_iterator
    T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    dihedral_angles_end()
    {
      return Dihedral_angle_iterator(this, this->m_covalent_structure.dihedral_angles_end(), this->m_covalent_structure.dihedral_angles_end());
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    typename T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    Dihedral_angle_const_iterator
    T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    dihedral_angles_begin() const
    {
      return Dihedral_angle_const_iterator(this, this->m_covalent_structure.dihedral_angles_begin(), this->m_covalent_structure.dihedral_angles_end());
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    typename T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    Dihedral_angle_const_iterator
    T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    dihedral_angles_end() const
    {
      return Dihedral_angle_const_iterator(this, this->m_covalent_structure.dihedral_angles_end(), this->m_covalent_structure.dihedral_angles_end());
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    const typename T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    Atom*
    T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    operator[](const Particle_rep& p) const
    {
      return this->m_covalent_structure.get_graph()[p].atom;
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    char
    T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    get_chain_id()const
    {
      return this->m_chain_id;
    }

	// chr adds
    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    void
    T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    set_chain_type()
    {
      this->m_chain_type = "Linear polymer";
    }

	// chr adds
    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    std::string
    T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    get_chain_type()
    {
      return this->m_chain_type;
    }

	// chr adds
    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    int
    T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    get_res_backbone_size()const
    {
      return this->m_backbone_trace.size();
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    typename T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    FT
    T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    get_x(const Atom& a)const
    {
      if(this->m_atomId_to_particleRep.find(a.atom_serial_number()) == this->m_atomId_to_particleRep.end()) {
        std::cerr << "Warning : atom not found in covalent structure. Possible causes are : (i) the atom has not been properly loaded, (ii) the atom is not embedded, or (iii) the residue is missing." << std::endl;
      }
      assert(this->m_atomId_to_particleRep.find(a.atom_serial_number()) != this->m_atomId_to_particleRep.end());
      Particle_rep p = this->m_atomId_to_particleRep.at(a.atom_serial_number());
      return this->m_covalent_structure.get_x(this->m_conformation, p);
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    typename T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    FT
    T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    get_y(const Atom& a)const
    {
      if(this->m_atomId_to_particleRep.find(a.atom_serial_number()) == this->m_atomId_to_particleRep.end())
	std::cerr << "Warning : atom not found in covalent structure. Possible causes are : (i) the atom has not been properly loaded, (ii) the atom is not embedded, or (iii) the residue is missing." << std::endl;
      assert(this->m_atomId_to_particleRep.find(a.atom_serial_number()) != this->m_atomId_to_particleRep.end());
      Particle_rep p = this->m_atomId_to_particleRep.at(a.atom_serial_number());
      return this->m_covalent_structure.get_y(this->m_conformation, p);
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    typename T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    FT
    T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    get_z(const Atom& a)const
    {
      if(this->m_atomId_to_particleRep.find(a.atom_serial_number()) == this->m_atomId_to_particleRep.end())
	std::cerr << "Warning : atom not found in covalent structure. Possible causes are : (i) the atom has not been properly loaded, (ii) the atom is not embedded, or (iii) the residue is missing." << std::endl;
      assert(this->m_atomId_to_particleRep.find(a.atom_serial_number()) != this->m_atomId_to_particleRep.end());
      Particle_rep p = this->m_atomId_to_particleRep.at(a.atom_serial_number());
      return this->m_covalent_structure.get_z(this->m_conformation, p);
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    typename T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    FT&
    T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    get_x(const Atom& a)
    {
      if(this->m_atomId_to_particleRep.find(a.atom_serial_number()) == this->m_atomId_to_particleRep.end())
	std::cerr << "Warning : atom not found in covalent structure. Possible causes are : (i) the atom has not been properly loaded, (ii) the atom is not embedded, or (iii) the residue is missing." << std::endl;
      assert(this->m_atomId_to_particleRep.find(a.atom_serial_number()) != this->m_atomId_to_particleRep.end());
      Particle_rep p = this->m_atomId_to_particleRep.at(a.atom_serial_number());
      return this->m_covalent_structure.get_x(this->m_conformation, p);
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    typename T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    FT&
    T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    get_y(const Atom& a)
    {
      if(this->m_atomId_to_particleRep.find(a.atom_serial_number()) == this->m_atomId_to_particleRep.end())
	std::cerr << "Warning : atom not found in covalent structure. Possible causes are : (i) the atom has not been properly loaded, (ii) the atom is not embedded, or (iii) the residue is missing." << std::endl;
      assert(this->m_atomId_to_particleRep.find(a.atom_serial_number()) != this->m_atomId_to_particleRep.end());
      Particle_rep p = this->m_atomId_to_particleRep.at(a.atom_serial_number());
      return this->m_covalent_structure.get_y(this->m_conformation, p);
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    typename T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    FT&
    T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    get_z(const Atom& a)
    {
      if(this->m_atomId_to_particleRep.find(a.atom_serial_number()) == this->m_atomId_to_particleRep.end())
	std::cerr << "Warning : atom not found in covalent structure. Possible causes are : (i) the atom has not been properly loaded, (ii) the atom is not embedded, or (iii) the residue is missing." << std::endl;
      Particle_rep p = this->m_atomId_to_particleRep.at(a.atom_serial_number());
      return this->m_covalent_structure.get_z(this->m_conformation, p);
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    typename T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    Point_3
    T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    get_coordinates(const Atom& a)const
    {
      return Point_3(this->get_x(a), this->get_y(a), this->get_z(a));
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    std::pair<bool, const typename T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::Atom*>
    T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    get_atom(const std::string& atom_name, const Residue& res) const
    {
      for(Residue_atoms_const_iterator it = this->atoms_begin(res); it != this->atoms_end(res); it++)
        if((*it).atom_name().compare(atom_name) == 0)
          return std::pair<bool, const Atom*>(true, &(*it));
      return std::pair<bool, const Atom*>(false, nullptr);
    }

    // Attention : this function does not handle the case of 2 incident atoms with the same name
    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    std::pair<bool, const typename T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::Atom*>
    T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    get_incident_atom(const std::string& incident_atom_name, const Atom* atom) const
    {
      if (!atom)
        return std::pair<bool, const Atom*>(false, nullptr);

      for(Incident_atoms_const_iterator it = this->incident_atoms_begin(*atom); it != this->incident_atoms_end(*atom); it++)
        if((*it).atom_name().compare(incident_atom_name) == 0)
          return std::pair<bool, const Atom*>(true, &(*it));
      return std::pair<bool, const Atom*>(false, nullptr);
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    typename T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    Point_3
    T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    compute_heavy_atoms_center_of_mass(int cc)const
    {
      const Molecular_covalent_structure* S = &this->m_covalent_structure;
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

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    unsigned
    T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    get_number_of_embedded_particles(int cc)const
    {
      int n = this->m_components.size();
      if(cc < 0 || cc >= n)
	return this->m_covalent_structure.get_number_of_embedded_particles();
      else
	return this->m_components[cc].get_number_of_embedded_particles();
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    bool
    T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    is_fully_embedded(int cc)const
    {
      int n = this->m_components.size();
      if(cc < 0 || cc >= n)
	return this->m_covalent_structure.is_fully_embedded();
      else
	return this->m_components[cc].is_fully_embedded();
    }


    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    unsigned
    T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    get_number_of_particles(int cc)const
    {
      int n = this->m_components.size();
      if(cc < 0 || cc >= n) {
        return this->m_covalent_structure.get_number_of_particles();
      } else {
        return this->m_components[cc].get_number_of_particles();
      }
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    unsigned
    T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    get_number_of_components()const
    {
      return this->m_components.size();
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    const typename T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::Residue&
    T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    get_first_residue(int cc)const
    {
      int n = this->m_components.size();
      if(cc >= 0 && cc < n)
	{
	  return this->m_chain.get_residue(this->m_components_resids[cc].first.first, this->m_components_resids[cc].first.second);
	}
      else
	return *this->m_first_residue;
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    const typename T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::Residue&
    T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    get_last_residue(int cc)const
    {
      int n = this->m_components.size();
      if(cc >= 0 && cc < n)
	{
	  return this->m_chain.get_residue(this->m_components_resids[cc].second.first, this->m_components_resids[cc].second.second);
	}
      else
	return *this->m_last_residue;
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    unsigned
    T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    get_number_of_embedded_bonds(int cc)const
    {
      int n = this->m_components.size();
      if(cc < 0 || cc >= n)
	return this->m_covalent_structure.get_number_of_embedded_bonds();
      else
	return this->m_components[cc].get_number_of_embedded_bonds();
    }


    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    unsigned
    T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    get_number_of_bonds(int cc)const
    {
      int n = this->m_components.size();
      if(cc < 0 || cc >= n)
	return this->m_covalent_structure.get_number_of_bonds();
      else
	return this->m_components[cc].get_number_of_bonds();
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    typename T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    Bond_pair
    T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    get_particles(const Bond_rep& b) const
    {
      return this->m_covalent_structure.get_particles(b);
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    typename T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    Particle_rep
    T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    get_particle_rep(const Atom& a)const
    {
      return this->m_atomId_to_particleRep.at(a.atom_serial_number());
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    const typename T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    Molecular_covalent_structure&
    T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    get_covalent_structure()const
    {
      return this->m_covalent_structure;
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    const typename T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    Conformation_type&
    T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    get_conformation()const
    {
      return this->m_conformation;
    };


    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    void
    T_Linear_polymer_representation<ParticleTraits, MolecularCovalentStructure, ConformationType, DAMT>::
    set_conformation(Conformation_type& C)
    {
      this->m_conformation = C;
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType, class DAMT>
    DAMT T_Linear_polymer_representation<ParticleTraits,MolecularCovalentStructure,ConformationType,DAMT>::s_da_map = {};

  }//end namespace CSB

}//end namespace SBL
