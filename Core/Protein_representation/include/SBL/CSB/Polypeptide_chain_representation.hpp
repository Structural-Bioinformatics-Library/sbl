#pragma once

#include <boost/iterator/filter_iterator.hpp>

#include <CGAL/Cartesian_d.h>

#include <SBL/CSB/Molecular_primitive_internal_coordinates.hpp>
#include <SBL/CSB/Molecular_covalent_structure.hpp>
//#include <SBL/CSB/Particle_info_for_proteins.hpp>
#include <SBL/CSB/Particle_info_for_biomolecules.hpp>
#include <SBL/CSB/CGAL/EPIC_kernel_with_atom.h>
#include <SBL/CSB/Linear_polymer_representation.hpp>

/** \file Polypeptide_chain_representation.hpp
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


    // Enum and map defining the dihedral angles in proteins
    enum Protein_dihedral_angle {P_phi, P_psi, P_omega};
    typedef std::map<Protein_dihedral_angle, std::tuple<std::string,std::string,std::string,std::string>>  Protein_dihedral_angles_map_type;


    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
        class T_Polypeptide_chain_representation;


    /**
       \sbl_add_package_main_class{Polypeptide_chain_representation, T_Polypeptide_chain_representation,
       Representation of a single polypeptide chain within a Nucleic Acid representation,
       \tparam ParticleTraits Traits class providing the particle type\, see package \sbl_ref_package{ParticleTraits}

       \tparam MolecularCovalentStructure Graph representation of a covalent structure.

       \tparam ConformationType Representation of a conformation as a point in dimension D\, where D is three times the number of particles in the conformation.

       }
    */

    template <class ParticleTraits,
              class MolecularCovalentStructure = SBL::CSB::T_Molecular_covalent_structure<SBL::CSB::T_Particle_info_for_biomolecules<ParticleTraits> >,
              class ConformationType = std::vector<SBL::CSB::EPIC_kernel_with_atom::FT> >
    class T_Polypeptide_chain_representation 
        : public T_Linear_polymer_representation<ParticleTraits,MolecularCovalentStructure,ConformationType,Protein_dihedral_angles_map_type>
    {
      typedef T_Linear_polymer_representation<ParticleTraits,MolecularCovalentStructure,ConformationType,Protein_dihedral_angles_map_type> Base;
      
      template <class T> friend class T_Protein_representation;

      //Types
    public:
      //! Traits class defining types related to a particle, see \sbl_ref_package{ParticleTraits}.
      typedef ParticleTraits                                                        Particle_traits;
      //! \copydoc SBL::CSB::T_Molecular_covalent_structure
      typedef MolecularCovalentStructure                                            Molecular_covalent_structure;
      //! Representation of a conformation, see package \sbl_ref_package{Molecular_conformation}
      typedef ConformationType                                                      Conformation_type;
      //! The class itself
      typedef T_Polypeptide_chain_representation<Particle_traits, Molecular_covalent_structure, Conformation_type>  Self;

    private:

      //Internal Classes
      class Is_Calpha;
      class Is_Phi_angle;
      class Is_Psi_angle;
      class Is_Omega_angle;


      // Inherited internal types
      typedef typename Base::Conformation_traits                  Conformation_traits;
      typedef typename Base::Particle_info_traits                 Particle_info_traits;
      typedef typename Base::Particle_rep                         Particle_rep;
      typedef typename Base::Bond_rep                             Bond_rep;
      typedef typename Base::Bond_angle_rep                       Bond_angle_rep;
      typedef typename Base::Torsion_angle_rep                    Torsion_angle_rep;
      typedef typename Base::Particles_iterator                   Particles_iterator;
      typedef typename Base::Incident_bonds_iterator              Incident_bonds_iterator;
      typedef typename Base::Bond_pair                            Bond_pair;
      typedef typename Base::AtomId_to_particleRep_map_type       AtomId_to_particleRep_map_type;

      typedef typename Base::Internal_coordinates                 Internal_coordinates;


    public:
      //! Representation of the number type
      typedef typename Base::FT                                          FT;
      //! Biophysical representation of chain of a model of the protein
      typedef typename Base::Chain                                       Chain;
      //! Biophysical representation of a residue
      typedef typename Base::Residue                                     Residue;
      //! Biophysical representation of an atom
      typedef typename Base::Atom                                        Atom;
      //! Iterator through all residues within the polypeptide chain
      typedef typename Base::Residues_iterator                           Residues_iterator;
      //! Iterator through all residues within the polypeptide chain (const)
      typedef typename Base::Residues_const_iterator                     Residues_const_iterator;
      //! Iterator through all atoms within the chain
      typedef typename Base::Atoms_iterator                              Atoms_iterator;
      //! Iterator through all atoms within the chain (const)
      typedef typename Base::Atoms_const_iterator                        Atoms_const_iterator;
      //! Iterator through all atoms within a residue
      typedef typename Base::Residue_atoms_iterator                      Residue_atoms_iterator;
      //! Iterator through all atoms within a residue (const)
      typedef typename Base::Residue_atoms_const_iterator                Residue_atoms_const_iterator;
      //! Checks whether an atom is a heavy atom
      typedef typename Base::Is_Heavy                                    Is_Heavy;

     //! Iterator through all the c-alpha atoms within the polypeptide chain
      typedef boost::filter_iterator<Is_Calpha, Atoms_iterator>                     Calpha_iterator;
      //! Iterator through all the c-alpha atoms within the polypeptide chain (const)
      typedef boost::filter_iterator<Is_Calpha, Atoms_const_iterator>               Calpha_const_iterator;

      typedef typename Base::Incident_atoms_iterator                     Incident_atoms_iterator;
      typedef typename Base::Incident_atoms_const_iterator               Incident_atoms_const_iterator;

     //! Dihedral angle
      typedef typename Base::Dihedral_angle                              Dihedral_angle;
      //! Iterator through all atoms within the chain (const)
      typedef typename Base::Dihedral_angle_iterator                     Dihedral_angle_iterator;
      //! Iterator through all atoms within the chain (const)
      typedef typename Base::Dihedral_angle_const_iterator               Dihedral_angle_const_iterator;

      //! To iterate on dihedral angles of a certain type
      typedef typename Base::Chosen_angle_iterator                    Chosen_angle_iterator;
      //! To iterate on dihedral angles of a certain type (const)
      typedef typename Base::Chosen_angle_const_iterator               Chosen_angle_const_iterator;
      
      //! Iterator through all the phi dihedral angles within the polypeptide chain
      typedef boost::filter_iterator<Is_Phi_angle, Dihedral_angle_iterator>         Phi_iterator;

      //! Iterator through all the phi dihedral angles within the polypeptide chain (const)
      typedef boost::filter_iterator<Is_Phi_angle,  Dihedral_angle_const_iterator>   Phi_const_iterator;

      //! Iterator through all the psi dihedral angles within the polypeptide chain
      typedef boost::filter_iterator<Is_Psi_angle, Dihedral_angle_iterator>         Psi_iterator;

      //! Iterator through all the psi dihedral angles within the polypeptide chain (const)
      typedef boost::filter_iterator<Is_Psi_angle, Dihedral_angle_const_iterator>   Psi_const_iterator;

      //! Iterator through all the omega dihedral angles within the polypeptide chain
      typedef boost::filter_iterator<Is_Omega_angle, Dihedral_angle_iterator>       Omega_iterator;

      //! Iterator through all the omega dihedral angles within the polypeptide chain (const)
      typedef boost::filter_iterator<Is_Omega_angle, Dihedral_angle_const_iterator> Omega_const_iterator;

      //! To iterate on the chi dihedral angles of a residue
      class Chi_iterator;

      //! To iterate on the chi dihedral angles of a residue (const)
      class Chi_const_iterator;


      //! \name Attributes
      //! @{

      // Ordred list of atoms in each side chains, Calpha and Cbeta omitted
      // http://www.mlb.co.jp/linux/science/garlic/doc/commands/dihedrals.html
      static const std::map<std::string, std::vector<std::string>> SIDE_CHAIN_ATOMS_REFERENCE_TABLE;

      static const std::map<std::string, unsigned> RESIDUE_HEAVY_ATOM_SIZE_REFERENCE_TABLE;
      //! @}
      //! \name Constructors
      //! @{

    public:

      /** \fn T_Polypeptide_chain_representation()
      \brief Builds an empty polypeptide chain*/
      T_Polypeptide_chain_representation() {
        this->m_backbone_trace.push_back("N"); // xfc: check why this-> is mandatory here?
        this->m_backbone_trace.push_back("CA");
        this->m_backbone_trace.push_back("C");
	this->>m_backbone_trace_size = 3;
	
        Base::s_da_map =  {
          {P_phi, std::make_tuple("C", "N", "CA", "C")},
          {P_psi, std::make_tuple("N", "CA", "C", "N")},
          {P_omega,std::make_tuple("CA", "C", "N", "CA")}
        };

      }

      /** \fn T_Polypeptide_chain_representation(Chain& c, Molecular_covalent_structure& s, const Conformation_type& c)
      \brief Builds a polypeptide chain based on the biophysical information from the input model, the topology from the input covalent structure, and the geometry from the input conformation
      \param m input chain from a biophysical  model
      \param s input covalent structure
      \param c input geometrical conformation
      */
      T_Polypeptide_chain_representation(Chain& c, Molecular_covalent_structure& s, const Conformation_type& mc):
    Base(c,s,mc) {
        this->m_backbone_trace.push_back("N");
        this->m_backbone_trace.push_back("CA");
        this->m_backbone_trace.push_back("C");
        
        Base::s_da_map =  {
          {P_phi, std::make_tuple("C", "N", "CA", "C")},
          {P_psi, std::make_tuple("N", "CA", "C", "N")},
          {P_omega,std::make_tuple("CA", "C", "N", "CA")}
        };
      }
      

      //! @}
      //! \name Operators
      //! @{

        T_Polypeptide_chain_representation& operator = (const T_Polypeptide_chain_representation& other)
        {
          return *this;
        }

    public:


      //! \fn FT get_phi_angle(const Residue& res) const 
      //! \brief Return the phi angle associated to a residue.
      //! \param res A const ref to the residue in question.
      //! \return Return phi value as float type
      inline FT get_phi_angle(const Residue& res) const;

      //! \fn FT get_phi_angle(unsigned resn) const 
      //! \brief Return the phi angle associated to a residue.
      //! \param resn The residue sequence number of the residue in question
      //! \return Return phi value as float type
      inline FT get_phi_angle(unsigned resn) const;

      //! \fn FT get_psi_angle(const Residue& res) const 
      //! \brief Return the phi angle associated to a residue.
      //! \param res A const ref to the residue in question.
      //! \return Return phi value as float type
      inline FT get_psi_angle(const Residue& res) const;

      //! \fn FT get_psi_angle(unsigned resn) const 
      //! \brief Return the phi angle associated to a residue.
      //! \param resn The residue sequence number of the residue in question
      //! \return Return phi value as float type
      inline FT get_psi_angle(unsigned resn) const;

      //! \fn FT get_omega_angle_Cter(const Residue& res) const 
      //! \brief Return the omega  angle associated to a residue, Cter side.
      //! \param res A const ref to the residue in question.
      //! \return Return omega value as float type
      inline FT get_omega_angle_Cter(const Residue& res) const;

      //! \fn FT get_omega_angle(unsigned resn) const 
      //! \brief Return the omega angle associated to a residue, Cter side.
      //! \param resn The residue sequence number of the residue in question
      //! \return Return omega value as float type
      inline FT get_omega_angle_Cter(unsigned resn) const;

      //! \fn bool is_residue_heavy_atoms_embedded(const Residue& res) const 
      //! \brief Returns whether a residue's heavy atoms are all embedded
      //! \param res A const ref to the residue in question.
      //! \return Return true if all heavy atoms of the residue are embedded, false otherwise
      inline bool is_residue_heavy_atoms_embedded(const Residue& res) const;


      //! @}
      //! \name Modifiers
      //! @{

    public:

 

    private:

      // todo chr: find_first_and_last_residues() +  rename m_first_residue and m_last_residue
      // then, these 2 functions will be generic
      

      //! \fn void find_N_and_C_terminal_residues()
      //! \brief Find the N and C terminal residues for later computations
      inline void find_N_and_C_terminal_residues() {find_N_and_C_terminal_residues();}
      
      //! @}
      //! \name Iterators
      //! @{

    //private:
    public:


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

      //! \fn Chi_iterator chi_angles_begin() 
      //! \brief For iterating on the chi angles of a residue.
      //! \return Return the begin iterator for the chi angles.
      Chi_iterator chi_angles_begin(unsigned resn);

      //! \fn Chi_iterator chi_angles_end() 
      //! \brief For iterating on the chi angles of a residue.
      //! \return Return the end iterator for the chi angles.
      Chi_iterator chi_angles_end(unsigned resn);

      //! \fn Chi_iterator chi_angles_begin() 
      //! \brief For iterating on the chi angles of a residue.
      //! \return Return the begin iterator for the chi angles.
      Chi_iterator chi_angles_begin(Residue& res);

      //! \fn Chi_iterator chi_angles_end() 
      //! \brief For iterating on the chi angles of a residue.
      //! \return Return the end iterator for the chi angles.
      Chi_iterator chi_angles_end(Residue& res);

      //! \fn Chi_const_iterator chi_angles_begin() const
      //! \brief For iterating on the chi angles of a residue.
      //! \return Return the begin iterator for the chi angles.
      Chi_const_iterator chi_angles_begin(unsigned resn) const;

      //! \fn Chi_const_iterator chi_angles_end() const
      //! \brief For iterating on the chi angles of a residue.
      //! \return Return the end iterator for the chi angles.
      Chi_const_iterator chi_angles_end(unsigned resn) const;

      //! \fn Chi_const_iterator chi_angles_begin() const
      //! \brief For iterating on the chi angles of a residue.
      //! \return Return the begin iterator for the chi angles.
      Chi_const_iterator chi_angles_begin(Residue& res) const;

      //! \fn Chi_const_iterator chi_angles_end() const
      //! \brief For iterating on the chi angles of a residue.
      //! \return Return the end iterator for the chi angles.
      Chi_const_iterator chi_angles_end(Residue& res) const;

    };//end class T_Polypeptide_chain_representation
 
    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    const std::map<std::string, std::vector<std::string>> 
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::SIDE_CHAIN_ATOMS_REFERENCE_TABLE = {
      {"ALA", {}},
      {"ARG", {"CG", "CD", "NE", "CZ", "NH1"}},
      {"ASN", {"CG", "OD1"}},
      {"ASP", {"CG", "OD1"}},
      {"CYS", {"SG"}},
      {"GLN", {"CG", "CD", "OE1"}},
      {"GLU", {"CG", "CD", "OE1"}},
      {"GLY", {}},
      {"HIS", {"CG", "ND1"}},
      {"ILE", {"CG1", "CD1"}},
      {"LEU", {"CG", "CD1"}},
      {"LYS", {"CG", "CD", "CE", "NZ"}},
      {"MET", {"CG", "SD", "CE"}},
      {"PHE", {"CG", "CD1"}},
      {"PRO", {"CG", "CD"}},
      {"SER", {"OG"}},
      {"THR", {"OG1"}},
      {"TRP", {"CG", "CD1"}},
      {"TYR", {"CG", "CD1"}},
      {"VAL", {"CG1"}}
    };
    
    
    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    const std::map<std::string, unsigned> 
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::RESIDUE_HEAVY_ATOM_SIZE_REFERENCE_TABLE = {
      {"ALA", 6},
      {"ARG", 12},
      {"ASN", 9},
      {"ASP", 9},
      {"CYS", 7},
      {"GLN", 10},
      {"GLU", 10},
      {"GLY", 5},
      {"HIS", 11},
      {"ILE", 9},
      {"LEU", 9},
      {"LYS", 10},
      {"MET", 9},
      {"PHE", 12},
      {"PRO", 8},
      {"SER", 7},
      {"THR", 8},
      {"TRP", 15},
      {"TYR", 13},
      {"VAL", 8},
    };



    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    class T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::Is_Calpha
    {
    public:
      bool operator()(const Atom& a)const{return a.atom_name().compare("CA") == 0;}
    };//end class Is_Calpha


    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    class T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::Is_Phi_angle
    {
    public:
      bool operator()(const Dihedral_angle& t)const{ return t.has_type(P_phi);}
    };


    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    class T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::Is_Psi_angle
    {
    public:
      bool operator()(const Dihedral_angle& t)const{ return t.has_type(P_psi);}
    };


    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    class T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::Is_Omega_angle
    {
    public:
      bool operator()(const Dihedral_angle& t)const{ return t.has_type(P_omega);}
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
    
    // Phi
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
    FT
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    get_phi_angle(unsigned resn) const
    {
      //There is only one chain
      return this->get_phi_angle(this->m_chain.get_residue(resn));
    }

    // Psi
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
    FT
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    get_psi_angle(unsigned resn) const
    {
      //There is only one chain
      return this->get_psi_angle(this->m_chain.get_residue(resn));
    }

    // Omega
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
    FT
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    get_omega_angle_Cter(unsigned resn) const
    {
      //There is only one chain
      return this->get_omega_angle_Cter(this->m_chain.get_residue(resn));
    }

    // Chi
    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Chi_iterator
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    chi_angles_begin(unsigned resn)
    {
      return Chi_iterator::make_begin(this, this->m_chain.get_residue(resn));
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Chi_iterator
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    chi_angles_end(unsigned resn)
    {
      return Chi_iterator::make_end(this, this->m_chain.get_residue(resn));
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Chi_iterator 
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    chi_angles_begin(Residue& res)
    {
      return Chi_iterator::make_begin(this, res);
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Chi_iterator 
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    chi_angles_end(Residue& res)
    {
      return Chi_iterator::make_end(this, res);
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Chi_const_iterator
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    chi_angles_begin(unsigned resn) const
    {
      return Chi_const_iterator::make_begin(this, this->m_chain.get_residue(resn));
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Chi_const_iterator
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    chi_angles_end(unsigned resn) const
    {
      return Chi_const_iterator::make_end(this, this->m_chain.get_residue(resn));
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Chi_const_iterator 
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    chi_angles_begin(Residue& res) const
    {
      return Chi_const_iterator::make_begin(this, res);
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Chi_const_iterator 
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    chi_angles_end(Residue& res) const
    {
      return Chi_const_iterator::make_end(this, res);
    }



    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    FT
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    get_phi_angle(const Residue& res) const
    {
      if(res.residue_sequence_number() == this->m_first_residue->residue_sequence_number())
	std::cerr << "Warning : trying to compute phi angle on the N terminal residue" << std::endl;
      //assert(res.residue_sequence_number() != this->m_first_residue->residue_sequence_number());

      Internal_coordinates ic;
      Particle_rep c1, n, ca, c2;

      for(typename Residue::Atoms_const_iterator it = res.atoms_begin(); it != res.atoms_end(); it++)
        {
          if((*it).atom_name().compare("N") == 0)
            n = this->m_atomId_to_particleRep.at(it->atom_serial_number());
          if((*it).atom_name().compare("CA") == 0)
            ca = this->m_atomId_to_particleRep.at(it->atom_serial_number());
          if((*it).atom_name().compare("C") == 0)
            c2 = this->m_atomId_to_particleRep.at(it->atom_serial_number());
        }

      //The first Carbon is contained in the previous residue, hence the incident atoms iterator
      for(Incident_atoms_const_iterator it = this->incident_atoms_begin(*(*this)[n]); it != this->incident_atoms_end(*(*this)[n]); it++)
        {
          if((*it).atom_name().compare("C") == 0)
            c1 = this->m_atomId_to_particleRep.at((*it).atom_serial_number());
        }
      //get the interal bond reps
      std::pair<bool, Bond_rep> bond1 = this->m_covalent_structure.get_bond_rep(c1, n);
      std::pair<bool, Bond_rep> bond2 = this->m_covalent_structure.get_bond_rep(n, ca);
      std::pair<bool, Bond_rep> bond3 = this->m_covalent_structure.get_bond_rep(ca, c2);
      assert(bond1.first && bond2.first && bond3.first);

      //get the internal bond angle rep
      std::pair<bool, Torsion_angle_rep> dihedral_angle = this->m_covalent_structure.get_torsion_angle_rep(bond1.second, bond2.second, bond3.second);

      //return the valence angle
      return ic.get_dihedral_angle(this->m_conformation, this->m_covalent_structure, dihedral_angle.second);
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    FT
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    get_psi_angle(const Residue& res) const
    {
     if(res.residue_sequence_number() == this->m_last_residue->residue_sequence_number())
	std::cerr << "Warning : trying to compute psi angle on the C terminal residue" << std::endl;
      assert(res.residue_sequence_number() != this->m_last_residue->residue_sequence_number());
      
      Internal_coordinates ic;
      Particle_rep n1, ca, c, n2;

      for(typename Residue::Atoms_const_iterator it = res.atoms_begin(); it != res.atoms_end(); it++)
        {
          if((*it).atom_name().compare("N") == 0)
            n1 = this->m_atomId_to_particleRep.at(it->atom_serial_number());
          if((*it).atom_name().compare("CA") == 0)
            ca = this->m_atomId_to_particleRep.at(it->atom_serial_number());
          if((*it).atom_name().compare("C") == 0)
            c = this->m_atomId_to_particleRep.at(it->atom_serial_number());
        }

      //The second N is contained in the next residue, hence the incident atoms iterator
      for(Incident_atoms_const_iterator it = this->incident_atoms_begin(*(*this)[c]); it != this->incident_atoms_end(*(*this)[c]); it++)
        {
          if((*it).atom_name().compare("N") == 0)
            n2 = this->m_atomId_to_particleRep.at((*it).atom_serial_number());
        }

      //get the interal bond reps
      std::pair<bool, Bond_rep> bond1 = this->m_covalent_structure.get_bond_rep(n1, ca);
      std::pair<bool, Bond_rep> bond2 = this->m_covalent_structure.get_bond_rep(ca, c);
      std::pair<bool, Bond_rep> bond3 = this->m_covalent_structure.get_bond_rep(c, n2);
      assert(bond1.first && bond2.first && bond3.first);

      //get the internal bond angle rep
      std::pair<bool, Torsion_angle_rep> dihedral_angle = this->m_covalent_structure.get_torsion_angle_rep(bond1.second, bond2.second, bond3.second);

      //return the valence angle
      return ic.get_dihedral_angle(this->m_conformation, this->m_covalent_structure, dihedral_angle.second);
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    FT
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    get_omega_angle_Cter(const Residue& res) const
    {
     if(res.residue_sequence_number() == this->m_last_residue->residue_sequence_number())
	std::cerr << "Warning : trying to compute omega angle on the C terminal residue" << std::endl;
      assert(res.residue_sequence_number() != this->m_last_residue->residue_sequence_number());
      
      Internal_coordinates ic;
      Particle_rep ca1, c, n, ca2;

      for(typename Residue::Atoms_const_iterator it = res.atoms_begin(); it != res.atoms_end(); it++)
        {
          if((*it).atom_name().compare("CA") == 0)
            ca1 = this->m_atomId_to_particleRep.at(it->atom_serial_number());
          if((*it).atom_name().compare("C") == 0)
            c = this->m_atomId_to_particleRep.at(it->atom_serial_number());
        }

      //The N and second CA are contained in the next residue, hence the incident atoms iterator
      for(Incident_atoms_const_iterator it = this->incident_atoms_begin(*(*this)[c]); it != this->incident_atoms_end(*(*this)[c]); it++)
        {
          if((*it).atom_name().compare("N") == 0)
            n = this->m_atomId_to_particleRep.at((*it).atom_serial_number());
        }

      // Find N across the peptide bond -- hence the incident atoms iterator
      for(Incident_atoms_const_iterator it = this->incident_atoms_begin(*(*this)[c]); it != this->incident_atoms_end(*(*this)[c]); it++)
        {
          if((*it).atom_name().compare("N") == 0)
            n = this->m_atomId_to_particleRep.at((*it).atom_serial_number());
        }
      // Finally, find CA2 incident on N
      for(Incident_atoms_const_iterator it = this->incident_atoms_begin(*(*this)[n]); it != this->incident_atoms_end(*(*this)[n]); it++)
        {
          if((*it).atom_name().compare("CA") == 0)
            ca2 = this->m_atomId_to_particleRep.at((*it).atom_serial_number());
        }

      //get the interal bond reps
      std::pair<bool, Bond_rep> bond1 = this->m_covalent_structure.get_bond_rep(ca1, c);
      std::pair<bool, Bond_rep> bond2 = this->m_covalent_structure.get_bond_rep(c, n);
      std::pair<bool, Bond_rep> bond3 = this->m_covalent_structure.get_bond_rep(n, ca2);
      assert(bond1.first && bond2.first && bond3.first);

      //get the internal bond angle rep
      std::pair<bool, Torsion_angle_rep> dihedral_angle = this->m_covalent_structure.get_torsion_angle_rep(bond1.second, bond2.second, bond3.second);

      //return the valence angle
      return ic.get_dihedral_angle(this->m_conformation, this->m_covalent_structure, dihedral_angle.second);
    }

    
 
    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    class T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::Chi_iterator
    {
    private:
      // friend class T_Linear_polymer_representation;

      Self* m_P; // the chain giving the context
      const Residue& m_residue;
      unsigned m_current_chi_index; // 0..num_num_chi_angles
      unsigned m_end_chi_index;     //
      boost::tuple<const Atom*, const Atom*, const Atom*, const Atom*>  m_current_angle;

    public:

      Chi_iterator(const Residue& residue, int chi_index, Self* P)
        : m_P(P),
          m_residue(residue),
          m_current_chi_index(chi_index)
      {
        typename Residue::Atoms_const_iterator it = residue.atoms_begin();	
        for (; it != residue.atoms_end() && (*it).atom_name().compare("CA") != 0; it++){}// locate Calpha

        assert(it != residue.atoms_end());


        this->m_end_chi_index = SIDE_CHAIN_ATOMS_REFERENCE_TABLE.at(residue.residue_name()).size();//past the end condition

      	//ALA nor GLY
        if (this->m_end_chi_index == 0) return;

        const Atom* Calpha = &(*it);
        const Atom* N = P->get_incident_atom("N", *Calpha).second; // incident N
        const Atom* Cbeta = P->get_incident_atom("CB", *Calpha).second;
        
        std::string right_atom_name = SIDE_CHAIN_ATOMS_REFERENCE_TABLE.at(residue.residue_name())[0];// last in the 4-tuple
        const Atom* right_atom = P->get_incident_atom(right_atom_name, *Cbeta).second;

        this->m_current_angle = boost::tuple<const Atom*, const Atom*, const Atom*, const Atom*>(N, Calpha, Cbeta, right_atom);
      }


    public:
      static Chi_iterator make_begin(Self* P, const Residue& residue){
        return Chi_iterator(residue, 0, P);
      }

      static Chi_iterator make_end(Self* P, const Residue& residue){
        const int end_index = SIDE_CHAIN_ATOMS_REFERENCE_TABLE.at(residue.residue_name()).size();
        Chi_iterator iter = Chi_iterator(residue, end_index, P);
        return iter;
      }

      Chi_iterator(const Chi_iterator& it)
        : m_P(it.m_P),
          m_residue(it.m_residue),
          m_current_chi_index(it.m_current_chi_index),
          m_end_chi_index(it.m_end_chi_index),
          m_current_angle(it.m_current_angle)
      {}

      Chi_iterator& operator=(const Chi_iterator& it)
      {
        this->m_P = it.m_P;
        this->m_residue = it.m_residue;
        this->m_current_chi_index = it.m_current_chi_index;
        this->m_end_chi_index = it.m_end_chi_index;
        this->m_current_angle = it.m_current_angle;
        return *this;
      }

      // same chain + same resid + same dihedral angle 
      bool operator==(const Chi_iterator& it) const{
        return ((this->m_P == it.m_P) && (this->m_residue.residue_sequence_number() == it.m_residue.residue_sequence_number()) && (this->m_current_chi_index == it.m_current_chi_index));
      }

      bool operator!=(const Chi_iterator& it) const {return !(*this == it);}
      
      Chi_iterator& operator++(){
        if(this->m_current_chi_index == this->m_end_chi_index)
          return *this;
        
        this->m_current_chi_index++;

        if(this->m_current_chi_index == this->m_end_chi_index)
          return *this;
	
	      // next atoms name + find in in the graph
        std::string next_atom_name = SIDE_CHAIN_ATOMS_REFERENCE_TABLE.at(this->m_residue.residue_name())[this->m_current_chi_index];
        const Atom* next_atom = this->m_P->get_incident_atom(next_atom_name, *boost::get<3>(this->m_current_angle)).second;
        
      	// permutation in the 4-tuple
        const Atom* left_center_atom = boost::get<1>(this->m_current_angle);
        const Atom* right_center_atom  = boost::get<2>(this->m_current_angle);
        const Atom* right_atom = boost::get<3>(this->m_current_angle);

      	this->m_current_angle = boost::tuple<const Atom*, const Atom*, const Atom*, const Atom*>(left_center_atom, right_center_atom, right_atom, next_atom);
        return *this;
      }

      friend Chi_iterator& operator++(Chi_iterator& it, int){
        return ++it;
      }

      Dihedral_angle operator*() const{
        assert(this->m_current_chi_index != this->m_end_chi_index);

	      // build a dihedal angle from the atoms
        const Atom& left_atom = *boost::get<0>(this->m_current_angle);
        const Atom& left_center_atom = *boost::get<1>(this->m_current_angle);
        const Atom& right_center_atom = *boost::get<2>(this->m_current_angle);
        const Atom& right_atom = *boost::get<3>(this->m_current_angle);

        //The dihedral angle is always left atom - center left atom - center right - right atom
        return Dihedral_angle(left_atom, left_center_atom, right_center_atom, right_atom, this->m_P);
      }
    };//end class Chi_iterator
 
    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    class T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::Chi_const_iterator
    {
    private:
      // friend class T_Linear_polymer_representation;

      const Self* m_P; // the chain giving the context
      const Residue& m_residue;
      unsigned m_current_chi_index; // 0..num_num_chi_angles
      unsigned m_end_chi_index;     //
      boost::tuple<const Atom*, const Atom*, const Atom*, const Atom*>  m_current_angle;

    public:

      Chi_const_iterator(const Residue& residue, int chi_index, const Self* P)
        : m_P(P),
          m_residue(residue),
          m_current_chi_index(chi_index)
      {
        typename Residue::Atoms_const_iterator it = residue.atoms_begin();	
        for (; it != residue.atoms_end() && (*it).atom_name().compare("CA") != 0; it++){}// locate Calpha

        assert(it != residue.atoms_end());


        this->m_end_chi_index = SIDE_CHAIN_ATOMS_REFERENCE_TABLE.at(residue.residue_name()).size();//past the end condition

      	//ALA nor GLY
        if (this->m_end_chi_index == 0) return;

        const Atom& Calpha = *it;
        const Atom& N = P->get_incident_atom("N", Calpha); // incident N
        const Atom& Cbeta = P->get_incident_atom("CB", Calpha);
        
        std::string right_atom_name = SIDE_CHAIN_ATOMS_REFERENCE_TABLE.at(residue.residue_name())[0];// last in the 4-tuple
        const Atom& right_atom = P->get_incident_atom(right_atom_name, Cbeta);

        this->m_current_angle = boost::tuple<const Atom*, const Atom*, const Atom*, const Atom*>(&N, &Calpha, &Cbeta, &right_atom);
      }


    public:
      static Chi_const_iterator make_begin(const Self* P, const Residue& residue){
        return Chi_const_iterator(residue, 0, P);
      }

      static Chi_const_iterator make_end(const Self* P, const Residue& residue){
        const int end_index = SIDE_CHAIN_ATOMS_REFERENCE_TABLE.at(residue.residue_name()).size();
        Chi_const_iterator iter = Chi_const_iterator(residue, end_index, P);
        return iter;
      }

      Chi_const_iterator(const Chi_const_iterator& it)
        : m_P(it.m_P),
          m_residue(it.m_residue),
          m_current_chi_index(it.m_current_chi_index),
          m_end_chi_index(it.m_end_chi_index),
          m_current_angle(it.m_current_angle)
      {}

      Chi_const_iterator& operator=(const Chi_const_iterator& it)
      {
        this->m_P = it.m_P;
        this->m_residue = it.m_residue;
        this->m_current_chi_index = it.m_current_chi_index;
        this->m_end_chi_index = it.m_end_chi_index;
        this->m_current_angle = it.m_current_angle;
        return *this;
      }

      // same chain + same resid + same dihedral angle 
      bool operator==(const Chi_const_iterator& it) const{
        return ((this->m_P == it.m_P) && (this->m_residue.residue_sequence_number() == it.m_residue.residue_sequence_number()) && (this->m_current_chi_index == it.m_current_chi_index));
      }

      bool operator!=(const Chi_const_iterator& it) const {return !(*this == it);}
      
      Chi_const_iterator& operator++(){
        if(this->m_current_chi_index == this->m_end_chi_index)
          return *this;
        
        this->m_current_chi_index++;

        if(this->m_current_chi_index == this->m_end_chi_index)
          return *this;
	
	      // next atoms name + find in in the graph
        std::string next_atom_name = SIDE_CHAIN_ATOMS_REFERENCE_TABLE.at(this->m_residue.residue_name())[this->m_current_chi_index];
        const Atom* next_atom = &this->m_P->get_incident_atom(next_atom_name, *boost::get<3>(this->m_current_angle));
        
      	// permutation in the 4-tuple
        const Atom* left_center_atom = boost::get<1>(this->m_current_angle);
        const Atom* right_center_atom  = boost::get<2>(this->m_current_angle);
        const Atom* right_atom = boost::get<3>(this->m_current_angle);

      	this->m_current_angle = boost::tuple<const Atom*, const Atom*, const Atom*, const Atom*>(left_center_atom, right_center_atom, right_atom, next_atom);
        return *this;
      }

      friend Chi_const_iterator& operator++(Chi_const_iterator& it, int){
        return ++it;
      }

      Dihedral_angle operator*() const{
        assert(this->m_current_chi_index != this->m_end_chi_index);

	      // build a dihedal angle from the atoms
        const Atom& left_atom = *boost::get<0>(this->m_current_angle);
        const Atom& left_center_atom = *boost::get<1>(this->m_current_angle);
        const Atom& right_center_atom = *boost::get<2>(this->m_current_angle);
        const Atom& right_atom = *boost::get<3>(this->m_current_angle);

        //The dihedral angle is always left atom - center left atom - center right - right atom
        return Dihedral_angle(left_atom, left_center_atom, right_center_atom, right_atom, this->m_P);
      }
    };//end class Chi_const_iterator
 
 
 
    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    bool
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    is_residue_heavy_atoms_embedded(const Residue& res) const
    {
      unsigned residue_size = 1;

      for(Residue_atoms_const_iterator it = this->atoms_begin(res); it != this->atoms_end(res); it++){
        if (Is_Heavy()(*it))
          residue_size++;
      }

      return (residue_size == RESIDUE_HEAVY_ATOM_SIZE_REFERENCE_TABLE.at(res.residue_name()));
    }

   
  }//end namespace CSB
}//end namespace SBL
