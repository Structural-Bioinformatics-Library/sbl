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
     //! Iterator through all the c-alpha atoms within the polypeptide chain
      typedef boost::filter_iterator<Is_Calpha, Atoms_iterator>                     Calpha_iterator;
      //! Iterator through all the c-alpha atoms within the polypeptide chain (const)
      typedef boost::filter_iterator<Is_Calpha, Atoms_const_iterator>               Calpha_const_iterator;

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
      

      //! \name Attributes
      //! @{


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

      //! \fn FT get_omega_angle(const Residue& res) const 
      //! \brief Return the phi angle associated to a residue.
      //! \param res A const ref to the residue in question.
      //! \return Return phi value as float type
      inline FT get_omega_angle(const Residue& res) const;

      //! \fn FT get_omega_angle(unsigned resn) const 
      //! \brief Return the phi angle associated to a residue.
      //! \param resn The residue sequence number of the residue in question
      //! \return Return phi value as float type
      inline FT get_omega_angle(unsigned resn) const;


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

    };//end class T_Polypeptide_chain_representation
 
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
    get_omega_angle(unsigned resn) const
    {
      //There is only one chain
      return this->get_omega_angle(this->m_chain.get_residue(resn));
    }


  }//end namespace CSB
}//end namespace SBL
