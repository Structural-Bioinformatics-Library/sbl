#pragma once

#include <boost/iterator/filter_iterator.hpp>

#include <CGAL/Cartesian_d.h>

#include <SBL/CSB/Molecular_primitive_internal_coordinates.hpp>
#include <SBL/CSB/Molecular_covalent_structure.hpp>
#include <SBL/CSB/Particle_info_for_biomolecules.hpp>
#include <SBL/CSB/CGAL/EPIC_kernel_with_atom.h>
#include <SBL/CSB/Linear_polymer_representation.hpp>

/** \file Polynucleotide_chain_representation.hpp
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


    // Enum and map defining the dihedral angles in nucleic acids
    enum Nucleic_acid_dihedral_angle {NT_alpha, NT_beta, NT_gamma, NT_delta, NT_epsilon, NT_zeta, NT_pyr, NT_pur};
    typedef std::map<Nucleic_acid_dihedral_angle, std::tuple<std::string,std::string,std::string,std::string>>  Nucleic_acid_dihedral_angles_map_type;


    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
        class T_Polynucleotide_chain_representation;


    /**
       \sbl_add_package_main_class{Polynucleotide_chain_representation, T_Polynucleotide_chain_representation,
       Representation of a single polynucleotide chain within a Nucleic Acid representation,
       \tparam ParticleTraits Traits class providing the particle type\, see package \sbl_ref_package{ParticleTraits}

       \tparam MolecularCovalentStructure Graph representation of a covalent structure.

       \tparam ConformationType Representation of a conformation as a point in dimension D\, where D is three times the number of particles in the conformation.

       }
    */

    template <class ParticleTraits,
              class MolecularCovalentStructure = SBL::CSB::T_Molecular_covalent_structure<SBL::CSB::T_Particle_info_for_biomolecules<ParticleTraits> >,
              class ConformationType = std::vector<SBL::CSB::EPIC_kernel_with_atom::FT> >
    class T_Polynucleotide_chain_representation 
        : public T_Linear_polymer_representation<ParticleTraits,MolecularCovalentStructure,ConformationType,Nucleic_acid_dihedral_angles_map_type>
    {
      typedef T_Linear_polymer_representation<ParticleTraits,MolecularCovalentStructure,ConformationType,Nucleic_acid_dihedral_angles_map_type> Base;
      
      template <class T> friend class T_Nucleic_acid_representation;

      //Types
    public:
      //! Traits class defining types related to a particle, see \sbl_ref_package{ParticleTraits}.
      typedef ParticleTraits                                                        Particle_traits;
      //! \copydoc SBL::CSB::T_Molecular_covalent_structure
      typedef MolecularCovalentStructure                                            Molecular_covalent_structure;
      //! Representation of a conformation, see package \sbl_ref_package{Molecular_conformation}
      typedef ConformationType                                                      Conformation_type;
      //! The class itself
      typedef T_Polynucleotide_chain_representation<Particle_traits, Molecular_covalent_structure, Conformation_type>  Self;

    private:

      //Internal Classes
      class Is_C2p;
      class Is_C3p;
      class Is_C4p;
      class Is_Alpha_angle;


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
      //! Biophysical representation of chain of a model of the nucleic acid
      typedef typename Base::Chain                                       Chain;
      //! Biophysical representation of a residue
      typedef typename Base::Residue                                     Residue;
      //! Biophysical representation of an atom
      typedef typename Base::Atom                                        Atom;
      //! Iterator through all residues within the polynucleotide chain
      typedef typename Base::Residues_iterator                           Residues_iterator;
      //! Iterator through all residues within the polynucleotide chain (const)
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

      // CHR I initially chose C1p for side chain chi1
	  // Then I thought it would be better to define C3' - C2' - C1' as "sidechain"
	  // which also directly captures the C2p-endo | C3p-endo sugar-ring puckers
	  // Then I realized the IUPAC definitions adopted for the nucleotide chi angles would only
	  // be consistent with the sidechain C4' - C5' - C1'
	  //
      //! Iterators through selected atoms within the chain
      typedef boost::filter_iterator<Is_C2p, Atoms_iterator>                     C2p_iterator;
      typedef boost::filter_iterator<Is_C2p, Atoms_const_iterator>               C2p_const_iterator;
      typedef boost::filter_iterator<Is_C3p, Atoms_iterator>                     C3p_iterator;
      typedef boost::filter_iterator<Is_C3p, Atoms_const_iterator>               C3p_const_iterator;
      typedef boost::filter_iterator<Is_C4p, Atoms_iterator>                     C4p_iterator;
      typedef boost::filter_iterator<Is_C4p, Atoms_const_iterator>               C4p_const_iterator;

      typedef typename Base::Incident_atoms_iterator                     Incident_atoms_iterator;
      typedef typename Base::Incident_atoms_const_iterator               Incident_atoms_const_iterator;

     //! Dihedral angle
      typedef typename Base::Dihedral_angle                              Dihedral_angle;
      //! Iterator through all atoms within the chain (const)
      typedef typename Base::Dihedral_angle_iterator                     Dihedral_angle_iterator;
      //! Iterator through all atoms within the chain (const)
      typedef typename Base::Dihedral_angle_const_iterator               Dihedral_angle_const_iterator;
      

      //! To iterate on dihedral angles of a certain type
      typedef typename Base::Chosen_angle_iterator                       Chosen_angle_iterator;
      //! To iterate on dihedral angles of a certain type (const)
      typedef typename Base::Chosen_angle_const_iterator                 Chosen_angle_const_iterator;


      //! To iterate on the chi dihedral angles of a residue
      class Chi_iterator;

      //! To iterate on the chi dihedral angles of a residue (const)
      class Chi_const_iterator;

      //! \name Attributes
      //! @{

      // Ordered list of "side-chain" atoms specifying base orientation from backbone branch point atom C4'
      static const std::map<std::string, std::vector<std::string>> SIDE_CHAIN_ATOMS_REFERENCE_TABLE;
      // Ordered list of heavy atoms in ribose. Atoms C3' and C4' are also backbone atoms
      static const std::map<std::string, std::vector<std::string>> RIBOSE_ATOMS_REFERENCE_TABLE;

      static const std::map<std::string, unsigned> RESIDUE_HEAVY_ATOM_SIZE_REFERENCE_TABLE;
      //! @}
      //! \name Constructors
      //! @{

    public:

      /** \fn T_Polynucleotide_chain_representation()
      \brief Builds an empty chain*/
      T_Polynucleotide_chain_representation() {
		this->m_backbone_trace.push_back("P"); // xfc: check why this-> is mandatory here?
		this->m_backbone_trace.push_back("O5'");
		this->m_backbone_trace.push_back("C5'");
		this->m_backbone_trace.push_back("C4'");
		this->m_backbone_trace.push_back("C3'");
		this->m_backbone_trace.push_back("O3'");

		Base::s_da_map =  {
		  {NT_alpha, std::make_tuple("O3'", "P", "O5'", "C5'")},
		  {NT_beta, std::make_tuple("P", "O5'", "C5'", "C4'")},
		  {NT_gamma, std::make_tuple("O5'", "C5'", "C4'", "C3'")},
		  {NT_delta, std::make_tuple("C5'", "C4'", "C3'", "O3'")},
		  {NT_epsilon, std::make_tuple("C4'", "C3'", "O3'", "P")},
		  {NT_zeta, std::make_tuple("C3'", "O3'", "P", "O5'")},
		  //The following are sidechain (base) orientation dihedrals
		  {NT_pyr, std::make_tuple("O4'", "C1'", "N1", "C2")},
		  {NT_pur, std::make_tuple("O4'", "C1'", "N9", "C4")}
		};
	  }

      /** \fn T_Polynucleotide_chain_representation(Chain& c, Molecular_covalent_structure& s, const Conformation_type& c)
      \brief Builds a chain based on the biophysical information from the input model, the topology from the input covalent structure, and the geometry from the input conformation
	  \param m input chain from a biophysical  model
	  \param s input covalent structure
	  \param c input geometrical conformation
      */
      T_Polynucleotide_chain_representation(Chain& c, Molecular_covalent_structure& s, const Conformation_type& mc):
	Base(c,s,mc) {
		this->m_backbone_trace.push_back("P");
		this->m_backbone_trace.push_back("O5'");
		this->m_backbone_trace.push_back("C5'");
		this->m_backbone_trace.push_back("C4'");
		this->m_backbone_trace.push_back("C3'");
		this->m_backbone_trace.push_back("O3'");

		Base::s_da_map =  {
		  {NT_alpha, std::make_tuple("O3'", "P", "O5'", "C5'")},
		  {NT_beta, std::make_tuple("P", "O5'", "C5'", "C4'")},
		  {NT_gamma, std::make_tuple("O5'", "C5'", "C4'", "C3'")},
		  {NT_delta, std::make_tuple("C5'", "C4'", "C3'", "O3'")},
		  {NT_epsilon, std::make_tuple("C4'", "C3'", "O3'", "P")},
		  {NT_zeta, std::make_tuple("C3'", "O3'", "P", "O5'")},
		  //The following are sidechain (base) orientation dihedrals
		  {NT_pyr, std::make_tuple("O4'", "C1'", "N1", "C2")},
		  {NT_pur, std::make_tuple("O4'", "C1'", "N9", "C4")}
		};
	  }


      //! @}
      //! \name Operators
      //! @{

        T_Polynucleotide_chain_representation& operator = (const T_Polynucleotide_chain_representation& other)
        {
          return *this;
        }

    public:

      // - - - - - -
      // - - - - - -
      // - - - - - -

      ////! \fn void set_chain_type() 
      ////! \brief Set the linear chain type specifier Chain_type.
      ////! \param (none).
      ////! \return (none)
      inline void set_chain_type();

      // chr wrapper function for calculating a particular backbone dihedral angle
      // But I think it would be cleaner to write using get_backbone_dihedral(res, offset)
      //! \fn FT get_alpha_angle(const Residue& res) const 
      //! \brief Return the alpha angle associated to a residue.
      //! \param res A const ref to the residue in question.
      //! \return Return alpha value as float type
      inline FT get_alpha_angle(const Residue& res) const;

      //! \fn FT get_alpha_angle(unsigned resn) const 
      //! \brief Return the alpha angle associated to a residue.
      //! \param resn The residue sequence number of the residue in question
      //! \return Return alpha value as float type
      inline FT get_alpha_angle(unsigned resn) const; // ...to implement
 
      // - - - - - -
      // - - - - - -
      // - - - - - -

      //! @}
      //! \name Modifiers
      //! @{

    public:

 

    private:

      // todo chr: find_first_and_last_residues() +  rename m_first_residue and m_last_residue
      // then, these 2 functions will be generic
      

      //! \fn void find_N_and_C_terminal_residues()
      //! \brief Find the N and C terminal residues for later computations
      //inline void find_N_and_C_terminal_residues() {find_N_and_C_terminal_residues();}
      // chr? Unused so far in any SBL .hpp and .cpp files
      
      //! @}
      //! \name Iterators
      //! @{

    //private:
    public:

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

    };//end class T_Polynucleotide_chain_representation


	// chr Backbone attachment point (the equivalent of CA in an amino acid) is chosen as C4' which allows
	// following the sequence of atoms (C4', O4', C1', N[91] depending on purine or pyrimidine, ...)) that includes the "chi" torsion angle (which gives the base orientation)
	// defined in the IUPAC publication (Markley1998) 
	// chr Also, here the sidechain atom list starts with first non-backbone atom (ie, equivalent of CB in a amino acid)
	// chr TODO propagate these changes back to Polypeptide_chain_representation

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    const std::map<std::string, std::vector<std::string>> 
    T_Polynucleotide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::SIDE_CHAIN_ATOMS_REFERENCE_TABLE = {
      {"A", {"O4'", "C1'", "N9", "C4"}},
	  {"G", {"O4'", "C1'", "N9", "C4"}},
      {"C", {"O4'", "C1'", "N1", "C2"}},
      {"T", {"O4'", "C1'", "N1", "C2"}},
      {"U", {"O4'", "C1'", "N1", "C2"}},
    };
 
    
	// chr NOTE: The following map is declared and defined but not yet used in the SBL (25 Feb 2025)
	// chr Count heavy atoms in residue i - not in i+1 or i-1
	// chr Count includes 2 non-backbone phosphate oxygens and 1 ribonucleotide O2' (for deoxynucleotides (DNA) subtract one atom)
    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    const std::map<std::string, unsigned> 
    T_Polynucleotide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::RESIDUE_HEAVY_ATOM_SIZE_REFERENCE_TABLE = {
      {"A", 23},
      {"G", 24},
      {"C", 31},
      {"T", 32},
      {"U", 31},
    };


    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    class T_Polynucleotide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::Is_C2p
    {
    public:
      bool operator()(const Atom& a)const{return a.atom_name().compare("C2'") == 0;}
    };//end class Is_C2p


    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    class T_Polynucleotide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::Is_C3p
    {
    public:
      bool operator()(const Atom& a)const{return a.atom_name().compare("C3'") == 0;}
    };//end class Is_C3p


    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    class T_Polynucleotide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::Is_C4p
    {
    public:
      bool operator()(const Atom& a)const{return a.atom_name().compare("C4'") == 0;}
    };//end class Is_C4p


    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    class T_Polynucleotide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::Is_Alpha_angle
    {
    public:
      bool operator()(const Dihedral_angle& t)const{ return t.has_type(NT_alpha);}
    };


    // Chi
    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polynucleotide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Chi_iterator
    T_Polynucleotide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    chi_angles_begin(unsigned resn)
    {
      return Chi_iterator::make_begin(this, this->m_chain.get_residue(resn));
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polynucleotide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Chi_iterator
    T_Polynucleotide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    chi_angles_end(unsigned resn)
    {
      return Chi_iterator::make_end(this, this->m_chain.get_residue(resn));
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polynucleotide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Chi_iterator 
    T_Polynucleotide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    chi_angles_begin(Residue& res)
    {
      return Chi_iterator::make_begin(this, res);
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polynucleotide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Chi_iterator 
    T_Polynucleotide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    chi_angles_end(Residue& res)
    {
      return Chi_iterator::make_end(this, res);
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polynucleotide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Chi_const_iterator
    T_Polynucleotide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    chi_angles_begin(unsigned resn) const
    {
      return Chi_const_iterator::make_begin(this, this->m_chain.get_residue(resn));
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polynucleotide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Chi_const_iterator
    T_Polynucleotide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    chi_angles_end(unsigned resn) const
    {
      return Chi_const_iterator::make_end(this, this->m_chain.get_residue(resn));
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polynucleotide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Chi_const_iterator 
    T_Polynucleotide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    chi_angles_begin(Residue& res) const
    {
      return Chi_const_iterator::make_begin(this, res);
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polynucleotide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Chi_const_iterator 
    T_Polynucleotide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    chi_angles_end(Residue& res) const
    {
      return Chi_const_iterator::make_end(this, res);
    }

	// chr adds
    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    void
    T_Polynucleotide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    set_chain_type()
    {
      if(this->m_first_residue->residue_name().size() == 1) {this->m_chain_type = "RNA";}
      else if(this->m_first_residue->residue_name().size() == 2) {this->m_chain_type = "DNA";}
    }
 
    // chr add wrapper for Linear_polymer_rep for function get_backbone_dihedral(res, offset) which uses backbone_trace
    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polynucleotide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    FT
    T_Polynucleotide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    get_alpha_angle(const Residue& res) const
    {
      // First atom in dihedral "alpha" is at offset -1 in backbone_trace.
      return this->get_backbone_dihedral(res, -1);
    }
    
 
    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    class T_Polynucleotide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::Chi_iterator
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
    class T_Polynucleotide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::Chi_const_iterator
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
 
 
	//// chr The following function is not yet used in SBL 
    //template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    //bool
    //T_Polynucleotide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    //is_residue_heavy_atoms_embedded(const Residue& res) const
    //{
    //  unsigned residue_size = 1;
    //  for(Residue_atoms_const_iterator it = this->atoms_begin(res); it != this->atoms_end(res); it++){
    //    if (Is_Heavy()(*it))
    //      residue_size++;
    //  }

    //  return (residue_size == RESIDUE_HEAVY_ATOM_SIZE_REFERENCE_TABLE.at(res.residue_name()));
    //}

   
  }//end namespace CSB
}//end namespace SBL
