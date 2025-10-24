#pragma once

#include <boost/iterator/filter_iterator.hpp>

#include <CGAL/Cartesian_d.h>

#include <SBL/CSB/Molecular_primitive_internal_coordinates.hpp>
#include <SBL/CSB/Molecular_covalent_structure.hpp>
#include <SBL/CSB/Particle_info_biomolecules.hpp>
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


    // Enum and map defining particular dihedral angles in nucleic acids
    enum Nucleic_acid_dihedral_angle {NT_alpha, NT_beta, NT_gamma, NT_delta, NT_epsilon, NT_zeta, NT_pyr, NT_pur};
    typedef std::map<Nucleic_acid_dihedral_angle, std::tuple<std::string,std::string,std::string,std::string>>  Nucleic_acid_dihedral_angles_map_type;


    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
        class T_Polynucleotide_chain_representation;


    /**
       \sbl_add_package_main_class{Nucleic_acid_representation, T_Polynucleotide_chain_representation,
       Representation of a single polynucleotide chain within a Nucleic Acid representation,
       \tparam ParticleTraits Traits class providing the particle type\, see package \sbl_ref_package{ParticleTraits}

       \tparam MolecularCovalentStructure Graph representation of a covalent structure.

       \tparam ConformationType Representation of a conformation as a point in dimension D\, where D is three times the number of particles in the conformation.

       }
    */

    template <class ParticleTraits,
              class MolecularCovalentStructure = SBL::CSB::T_Molecular_covalent_structure<SBL::CSB::T_Particle_info_biomolecules<ParticleTraits> >,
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
      class Is_P;
      class Is_C1p;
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

      //! Iterators through selected atoms within the polynucleotide chain (5' ==> 3')
      typedef boost::filter_iterator<Is_P, Atoms_iterator>               P_iterator;
      typedef boost::filter_iterator<Is_P, Atoms_const_iterator>         P_const_iterator;
      typedef boost::filter_iterator<Is_C4p, Atoms_iterator>             C4p_iterator;
      typedef boost::filter_iterator<Is_C4p, Atoms_const_iterator>       C4p_const_iterator;
      typedef boost::filter_iterator<Is_C1p, Atoms_iterator>             C1p_iterator;
      typedef boost::filter_iterator<Is_C1p, Atoms_const_iterator>       C1p_const_iterator;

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
      
      //! Iterator(s) through named backbone dihedral angles within the polypeptide chain (here alpha)
      typedef boost::filter_iterator<Is_Alpha_angle, Dihedral_angle_iterator>           Alpha_iterator;
      //! Iterator(s) through named backbone dihedral angles within the polypeptide chain (here alpha) (const)
      typedef boost::filter_iterator<Is_Alpha_angle, Dihedral_angle_const_iterator>     Alpha_const_iterator;

      //! To iterate on the chi dihedral angles of a residue
      class Chi_iterator;
      //! To iterate on the chi dihedral angles of a residue (const)
      class Chi_const_iterator;


      //! \name Attributes
      //! @{

      // Ordered list of atoms in side chains
      static const std::map<std::string, std::vector<std::string>> SIDE_CHAIN_ATOMS_REFERENCE_TABLE;

      static const std::map<std::string, unsigned> RESIDUE_HEAVY_ATOM_SIZE_REFERENCE_TABLE;

      // The backbone-dihedral index offset map created by the derived class
      //static std::map<std::string, int> da_offset_map;
      std::vector<std::string> da_backbone_names;
      std::map<std::string, int> da_backbone_offset_map;
      std::map<std::string, std::string> da_sidechain_ribose_name_map;
    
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
        this->m_backbone_trace_size = this->m_backbone_trace.size(); // chr assigns automatically

        //  da_map backbone entries could be added automatically using a (head-to-tail joined) backbone_trace
        Base::s_da_map =  {
          {NT_alpha,   std::make_tuple("O3'", "P",   "O5'", "C5'")},  // O3' here is in residue i-1
          {NT_beta,    std::make_tuple("P",   "O5'", "C5'", "C4'")},
          {NT_gamma,   std::make_tuple("O5'", "C5'", "C4'", "C3'")},
          {NT_delta,   std::make_tuple("C5'", "C4'", "C3'", "O3'")},
          {NT_epsilon, std::make_tuple("C4'", "C3'", "O3'",   "P")},  // here P is in residue i+1
          {NT_zeta,    std::make_tuple("C3'", "O3'",   "P", "O5'")},  // here P and O5' are in residue i+1
          //The following are the orientation dihedral "Chi" for pyrimidine/purine bases
          {NT_pyr,     std::make_tuple("O4'", "C1'",  "N1",  "C2")},  // same as Chi (pyrimidine base)
          {NT_pur,     std::make_tuple("O4'", "C1'",  "N9",  "C4")}   // same as Chi (purine base)
        };

        // Backbone names vector and corresponding offset map specifying backbone dihedrals.
        this->da_backbone_names = {"NT_alpha", "NT_beta", "NT_gamma", "NT_delta", "NT_epsilon", "NT_zeta"}; // Defines angle order
        this->da_backbone_offset_map =  {
          {"NT_alpha", -1},
          {"NT_beta", 0},
          {"NT_gamma", 1},
          {"NT_delta", 2},
          {"NT_epsilon", 3},
          {"NT_zeta", 4}
        };  // Offset in backbone_trace specifying first atom of backbone dihedral 4-tuple

         // Map to define ribose dihedral-angle names (Nu0, Nu1, ...) from default side-chain name (Chi1, Chi2, ...)
        this->da_sidechain_ribose_name_map =  {
          {"Chi1",  "Nu0"},
          {"Chi2",  "Nu1"},
          {"Chi3",  "Nu2"},
          {"Chi4",  "Nu3"},
          {"Chi5",  "Nu4"},
          {"Chi6",  "Nu0b"},
          {"Chi7",  "Chi"},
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
        this->m_backbone_trace_size = this->m_backbone_trace.size(); // chr assign automatically

        Base::s_da_map =  {
          {NT_alpha,   std::make_tuple("O3'", "P",   "O5'", "C5'")},  // O3' here is in residue i-1
          {NT_beta,    std::make_tuple("P",   "O5'", "C5'", "C4'")},
          {NT_gamma,   std::make_tuple("O5'", "C5'", "C4'", "C3'")},
          {NT_delta,   std::make_tuple("C5'", "C4'", "C3'", "O3'")},
          {NT_epsilon, std::make_tuple("C4'", "C3'", "O3'",   "P")},
          {NT_zeta,    std::make_tuple("C3'", "O3'",   "P", "O5'")},  // P and O5' here are in residue i+1
          //The following are the orientation dihedral "Chi" for pyrimidine/purine bases
          {NT_pyr,     std::make_tuple("O4'", "C1'",  "N1",  "C2")},
          {NT_pur,     std::make_tuple("O4'", "C1'",  "N9",  "C4")}
        };

        // Backbone names vector and corresponding offset map specifying backbone dihedrals.
        this->da_backbone_names = {"NT_alpha", "NT_beta", "NT_gamma", "NT_delta", "NT_epsilon", "NT_zeta"};
        this->da_backbone_offset_map =  {
          {"NT_alpha", -1},
          {"NT_beta", 0},
          {"NT_gamma", 1},
          {"NT_delta", 2},
          {"NT_epsilon", 3},
          {"NT_zeta", 4}
        };  // Offset in backbone_trace specifying first atom of backbone dihedral 4-tuple

        // Map to define ribose dihedral-angle name (Nu) from default side-chain name (Chi)
        this->da_sidechain_ribose_name_map =  {
          {"Chi1",  "Nu0"},
          {"Chi2",  "Nu1"},
          {"Chi3",  "Nu2"},
          {"Chi4",  "Nu3"},
          {"Chi5",  "Nu4"},
          {"Chi6",  "Nu0b"},
          {"Chi7",  "Chi"},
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

      //! \fn std::pair<bool, FT> get_alpha_angle(const Residue& res) const 
      //! \brief Return the alpha angle associated to a residue.
      //! \param res A const ref to the residue in question.
      //! \return Return alpha value as float type
      inline std::pair<bool, FT> get_alpha_angle(const Residue& res) const;

      //! \fn std::pair<bool, FT> get_alpha_angle(unsigned resn) const 
      //! \brief Return the alpha angle associated to a residue.
      //! \param resn The residue sequence number of the residue in question
      //! \return Return alpha value as float type
      inline std::pair<bool, FT> get_alpha_angle(unsigned resn) const;

      //! \fn std::pair<bool, FT> get_beta_angle(const Residue& res) const 
      //! \brief Return the beta angle associated to a residue.
      //! \param res A const ref to the residue in question.
      //! \return Return beta value as float type
      inline std::pair<bool, FT> get_beta_angle(const Residue& res) const;

      //! \fn std::pair<bool, FT> get_beta_angle(unsigned resn) const 
      //! \brief Return the beta angle associated to a residue.
      //! \param resn The residue sequence number of the residue in question
      //! \return Return beta value as float type
      inline std::pair<bool, FT> get_beta_angle(unsigned resn) const;
 
      // - - - - - -
      // - - - - - - add dedicated functions for other desired backbone torsions as desired
      // - - - - - -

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
      //inline void find_N_and_C_terminal_residues() {find_N_and_C_terminal_residues();}
      // chr? Unused so far in any SBL .hpp and .cpp files
      
      //! @}
      //! \name Iterators
      //! @{

    //private:
    public:

      //! \fn C4p_iterator c4ps_begin()
      //! \brief For iterating on the c4ps of the NA chain.
      //! \return Return the begin iterator for the c4ps.
      inline C4p_iterator c4ps_begin();

      //! \fn C4p_iterator c4ps_end()
      //! \brief For iterating on the c4ps of the NA chain.
      //! \return Return the end iterator for the c4ps.
      inline C4p_iterator c4ps_end();

      //! \fn C4p_const_iterator c4ps_begin() const
      //! \brief For iterating on the c4ps of the NA chain.
      //! \return Return the begin iterator for the c4ps.
      inline C4p_const_iterator c4ps_begin() const;

      //! \fn C4p_const_iterator c4ps_end() const
      //! \brief For iterating on the c4ps of the NA chain.
      //! \return Return the end iterator for the c4ps.
      inline C4p_const_iterator c4ps_end() const;


      // Named backbone dihedral-angle iterators (example for alpha)

      //! \fn Alpha_iterator alpha_angles_begin() 
      //! \brief For iterating on the alpha angles of the NA chain.
      //! \return Return the begin iterator for the alpha angles.
      inline Alpha_iterator alpha_angles_begin();

      //! \fn Alpha_iterator alpha_angles_end()
      //! \brief For iterating on the alpha angles of the NA chain.
      //! \return Return the end iterator for the alpha angles.
      inline Alpha_iterator alpha_angles_end();

      //! \fn Alpha_const_iterator alpha_angles_begin() const
      //! \brief For iterating on the alpha angles of the NA chain.
      //! \return Return the begin iterator for the alpha angles.
      inline Alpha_const_iterator alpha_angles_begin() const;

      //! \fn Alpha_const_iterator alpha_angles_end() const
      //! \brief For iterating on the alpha angles of the NA chain.
      //! \return Return the end iterator for the alpha angles.
      inline Alpha_const_iterator alpha_angles_end() const;


      // Chi iterators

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


    // chr Side chain definition for nucleotide base
    // Backbone attachment point (the equivalent of CA in an amino acid) is chosen as C4'.
    // This allows following the atom sequence {C4', O4', C1', ... , in a path that traverses
    // all ribose dihedrals from \nu_0 through \nu_4 and finishes with \nu_0^\circle
    // and the \chi torsion angle (base orientation), with all but \nu_0^\circle defined
    // in the IUPAC publication (Markley1998).
    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    const std::map<std::string, std::vector<std::string>> 
    T_Polynucleotide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::SIDE_CHAIN_ATOMS_REFERENCE_TABLE = {
      {"A", {"C4'", "O4'", "C1'", "C2'", "C3'", "C4'", "O4'", "C1'", "N9", "C4"}},
      {"G", {"C4'", "O4'", "C1'", "C2'", "C3'", "C4'", "O4'", "C1'", "N9", "C4"}},
      {"C", {"C4'", "O4'", "C1'", "C2'", "C3'", "C4'", "O4'", "C1'", "N1", "C2"}},
      {"T", {"C4'", "O4'", "C1'", "C2'", "C3'", "C4'", "O4'", "C1'", "N1", "C2"}},
      {"U", {"C4'", "O4'", "C1'", "C2'", "C3'", "C4'", "O4'", "C1'", "N1", "C2"}},
    };
    
	// chr NOTE: The following map is declared and defined but not yet used in the SBL (25 Feb 2025)
	// chr Count heavy atoms in residue i - not in i+1 or i-1
	// chr Count includes 2 non-backbone phosphate oxygens and 1 ribonucleotide O2' (for deoxynucleotides (DNA) subtract one atom)
    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    const std::map<std::string, unsigned> 
    T_Polynucleotide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::RESIDUE_HEAVY_ATOM_SIZE_REFERENCE_TABLE = {
      {"A", 19}, // 9 + 10
      {"G", 20}, // 9 + 11
      {"C", 17},  // 9 + 8
      {"T", 18},  // 9 + 9
      {"U", 17},  // 9 + 8
    }; // chr TODO Verify these counts


    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    class T_Polynucleotide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::Is_P
    {
    public:
      bool operator()(const Atom& a)const{return a.atom_name().compare("P") == 0;}
    };//end class Is_P


    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    class T_Polynucleotide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::Is_C1p
    {
    public:
      bool operator()(const Atom& a)const{return a.atom_name().compare("C1'") == 0;}
    };//end class Is_C1p


    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    class T_Polynucleotide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::Is_C4p
    {
    public:
      bool operator()(const Atom& a)const{return a.atom_name().compare("C4'") == 0;}
    };//end class Is_C4p


    // Backbone dihedral angles
    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    class T_Polynucleotide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::Is_Alpha_angle
    {
    public:
      bool operator()(const Dihedral_angle& t)const{ return t.has_type(NT_alpha);}
    };


    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polynucleotide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    C4p_iterator
    T_Polynucleotide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    c4ps_begin()
    {
      return C4p_iterator(Is_C4p(), this->atoms_begin(), this->atoms_end());
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polynucleotide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    C4p_iterator
    T_Polynucleotide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    c4ps_end()
    {
      return C4p_iterator(Is_C4p(), this->atoms_end(), this->atoms_end());
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polynucleotide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    C4p_const_iterator
    T_Polynucleotide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    c4ps_begin() const
    {
      return C4p_const_iterator(Is_C4p(), this->atoms_begin(), this->atoms_end());
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polynucleotide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    C4p_const_iterator
    T_Polynucleotide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    c4ps_end() const
    {
      return C4p_const_iterator(Is_C4p(), this->atoms_end(), this->atoms_end());
    };

    // Backbone dihedral angles (Only NT_alpha for now)

    // Alpha
    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polynucleotide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Alpha_iterator
    T_Polynucleotide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    alpha_angles_begin()
    {
      return Alpha_iterator(Is_Alpha_angle(), this->dihedral_angles_begin(), this->dihedral_angles_end());
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polynucleotide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Alpha_iterator
    T_Polynucleotide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    alpha_angles_end()
    {
      return Alpha_iterator(Is_Alpha_angle(), this->dihedral_angles_end(), this->dihedral_angles_end());
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polynucleotide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Alpha_const_iterator
    T_Polynucleotide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    alpha_angles_begin() const
    {
      return Alpha_const_iterator(Is_Alpha_angle(), this->dihedral_angles_begin(), this->dihedral_angles_end());
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polynucleotide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Alpha_const_iterator
    T_Polynucleotide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    alpha_angles_end() const
    {
      return Alpha_const_iterator(Is_Alpha_angle(), this->dihedral_angles_end(), this->dihedral_angles_end());
    }


    // Chi dihedral angles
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

    // Wrappers for get_backbone_torsion_angle to get specific torsion angles
    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    std::pair<bool, typename T_Polynucleotide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::FT>
    T_Polynucleotide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    get_alpha_angle(const Residue& res) const
    {
      return this->get_backbone_torsion_angle(-1, res);
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    std::pair<bool, typename T_Polynucleotide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::FT>
    T_Polynucleotide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    get_alpha_angle(unsigned resn) const
    {
      //There is only one chain
      return this->get_backbone_torsion_angle(-1, this->m_chain.get_residue(resn));
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    std::pair<bool, typename T_Polynucleotide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::FT>
    T_Polynucleotide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    get_beta_angle(const Residue& res) const
    {
      return this->get_backbone_torsion_angle(0, res);
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    std::pair<bool, typename T_Polynucleotide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::FT>
    T_Polynucleotide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    get_beta_angle(unsigned resn) const
    {
      //There is only one chain
      return this->get_backbone_torsion_angle(0, this->m_chain.get_residue(resn));
    }

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    class T_Polynucleotide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::Chi_iterator : public Base::Ordered_chain_iterator
    {
      typedef typename Base::Ordered_chain_iterator Base_iterator;

    private:

      Chi_iterator(Self* P, const std::vector<std::string>* atoms_list, const Atom* starting_atom, int chi_index)
        : Base_iterator(P, atoms_list, starting_atom, chi_index)
      {}

      // chr generalize the name 'find_N_atom' to 'find_root_atom' for the trace (atom names list)
      static const Atom* find_root_atom(const Residue& residue){
        typename Residue::Atoms_const_iterator it = residue.atoms_begin();	
        for (; it != residue.atoms_end() && (*it).atom_name().compare("C4'") != 0; it++){}// locate start atom

        //assert(it != residue.atoms_end());

        return &(*it);
      }

    public:

      static Chi_iterator make_begin(Self* P, const Residue& residue){
        const Atom* starting_atom = find_root_atom(residue);
        const std::vector<std::string>* atoms_list = &SIDE_CHAIN_ATOMS_REFERENCE_TABLE.at(residue.residue_name());

        return Chi_iterator(P, atoms_list, starting_atom, 0);
      }

      static Chi_iterator make_end(Self* P, const Residue& residue){
        const Atom* starting_atom = find_root_atom(residue);
        const std::vector<std::string>* atoms_list = &SIDE_CHAIN_ATOMS_REFERENCE_TABLE.at(residue.residue_name());

        return Chi_iterator(P, atoms_list, starting_atom, atoms_list->size() - 3);
      }
    };//end class Chi_iterator
 

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    class T_Polynucleotide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::Chi_const_iterator : public Base::Ordered_chain_iterator
    {
      typedef typename Base::Ordered_chain_iterator Base_iterator;

    private:

      Chi_const_iterator(const Self* P, const std::vector<std::string>* atoms_list, const Atom* starting_atom, int chi_index)
        : Base_iterator(P, atoms_list, starting_atom, chi_index)
      {}

      static const Atom* find_root_atom(const Residue& residue){
        typename Residue::Atoms_const_iterator it = residue.atoms_begin();	
        for (; it != residue.atoms_end() && (*it).atom_name().compare("C4'") != 0; it++){}// locate start atom

        assert(it != residue.atoms_end());
        return &(*it);
      }

    public:

      static Chi_const_iterator make_begin(const Self* P, const Residue& residue){
        const Atom* starting_atom = find_root_atom(residue);
        const std::vector<std::string>* atoms_list = &SIDE_CHAIN_ATOMS_REFERENCE_TABLE.at(residue.residue_name());

        return Chi_const_iterator(P, atoms_list, starting_atom, 0);
      }

      static Chi_const_iterator make_end(const Self* P, const Residue& residue){
        const Atom* starting_atom = find_root_atom(residue);
        const std::vector<std::string>* atoms_list = &SIDE_CHAIN_ATOMS_REFERENCE_TABLE.at(residue.residue_name());

        return Chi_const_iterator(P, atoms_list, starting_atom, atoms_list->size() - 3);
      }
    };//end class Chi_const_iterator
 



    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    bool
    T_Polynucleotide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    is_residue_heavy_atoms_embedded(const Residue& res) const
    {
      unsigned residue_size = 1;

      for(Residue_atoms_const_iterator it = this->atoms_begin(res); it != this->atoms_end(res); it++){
        if (Is_Heavy()(*it))
          residue_size++;
      }

      return (residue_size == RESIDUE_HEAVY_ATOM_SIZE_REFERENCE_TABLE.at(res.residue_name()));
    }




    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    void
    T_Polynucleotide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    set_chain_type()
    {
      if(this->m_first_residue->residue_name().size() == 1) {this->m_chain_type = "RNA";}
      else if(this->m_first_residue->residue_name().size() == 2) {this->m_chain_type = "DNA";}
    }
   
  }//end namespace CSB
}//end namespace SBL
