#pragma once

/** \file Protein_representation_loader.hpp
    \brief Loader for proteins from PDB files.
    \author Frederic Cazals and Tom Dreyfus and Romain Tetley
    \details
    <b>Namespace</b>: IO\n
    <b>Dependency level</b>: 0\n
    <b>Dependency list</b>: None\n
    <b>External Dependency list</b> : None\n
*/

#include <iostream>
#include <regex>

#include <boost/filesystem.hpp>

#include <SBL/CSB/Molecular_covalent_structure.hpp>
#include <SBL/CSB/Particle_info_for_proteins.hpp>
#include <SBL/CSB/Molecular_covalent_structure_builder_for_proteins.hpp>
#include <SBL/CSB/Disulfide_bonds_finder.hpp>
#include <SBL/CSB/Protein_representation.hpp>

#include <SBL/Models/Atom_with_hierarchical_info_traits.hpp>

#include <SBL/IO/Molecular_covalent_structure_loader.h>

namespace SBL {
  namespace IO {
    /**
       \sbl_add_package_main_class{Protein_representation,T_Protein_representation_loader,
       Loader for proteins from PDB files using SBL,
       \tparam ProteinRepresentation A model of SBL::CSB::T_Protein_representation
       \tparam MolecularCovalentStructureBuilder Builder of the covalent structure.
       }
    */
  typedef ParticleTraits                                                                                     Particle_traits;

  typedef typename Particle_traits::Molecular_system                                                         Molecular_system;
SBL::CSB::T_Particle_info_for_proteins<SBL::Models::T_Atom_with_hierarchical_info_traits<CGAL::Exact_predicates_inexact_constructions_kernel,SBL::Default_system_items>>
  typedef SBL::CSB::T_Particle_info_for_proteins<Particle_traits>                                            Particle_info;

  typedef SBL::CSB::T_Particle_info_traits<Particle_info>                                                    Particle_info_traits;

  typedef SBL::CSB::T_Molecular_covalent_structure<Particle_info>                                            Covalent_structure;

  typedef SBL::CSB::T_Molecular_covalent_structure_builder_for_proteins<Covalent_structure>                  Covalent_structure_builder;

  typedef std::vector<double>                                                                                Conformation;

  typedef SBL::CSB::T_Polypeptide_chain_representation <Particle_traits, Covalent_structure, Conformation>   Polypeptide_chain_representation;

  typedef SBL::CSB::T_Protein_representation<Polypeptide_chain_representation>                               Protein_representation;
    
    template <class Protein_representation_, class Molecular_covalent_structure_builder_ = Default_molecular_covalent_structure_builder>
    class T_Protein_representation_loader :
      public T_Molecular_covalent_structure_loader<Molecular_covalent_structure_builder_>
    {
    public:
      typedef Protein_representation_ Protein_representation;
      typedef Molecular_covalent_structure_builder_ Molecular_covalent_structure_builder;

    private:
      typedef typename Protein_representation::Polypeptide_chain::Particle_traits::Molecular_system Molecular_system;
      typedef T_Protein_representation_loader<Protein_representation, Molecular_covalent_structure_builder> Self;
      typedef T_Molecular_covalent_structure_loader<Molecular_covalent_structure_builder> Base;
      typedef T_Molecular_system_loader<Molecular_system> BBase;


      typedef typename Protein_representation_::Polypeptide_chain Polypeptide_chain;

      typedef typename Polypeptide_chain::Conformation_type Conformation;
      typedef SBL::Models::T_Conformation_traits<Conformation> Conformation_traits;

      typedef typename Polypeptide_chain::Molecular_covalent_structure Molecular_covalent_structure;
      typedef typename Polypeptide_chain::Particle_traits Particle_traits;
      typedef SBL::CSB::T_Disulfide_bonds_finder<Particle_traits> Disulfide_bonds_finder;

      typedef typename Molecular_covalent_structure::Particle_info Particle_info;
      typedef SBL::CSB::T_Particle_info_traits<Particle_info> Particle_info_traits;
      typedef typename Particle_info_traits::Finder Particle_info_finder;

    private:
      std::vector<Protein_representation> m_proteins;
      std::vector<std::vector<Conformation>> m_conformations;

    public:
      inline bool check_options(std::string& message)const;
      inline bool load(unsigned verbose, std::ostream& out);
      inline std::string get_output_prefix(void) const;
      inline std::string get_name(void) const;
      
    private:
      bool load_covalent_structures(unsigned verbose, std::ostream& out);
      bool load_conformations(unsigned verbose, std::ostream& out);
      bool load_protein_representations(unsigned verbose, std::ostream& out);

      inline int make_covalent_structure_conformation_mapping(typename Molecular_system::Model& model, Molecular_covalent_structure& structure);
      inline void add_water(typename Molecular_system::Model& model, Molecular_covalent_structure& structure, const Molecular_covalent_structure_builder& builder, int index);
      template <class OutputIterator>
      inline OutputIterator gather_missing_residues(typename Molecular_system::Model& model, OutputIterator out)const;

      inline void statistics(std::ostream& out);
      //! @}
    }; // class T_Protein_representation_loader
  } // namespace IO
} // namespace SBL

#include "Protein_representation_loader.hpp"
