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
#include <SBL/CSB/Molecular_covalent_structure_builder_for_protein_chain.hpp>
#include <SBL/CSB/Disulfide_bonds_finder.hpp>
#include <SBL/CSB/Protein_representation.hpp>

#include <SBL/Models/Atom_with_hierarchical_info_and_annotations_traits.hpp>
#include <SBL/Models/Conformation_traits_vector.hpp>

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
    // TODO: There seems to be a design issue since one can provide different and incomptible Atom traits
    typedef SBL::CSB::T_Protein_representation<
        SBL::CSB::T_Polypeptide_chain_representation<
            SBL::Models::T_Atom_with_hierarchical_info_and_annotations_traits<>,
            SBL::CSB::T_Molecular_covalent_structure<
                SBL::CSB::T_Particle_info_for_proteins<
                    SBL::Models::T_Atom_with_hierarchical_info_and_annotations_traits<>>>,
        std::vector<double>>>
    Default_protein_representation;
    template <class Protein_representation_ = Default_protein_representation>
    class T_Protein_representation_loader : public Loader_base
    {
    public:
      typedef Protein_representation_ Protein_representation;
      typedef SBL::IO::T_Molecular_system_loader<typename Protein_representation_::Polypeptide_chain::Particle_traits::Molecular_system> Molecular_system_loader;

    private:
      typedef T_Protein_representation_loader<Protein_representation> Self;

      typedef typename Protein_representation_::Polypeptide_chain Polypeptide_chain;
      typedef typename Polypeptide_chain::Conformation_type Molecular_conformation;
      typedef SBL::Models::T_Conformation_traits<Molecular_conformation> Conformation_traits;
      typedef typename Polypeptide_chain::Molecular_covalent_structure Molecular_covalent_structure;
      typedef typename Polypeptide_chain::Particle_traits Particle_traits;
      typedef typename Particle_traits::Molecular_system Molecular_system;
      typedef SBL::CSB::T_Disulfide_bonds_finder<Particle_traits> Disulfide_bonds_finder;

      typedef typename Molecular_covalent_structure::Particle_info Particle_info;
      typedef SBL::CSB::T_Particle_info_traits<Particle_info> Particle_info_traits;
      typedef typename Particle_info_traits::Finder Particle_info_finder;

      typedef SBL::CSB::T_Molecular_covalent_structure_builder_for_protein_chain<Molecular_covalent_structure> Molecular_covalent_structure_builder;

    private:
      Molecular_system_loader m_molecular_system_loader;

      Molecular_covalent_structure_builder molecular_covalent_structure_builder;
      std::vector<std::vector<std::vector<Molecular_covalent_structure>>> m_molecular_covalent_structures;
      std::vector<std::vector<std::vector<Molecular_conformation>>> m_molecular_conformations;
      std::vector<Protein_representation> m_protein_representations;

    public:
      virtual boost::program_options::options_description add_options(void) const override;
      virtual bool check_options(std::string& message) const override;
      bool load(unsigned verbose, std::ostream& out) override;
      std::string get_name(void) const override;
      std::string get_output_prefix(void) const override;

      const std::vector<Protein_representation>& get_protein_representations(void) const;
      Molecular_system_loader& get_molecular_system_loader(void);

    private:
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
