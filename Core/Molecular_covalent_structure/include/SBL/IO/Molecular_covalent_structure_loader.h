#pragma once

/** \file Molecular_covalent_structure_loader.hpp
   \brief Loader for covalent structures from PDB files.
   \author Frederic Cazals and Tom Dreyfus
   \details
   <b>Namespace</b>: IO\n
   <b>Dependency level</b>: 0\n
   <b>Dependency list</b>: None\n
   <b>External Dependency list</b> : None\n
*/

#include <boost/filesystem.hpp>

#include <SBL/CSB/Molecular_covalent_structure.hpp>
#include <SBL/CSB/Particle_info_for_proteins.hpp>
#include <SBL/CSB/Molecular_covalent_structure_builder_for_proteins.hpp>
#include <SBL/CSB/Disulfide_bonds_finder.hpp>

#include <SBL/CSB/CGAL/EPIC_kernel_with_atom.h>

#include <SBL/IO/Molecular_systemLoader.h>

#include <SBL/Models/Atom_with_hierarchical_info_traits.hpp>

namespace SBL {
  namespace IO {
    /**
       \sbl_add_package_main_class{Molecular_covalent_structure, T_Molecular_covalent_structure_loader_from_PDB,
       Loader for covalent structures from PDB files using ESBTL,

       Loader for covalent structures from PDB files using ESBTL; For now\, it loads everything except heteroatoms and water molecules.

       \tparam ParticleTraits Traits class providing the particle type

       \tparam MolecularCovalentStructure Graph representation of a covalent structure.

       \tparam MolecularCovalentStructureBuilder Builder of the covalent structure.
       }
    */
    //TODO: remove the MolecularCovalentStructure and Particle traits ?
    // they are "compulsory" in the MolecularCovalentStructureBuilder...
    template <class ParticleTraits, class MolecularCovalentStructure = SBL::CSB::T_Molecular_covalent_structure<SBL::CSB::T_Particle_info_for_proteins<ParticleTraits> >, class MolecularCovalentStructureBuilder = SBL::CSB::T_Molecular_covalent_structure_builder_for_proteins<MolecularCovalentStructure>>
    class T_Molecular_covalent_structure_loader : public IO::Molecular_system_loader<typename Particle_traits::Molecular_system>
    {
    public:

      typedef T_Molecular_covalent_structure_loader <ParticleTraits, MolecularCovalentStructure, MolecularCovalentStructureBuilder> Self;

      typedef IO::Molecular_system_loader<typename ProteinRepresentation::Polypeptide_chain::Particle_traits::Molecular_system> Base;

      // TODO: type is given by the molecular system, no ?
      //! Representation of the number type
      typedef typename SBL::EPIC_kernel_with_atom::FT             FT;

    private:

      typedef typename ParticleTraits::Molecular_system               Molecular_system;

      typedef typename MolecularCovalentStructure::Particle_info      Particle_info;

      typedef SBL::CSB::T_Particle_info_traits<Particle_info>         Particle_info_traits;

      //XRT: To replace the particle traits from below, see this with Tom
      typedef typename Particle_info_traits::Particle_traits          Particle_traits;

      typedef typename Particle_info_traits::Finder                   Particle_info_finder;

      typedef SBL::CSB::T_Disulfide_bonds_finder<ParticleTraits>      Disulfide_bonds_finder;

    private:

      static bool                                        s_allow_incomplete_chains;
      static unsigned                                    s_coarse_level;
      static double                                      s_max_bond_distance;
      static bool                                        s_without_disulfide_bonds;

      std::vector<std::vector<MolecularCovalentStructure>> m_structures;
      std::vector<unsigned>                                m_number_of_ss_bonds;
      std::vector<unsigned>                                m_tot_number_of_ss_bonds;
      Particle_info_finder                                 m_info_finder;

    public:

      inline boost::program_options::options_description add_options(void)const;

      //! Set the coarse level.
      static inline void set_coarse_level(unsigned coarse_level);

      //! Set the maximal bond distance between the C of a residue and the N of its next residue.
      static inline void set_max_bond_distance(double max_bond_distance);

      //! Set the load incomplete residues tag.
      static inline void set_allow_incomplete_chains(bool with_incomplete_chains);

      //! Set the without disulfide bonds tag.
      static inline void set_without_disulfide_bonds(bool without_ss);

      //! @}
      //! \name Access
      //! @{

    public:

      //! Number of loaded covalent structures.
      inline unsigned get_number_of_loaded_covalent_structures(void)const;

      //! ith covalent structure (const).
      inline const MolecularCovalentStructure& get_covalent_structure(unsigned i)const;

      //! ith covalent structure.
      inline MolecularCovalentStructure& get_covalent_structure(unsigned i);

      //! @}
      //! \name Requirements
      //! @{

    public:

      inline bool load(unsigned verbose = false, std::ostream& out = std::cout);

      inline std::string get_output_prefix(void)const;

      inline std::string get_name(void)const;

      inline bool check_options(std::string& message)const;

      //! @}
      //! \name Internal
      //! @{

    private:

      inline int make_covalent_structure_conformation_mapping(const typename Molecular_system::Model& model, MolecularCovalentStructure& structure);

      inline void add_water(typename Molecular_system::Model& model, MolecularCovalentStructure& structure, const MolecularCovalentStructureBuilder& builder, int index);

      inline std::string get_output_prefix_from_pdb(const std::string& file_name)const;

      inline bool check_options(const std::string& file_name, std::string& message)const;

      inline bool load_covalent_structure_from_pdb(const std::string& pdb_file_name);

      inline void statistics(std::ostream& out);

      template <class OutputIterator>
      inline OutputIterator gather_missing_residues(const typename Molecular_system::Model& model, OutputIterator out)const;

      //! @}

    };//end class T_Molecular_covalent_structure_loader
  } // namespace IO
} // namespace SBL

#include "Molecular_covalent_structure_loader.hpp"

#endif
