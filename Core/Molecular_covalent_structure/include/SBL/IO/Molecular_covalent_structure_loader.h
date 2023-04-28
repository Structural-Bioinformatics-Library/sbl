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

#include <SBL/Models/Atom_with_hierarchical_info_traits.hpp>

#include <SBL/IO/Molecular_system_loader.h>

#include <SBL/CSB/macros.h>

namespace SBL {
    namespace IO {
    /**
       \sbl_add_package_main_class{Molecular_covalent_structure, T_Molecular_covalent_structure_loader_from_PDB,
       Loader for covalent structures from PDB files using SBL,

       Loader for covalent structures from PDB files using SBL; For now\, it loads everything except heteroatoms and water molecules.

       \tparam MolecularCovalentStructureBuilder Builder of the covalent structure.
       }
    */
    typedef SBL::CSB::T_Molecular_covalent_structure_builder_for_proteins<
        SBL::CSB::T_Molecular_covalent_structure<
            SBL::CSB::T_Particle_info_for_proteins<
                SBL::Models::T_Atom_with_hierarchical_info_traits<
                    CGAL::Exact_predicates_inexact_constructions_kernel,
                    SBL::CSB::Default_system_items>>>>
    Default_molecular_covalent_structure_builder;

    template <class Molecular_covalent_structure_builder_ = Default_molecular_covalent_structure_builder>
    class T_Molecular_covalent_structure_loader : public T_Molecular_system_loader<typename Molecular_covalent_structure_builder_::Molecular_covalent_structure::Particle_info::Particle_traits::Molecular_system>
    {
    public:
      typedef Molecular_covalent_structure_builder_ Molecular_covalent_structure_builder;

    private:
      typedef typename Molecular_covalent_structure_builder_::Molecular_covalent_structure::Particle_info::Particle_traits Particle_traits;
      typedef typename Particle_traits::Molecular_system Molecular_system;
      typedef T_Molecular_covalent_structure_loader<Molecular_covalent_structure_builder> Self;
      typedef  T_Molecular_system_loader<Molecular_system> Base;

      typedef typename Particle_traits::FT FT;
      typedef typename Molecular_covalent_structure_builder::Molecular_covalent_structure Molecular_covalent_structure;
      typedef typename Molecular_covalent_structure::Particle_info Particle_info;
      typedef SBL::CSB::T_Particle_info_traits<Particle_info> Particle_info_traits;
      typedef typename Particle_info_traits::Finder Particle_info_finder;
      typedef SBL::CSB::T_Disulfide_bonds_finder<Particle_traits> Disulfide_bonds_finder;

    public:
      SET_AND_GET_STATIC(allow_incomplete_chains, bool);
      SET_AND_GET_STATIC(coarse_level, unsigned);
      SET_AND_GET_STATIC(max_bond_distance, double);
      SET_AND_GET_STATIC(without_disulfide_bonds, bool);

    public:
      virtual boost::program_options::options_description add_options(void) const override;
      virtual bool check_options(std::string& message) const override;
      bool load(unsigned verbose = false, std::ostream& out = std::cout) override;
      std::string get_name(void)const override;
      std::string get_output_prefix(void)const override;

      const std::vector<std::vector<Molecular_covalent_structure>>& get_molecular_covalent_structures(void) const;

      inline void statistics(std::ostream& out);

    protected:
      void load_molecular_covalent_structures(void);

    private:
      inline int make_covalent_structure_conformation_mapping(const typename Molecular_system::Model& model, Molecular_covalent_structure& structure);
      inline void add_water(typename Molecular_system::Model& model, Molecular_covalent_structure& structure, const Molecular_covalent_structure_builder& builder, int index);

      template <class OutputIterator>
      inline OutputIterator gather_missing_residues(const typename Molecular_system::Model& model, OutputIterator out)const;

    protected:
      DECLARE_STATIC(allow_incomplete_chains, bool);
      DECLARE_STATIC(coarse_level, unsigned);
      DECLARE_STATIC(max_bond_distance, double);
      DECLARE_STATIC(without_disulfide_bonds, bool);

      std::vector<unsigned> m_number_of_ss_bonds;
      std::vector<unsigned> m_tot_number_of_ss_bonds;
      Particle_info_finder  m_info_finder;

      std::vector<std::vector<Molecular_covalent_structure>> m_molecular_covalent_structures;

      //! @}

    };//end class T_Molecular_covalent_structure_loader
  } // namespace IO
} // namespace SBL

#include "Molecular_covalent_structure_loader.hpp"
