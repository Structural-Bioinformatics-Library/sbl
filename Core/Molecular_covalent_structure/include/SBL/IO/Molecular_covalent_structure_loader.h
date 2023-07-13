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

    typedef SBL::CSB::T_Molecular_covalent_structure_builder_for_proteins<
        SBL::CSB::T_Molecular_covalent_structure<
            SBL::CSB::T_Particle_info_for_proteins<
                SBL::Models::T_Atom_with_hierarchical_info_traits<
                    CGAL::Exact_predicates_inexact_constructions_kernel,
                    SBL::CSB::Default_system_items>>>>
    Default_molecular_covalent_structure_builder;

      // TODO : SEQRES ou Sequence donnée par les atomes si complète ou problème
      // TODO : Quelles sont les atoms auxquels on peut accéder ?
      // TODO :   Soit pas dans le PDB parce que les atomes n'y sont pas
      // TODO :   Soit parce qu'ils ont été filtrés
      //
      /*!
        \sbl_add_package_main_class{Molecular_covalent_structure,
        \class T_Molecular_covalent_structure_loader,
        \brief Loader for covalent structures from PDB files using SBL,
        \details Loader for covalent structures from PDB files using SBL; For now\, it loads everything except heteroatoms and water molecules.
        \tparam MolecularCovalentStructureBuilder Builder of the covalent structure.
        }
      */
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
      /*!
       * \copydoc SBL::Modules::T_Module_option_description::add_options
       * @brief Adds options specific to the "Covalent structures loader" to the option parser and also as command line arguments.
       */
      virtual boost::program_options::options_description add_options(void) override;
      /*!
       * \copydoc SBL::Modules::T_Module_option_description::check_options
       */
      virtual bool check_options(std::string& message) const override;
      /*!
       * \copydoc SBL::IO::Loader_base::load
       * This function loads the molecular covalent structures based on the specified options.
       */
      bool load(unsigned verbose = false, std::ostream& out = std::cout) override;
      /*!
       * \copydoc SBL::IO::Loader_base::get_name
       */
      std::string get_name(void)const override;
      /*!
       * \copydoc SBL::Modules::T_Module_option_description::get_output_prefix
       */
      std::string get_output_prefix(void)const override;
      /*!
       * @brief Retrieves the molecular covalent structures loaded from the PDB / mmCIF file(s).
       * This function returns a constant reference to the vector containing the molecular covalent structures loaded from the PDB / mmCIF file(s).
       * @return A constant reference to the vector of molecular covalent structures
       */
      const std::vector<std::vector<Molecular_covalent_structure>>& get_molecular_covalent_structures(void) const;
      /*!
       * @brief Prints statistics about the loaded PDB files.
       * This function prints statistics about the loaded covalent structures.
       * @param out The output stream to which the statistics will be printed.
       */
      inline void statistics(std::ostream& out);

    public:
      SET_AND_GET_STATIC(allow_incomplete_chains, bool);
      SET_AND_GET_STATIC(coarse_level, unsigned);
      SET_AND_GET_STATIC(max_bond_distance, double);
      SET_AND_GET_STATIC(without_disulfide_bonds, bool);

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
    template <class Molecular_covalent_structure_builder_>
    unsigned T_Molecular_covalent_structure_loader<Molecular_covalent_structure_builder_>::s_coarse_level = 0;

    template <class Molecular_covalent_structure_builder_>
    double T_Molecular_covalent_structure_loader<Molecular_covalent_structure_builder_>::s_max_bond_distance = 3;

    template <class Molecular_covalent_structure_builder_>
    bool T_Molecular_covalent_structure_loader<Molecular_covalent_structure_builder_>::s_allow_incomplete_chains = false;

    template <class Molecular_covalent_structure_builder_>
    bool T_Molecular_covalent_structure_loader<Molecular_covalent_structure_builder_>::s_without_disulfide_bonds = false;

    template <class Molecular_covalent_structure_builder_>
    boost::program_options::options_description
    T_Molecular_covalent_structure_loader<Molecular_covalent_structure_builder_>::
    add_options(void) {
      auto base_options = Base::add_options();

      boost::program_options::options_description options("Covalent structures loader");
      options.add_options()
          ("coarse-level",
              boost::program_options::value<unsigned>(&Self::s_coarse_level)->default_value(0),
              "coarse level (0 : none, 1 : heavy atoms, 2 : residues)")
          ("max-bond-distance",
              boost::program_options::value<double>(&Self::s_max_bond_distance)->default_value(3),
              "Maximal bond distance between C of a residue and N of the next residue (3 Angstrom by default)")
          ("no-ss-bonds",
              boost::program_options::value<bool>(&Self::s_without_disulfide_bonds)->default_value(false)->implicit_value(true),
              "does not perform disulfide bonds calculations")
          ("allow-incomplete-chains",
              boost::program_options::value<bool>(&Self::s_allow_incomplete_chains)->default_value(false)->implicit_value(true),
              "Allows to load residues even if there are missing ones");

      base_options.add(options);

      return base_options;
    }

    template <class Molecular_covalent_structure_builder_>
    int
    T_Molecular_covalent_structure_loader<Molecular_covalent_structure_builder_>::
    make_covalent_structure_conformation_mapping(const typename Molecular_system::Model& model, Molecular_covalent_structure& structure) {
      //First initializes all mapping to -1:
      for(unsigned i = 0; i < structure.get_number_of_particles(); i++) {
        structure.set_particle_position(i, -1);
      }

      //Second, for each particle in the model, find the corresponding
      //vertex, and set it to its index in the model, i.e its order of
      //appearence in the PDB file. We need to sort the atoms by their
      //atomic_serial_number :
      std::map<int, const typename Molecular_system::Atom*> index_to_atom;
      for(typename Molecular_system::Model::Atoms_const_iterator it = model.atoms_begin();  it != model.atoms_end(); it++) {
        index_to_atom.insert(std::make_pair(it->atom_serial_number(), &*it));
      }

      int i = 0;
      for(typename std::map<int, const typename Molecular_system::Atom*> ::const_iterator it = index_to_atom.begin(); it != index_to_atom.end(); it++, i++) {
        //Find the atom in the structure.
        std::pair<bool, typename Molecular_covalent_structure::Particle_rep> p = this->m_info_finder(structure, it->second->residue().chain().chain_identifier(), it->second->residue().residue_sequence_number(), it->second->residue().insertion_code(), it->second->atom_name());
        //Set its index.
        if(p.first) {
          structure.set_particle_position(p.second, i);
        }
      }
      if(Self::s_without_disulfide_bonds) {
        return i;
      }

      //Finally add disulfide bonds
      Disulfide_bonds_finder finder;
      finder.add_residues(model.residues_begin(), model.residues_end());
      finder.find_disulfide_bonds();
      this->m_tot_number_of_ss_bonds.push_back(finder.get_disulfide_bonds().size());
      this->m_number_of_ss_bonds.push_back(0);

      for(unsigned i = 0; i < finder.get_disulfide_bonds().size(); i++) {
        const  typename Disulfide_bonds_finder::Disulfide_bond& bond = finder.get_disulfide_bonds()[i];
        std::pair<bool, typename Molecular_covalent_structure::Particle_rep> p1 = this->m_info_finder(structure, bond.cys_one.chain, bond.cys_one.resid, bond.cys_one.inscode, "SG");
        std::pair<bool, typename Molecular_covalent_structure::Particle_rep> p2 = this->m_info_finder(structure, bond.cys_two.chain, bond.cys_two.resid, bond.cys_two.inscode, "SG");

        if(p1.first && p2.first) {
          structure.add_bond(p1.second, p2.second);
          this->m_number_of_ss_bonds.back()++;
        }
      }

      return i;
    }

    template <class Molecular_covalent_structure_builder_>
    void
    T_Molecular_covalent_structure_loader<Molecular_covalent_structure_builder_>::
    add_water(typename Molecular_system::Model& model, Molecular_covalent_structure& structure, const Molecular_covalent_structure_builder_& builder, int index) {
      for(typename Molecular_system::Model::Residues_iterator it = model.residues_begin(); it != model.residues_end(); it++) {
        if(it->residue_name() == "HOH") {
          typename Molecular_covalent_structure::Particle_rep o = builder.add_water(*it, structure);
          structure.set_particle_position(o, index);
          index++;
        }
      }
    }

    template <class Molecular_covalent_structure_builder_>
    std::string
    T_Molecular_covalent_structure_loader<Molecular_covalent_structure_builder_>::
    get_output_prefix(void) const {
      std::ostringstream prefix_oss;

      //TODO: fix all the get_outputs by getting info from parents
      // names of pdb files
      //for(unsigned i = 0; i < Self::s_pdb_file_names.size(); i++) prefix_oss << this->get_output_prefix_from_pdb(Self::s_pdb_file_names[i]);
      // xfc: adding chains spec in output prefix
      //for(unsigned i = 0; i < Self::s_loaded_chains.size(); i++)  prefix_oss << "_chains_" << Self::s_loaded_chains[i];

      //if(Self::s_occupancy_mode != 2)	prefix_oss << "_p_" << Self::s_occupancy_mode << "_";

      return prefix_oss.str();
    }

    template <class Molecular_covalent_structure_builder_>
    std::string
    T_Molecular_covalent_structure_loader<Molecular_covalent_structure_builder_>::
    get_name(void) const {
      return "SBL::IO::T_Molecular_covalent_structure_loader";
    }


    template <class Molecular_covalent_structure_builder_>
    const std::vector<std::vector<typename Molecular_covalent_structure_builder_::Molecular_covalent_structure>>&
    T_Molecular_covalent_structure_loader<Molecular_covalent_structure_builder_>::
    get_molecular_covalent_structures(void) const {
      return m_molecular_covalent_structures;
    }

    template <class Molecular_covalent_structure_builder_>
    bool
    T_Molecular_covalent_structure_loader<Molecular_covalent_structure_builder_>::
    check_options(std::string& message) const {

      Base::check_options(message);

      std::ostringstream oss;
      oss << "Error: ";
      return true;
    }

    template <class Molecular_covalent_structure_builder_>
    void
    T_Molecular_covalent_structure_loader<Molecular_covalent_structure_builder_>::
    load_molecular_covalent_structures(void) {
      for (auto* s : Base::m_molecular_systems) {
        this->m_molecular_covalent_structures.push_back(std::vector<Molecular_covalent_structure>());
        for (auto i_m : s->models()) {
          std::vector<std::pair<char, int>> missing_residues;
          this->gather_missing_residues(i_m.second, std::back_inserter(missing_residues));

          if(!missing_residues.empty()) {
            std::cerr << "There are " << missing_residues.size() << " missing residues (chain id, res id):";
            for(std::size_t i = 0; i < missing_residues.size(); i++) {
              std::cerr << " (" << missing_residues[i].first << ", " << missing_residues[i].second << ")";
            }
            std::cerr << std::endl;

            if(!s_allow_incomplete_chains) {
              //TODO: all load methods should return bools ?
              return;
            }
          }

          this->m_molecular_covalent_structures.back().push_back(Molecular_covalent_structure());
          Molecular_covalent_structure_builder builder(s_coarse_level, s_max_bond_distance);
          builder(i_m.second, this->m_molecular_covalent_structures.back().back());

          int index = this->make_covalent_structure_conformation_mapping(i_m.second, this->m_molecular_covalent_structures.back().back());

          this->add_water(i_m.second, this->m_molecular_covalent_structures.back().back(), builder, index);
        }
      }
      return;
    }

    template <class Molecular_covalent_structure_builder_>
    bool
    T_Molecular_covalent_structure_loader<Molecular_covalent_structure_builder_>::
    load(unsigned verbose, std::ostream& out) {
      std::string message;
      if(!this->check_options(message)) {
        std::cerr << message << std::endl;
        return false;
      }

      Base::load(verbose, out);

      this->load_molecular_covalent_structures();

      if(verbose) {
        out << "Covalent Structure File Loader statistics: " << std::endl;
        this->statistics(out);
      }

      return true;
    }

    template <class Molecular_covalent_structure_builder_>
    void
    T_Molecular_covalent_structure_loader<Molecular_covalent_structure_builder_>::
    statistics(std::ostream& out) {
      out << "Number of covalent structure ensembles (associated to molecular systems): " << m_molecular_covalent_structures.size() << std::endl;
      out << "Details for each ensemble:" << std::endl;

      for(std::size_t i = 0; i < m_molecular_covalent_structures.size(); ++i) {
        out << "-- structure " << (i + 1) << ":" << std::endl;
        out << "-- -- Number of molecular covalent structures: " << m_molecular_covalent_structures[i].size() << std::endl;
        std::ostringstream nb_particles;
        std::ostringstream nb_embedded_particles;
        std::ostringstream nb_bonds;
        std::ostringstream nb_embedded_bonds;
        for(auto& mcs : m_molecular_covalent_structures[i]) {
          nb_particles << mcs.get_number_of_particles() << ", ";
          nb_embedded_particles << mcs.get_number_of_embedded_particles() << ", ";
          nb_bonds << mcs.get_number_of_bonds() << ", ";
          nb_embedded_bonds << mcs.get_number_of_embedded_bonds() << ", ";
        }
        out << "-- -- Number of particles: " << nb_particles.str() << std::endl;
        out << "-- -- Number of embedded particles: " << nb_embedded_particles.str() << std::endl;
        out << "-- -- Number of bonds: " << nb_bonds.str() << std::endl;
        out << "-- -- Number of embedded bonds: " << nb_embedded_bonds.str() << std::endl;
        if(!Self::s_without_disulfide_bonds) {
          //TODO handle this at the model level
          out << "-- -- Number of built disulfide bonds: " << m_number_of_ss_bonds[i] << " / " << m_tot_number_of_ss_bonds[i] << std::endl;
        }
      }
    }

    template <class Molecular_covalent_structure_builder_>
    template <class OutputIterator>
    OutputIterator
    T_Molecular_covalent_structure_loader<Molecular_covalent_structure_builder_>::
    gather_missing_residues(const typename Molecular_system::Model& model, OutputIterator out) const {
      for(typename Molecular_system::Model::Chains_const_iterator it = model.chains_begin(); it != model.chains_end(); it++) {
        int last_resid = -1;
        for(typename Molecular_system::Model::Chain::Residues_const_iterator jt = it->residues_begin(); jt != it->residues_end(); jt++) {
          if(jt->residue_name() == "HOH") {
            continue;
          }
          int resid = jt->residue_sequence_number();
          if(last_resid >= 0) {
            for(int id = last_resid + 1; id < jt->residue_sequence_number(); id++) {
              *out = std::make_pair(it->chain_identifier(), id);
            }
          }
          last_resid = resid;
        }
      }

      return out;
    }

  } // namespace IO
} // namespace SBL
