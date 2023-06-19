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

//TODO: replace with ranges from the std when cgal supports boost 1.80 and c++20 features
// #include <ranges>
#include <boost/range/combine.hpp>

#include <boost/filesystem.hpp>

#include <SBL/CSB/Molecular_covalent_structure.hpp>
#include <SBL/CSB/Particle_info_for_proteins.hpp>
#include <SBL/CSB/Molecular_covalent_structure_builder_for_protein_chain.hpp>
#include <SBL/CSB/Protein_representation.hpp>

#include <SBL/Models/Atom_with_hierarchical_info_and_annotations_traits.hpp>
#include <SBL/Models/Conformation_traits_vector.hpp>

#include <SBL/IO/Molecular_system_loader.h>

namespace SBL {
  namespace IO {
    /**
       \sbl_add_package_main_class{Protein_representation,T_Protein_representation_loader,
       Loader for proteins from PDB and mmCIF files using SBL,
       \tparam ProteinRepresentation A model of SBL::CSB::T_Protein_representation
       \tparam MolecularCovalentStructureBuilder Builder of the covalent structure.
       }
    */
    // TODO: There seems to be a design issue since one can provide different and incomptible Atom traits, it's actually because the input Molecular_structure and the components one are different... (i.e. one is not supposed to be embedded, the other is)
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

      typedef SBL::CSB::T_Molecular_covalent_structure_builder_for_protein_chain<Molecular_covalent_structure> Molecular_covalent_structure_builder;

    public:
      /*!
       * @brief Default destructor.
       */
      virtual ~T_Protein_representation_loader(void);

    public:
      /*!
       * \copydoc SBL::Modules::T_Module_option_description::add_options
       * @brief Adds the options of the molecular system loader (under "PDB Loader") to the option parser and also as command line arguments.
       */
      virtual boost::program_options::options_description add_options(void) override;
      /*!
       * \copydoc SBL::Modules::T_Module_option_description::check_options
       */
      virtual bool check_options(std::string& message) const override;
      /*!
       * \copydoc SBL::IO::Loader_base::load
       * @brief Load protein representations.
       * This function loads the protein representations.
       */
      bool load(unsigned verbose, std::ostream& out) override;
      /*!
       * \copydoc SBL::IO::Loader_base::get_name
       */
      std::string get_name(void) const override;
      /*!
       * \copydoc SBL::Modules::T_Module_option_description::get_output_prefix
       */
      std::string get_output_prefix(void) const override;
      /*!
      * \brief Get the protein representations.
      * \return A constant reference to the vector of protein representations.
      */
      const std::vector<Protein_representation*>& get_protein_representations(void) const;
      /*!
      * \brief Get the protein representations.
      * \return A reference to the vector of protein representations.
      */
      std::vector<Protein_representation*>& get_protein_representations(void);
      /*!
       * @brief Get the molecular system loader.
       * @return A reference to the molecular system loader.
       */
      Molecular_system_loader& get_molecular_system_loader(void);
// TODO : gather_missing_residues missing make_covalent_structure_conformation_mapping and add_water methods (they are in the Molecular_covalent_structure so they probably make no sense here)
      /*!
       * @brief Prints statistics about the loaded protein representations
       * @param[out] out Output stream for printing the statistics.
       */
      void statistics(std::ostream& out);

    private:
      bool load_protein_representations(unsigned verbose, std::ostream& out);

    private:
      Molecular_system_loader m_molecular_system_loader;

      std::vector<std::vector<std::vector<Molecular_covalent_structure*>>> m_molecular_covalent_structures; // Systems -> Models -> Chains
      std::vector<std::vector<std::vector<Molecular_conformation*>>> m_molecular_conformations; // Systems -> Models -> Chains
      std::vector<Protein_representation*> m_protein_representations;  // Systems
    }; // class T_Protein_representation_loader

    template <class Protein_representation_>
    T_Protein_representation_loader<Protein_representation_>::~T_Protein_representation_loader(void)
    {
      for (auto& vv_mcs : m_molecular_covalent_structures) {
        for (auto& v_mcs : vv_mcs) {
          for (auto* mcs : v_mcs) {
            if (mcs != nullptr) {
              delete mcs;
            }
          }
          v_mcs.clear();
        }
        vv_mcs.clear();
      }

      for (auto& vv_mc : m_molecular_conformations) {
        for (auto& v_mc : vv_mc) {
          for (auto* mc : v_mc) {
            if (mc != nullptr) {
              delete mc;
            }
          }
          v_mc.clear();
        }
        vv_mc.clear();
      }

      for(auto* pr :m_protein_representations) {
        if (pr != nullptr) {
          delete pr;
        }
      }
    }

    template <class Protein_representation_>
    std::string
    T_Protein_representation_loader <Protein_representation_>::
    get_output_prefix(void) const {
      std::ostringstream prefix_oss;
      //TODO: to implement
      return prefix_oss.str();
    }

    template <class Protein_representation_>
    std::string
    T_Protein_representation_loader<Protein_representation_>::
    get_name(void)const {
      return "SBL::IO::T_Protein_representation_loader";
    }

    template <class Protein_representation_>
    const std::vector<Protein_representation_*>&
    T_Protein_representation_loader<Protein_representation_>
    ::get_protein_representations(void) const
    {
      return m_protein_representations;
    }

    template <class Protein_representation_>
    std::vector<Protein_representation_*>&
    T_Protein_representation_loader<Protein_representation_>
    ::get_protein_representations(void)
    {
      return m_protein_representations;
    }

    template <class Protein_representation_>
    typename T_Protein_representation_loader<Protein_representation_>::Molecular_system_loader&
    T_Protein_representation_loader<Protein_representation_>
    ::get_molecular_system_loader(void) {
      return m_molecular_system_loader;
    }

    template <class Protein_representation_>
    boost::program_options::options_description
    T_Protein_representation_loader<Protein_representation_>
    ::add_options(void) {
      auto molecular_system_loader_options = m_molecular_system_loader.add_options();

      return molecular_system_loader_options;
    }


    template <class Protein_representation_>
    bool
    T_Protein_representation_loader <Protein_representation_>::
    check_options(std::string& message) const {
      std::ostringstream oss;
      oss << "Error: ";
      return true;
    }

    template <class Protein_representation_>
    bool
    T_Protein_representation_loader <Protein_representation_>::
    load_protein_representations(unsigned verbose, std::ostream& out) {
      // For "classical" molecular systems with a single model:
      //   - one set of conformations is built upon the model's chains and stored
      //   - each one of these conformations is provided to the Protein_chain_representation
      // For NMR molecular systems:
      //   - as many sets of conformations as NMR models are built and stored
      //   - the last set of conformations is provided (last NMR model, chain by chain) to the Protein_chain_representation
      //   This allows for updating the Protein_representation with the various available sets of conformations
      for(auto system : m_molecular_system_loader.get_molecular_systems()) {
        m_molecular_covalent_structures.push_back(std::vector<std::vector<Molecular_covalent_structure*>>());
        m_molecular_conformations.push_back(std::vector<std::vector<Molecular_conformation*>>());
        m_protein_representations.push_back(new Protein_representation());
        auto& pr = m_protein_representations.back();

        // Build all the possible sets of conformations
        for(auto& model_i : system->models()) {
          m_molecular_covalent_structures.back().push_back(std::vector<Molecular_covalent_structure*>());
          m_molecular_conformations.back().push_back(std::vector<Molecular_conformation*>());
          for(auto& chain_i : model_i.second.chains()) {
            m_molecular_covalent_structures.back().back().push_back(new Molecular_covalent_structure());
            auto& mcs = m_molecular_covalent_structures.back().back().back();
            m_molecular_conformations.back().back().push_back(new Molecular_conformation());
            auto mc = m_molecular_conformations.back().back().back();
            // TODO: make it an option...
            unsigned s_coarse_level = 0;
            double s_max_bond_distance = 3.;
            Molecular_covalent_structure_builder builder(s_coarse_level, s_max_bond_distance);
            builder(chain_i.second, (*mcs));
            std::vector<typename Conformation_traits::FT> coords;
            for(auto it = chain_i.second.atoms_begin(); it != chain_i.second.atoms_end(); ++it) {
              coords.push_back((*it).x());
              coords.push_back((*it).y());
              coords.push_back((*it).z());
            }
            Conformation_traits::build(coords.size(), coords.begin(), coords.end(), (*mc));
          }
        }
        // Retrieve the last set of conformations and covalent structures
        // TODO: replace with std ranges and zip
        for(auto tup : boost::combine(system->models().rbegin()->second.chains(), m_molecular_covalent_structures.back().back(), m_molecular_conformations.back().back())) {
          //TODO: while the chain's name might be provided, the chain itself should not be provided, it is comprised within the mcs and mc
          pr->create_chain(boost::get<0>(tup).second.chain_identifier(), boost::get<0>(tup).second, *(boost::get<1>(tup)), *(boost::get<2>(tup)));
        }
      }
      return false;
    }

    template <class Protein_representation_>
    bool
    T_Protein_representation_loader <Protein_representation_>::
    load(unsigned verbose, std::ostream& out) {

      std::string message;
      if(!this->check_options(message)) {
        std::cerr << message << std::endl;
        return false;
      }

      m_molecular_system_loader.load(verbose, out);
      this->load_protein_representations(verbose, out);

      if(verbose) {
        out << "Protein Representation Loader statistics: " << std::endl;
        this->statistics(out);
      }

      return true;
    }

    template <class Protein_representation_>
    void
    T_Protein_representation_loader <Protein_representation_>::
    statistics(std::ostream& out){

      out << "Number of loaded proteins: " << m_protein_representations.size() << std::endl;
      out << "Details for each protein :" << std::endl;

      for(unsigned i = 0; i < m_protein_representations.size(); ++i){
	      out << "-- structure " << (i+1) << ":" << std::endl;
	      m_protein_representations[i]->statistics(out);
	    }
    }

  } // namespace IO
} // namespace SBL
