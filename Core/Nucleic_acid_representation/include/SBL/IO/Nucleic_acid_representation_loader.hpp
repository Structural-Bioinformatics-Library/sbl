#pragma once

/** \file Nucleic_acid_representation_loader.hpp
    \brief Loader for nucleic_acids from PDB files.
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

#include <SBL/CSB/Conformation_traits_vector.hpp>
#include <SBL/CSB/Molecular_covalent_structure.hpp>

//#include <SBL/CSB/Particle_info_for_nucleic_acids.hpp>
#include <SBL/CSB/Particle_info_for_biomolecules.hpp>

//#include <SBL/CSB/Molecular_covalent_structure_builder_for_nucleic_acids.hpp>
//#include <SBL/CSB/Molecular_covalent_structure_builder_nucleic_acids.hpp>

#include <SBL/CSB/Nucleic_acid_representation.hpp>

//#include <SBL/Models/Atom_with_hierarchical_info_and_annotations_traits.hpp>

#include <SBL/IO/Molecular_covalent_structure_loader.hpp>

namespace SBL {
  namespace IO {
    /**
       \sbl_add_package_main_class{Nucleic_acid_representation,T_Nucleic_acid_representation_loader,
       Loader for nucleic_acids from PDB and mmCIF files using SBL,
       \tparam NucleicAcidRepresentation A model of SBL::CSB::T_Nucleic_acid_representation
       \tparam MolecularCovalentStructureBuilder Builder of the covalent structure.
       }
    */
    // TODO: There seems to be a design issue since one can provide different and incomptible Atom traits, it's actually because the input Molecular_structure and the components one are different... (i.e. one is not supposed to be embedded, the other is)
/*
    typedef SBL::CSB::T_Nucleic_acid_representation<
        SBL::CSB::T_Polynucleotide_chain_representation<
            SBL::Models::T_Atom_with_hierarchical_info_and_annotations_traits<>,
            SBL::CSB::T_Molecular_covalent_structure<
                SBL::CSB::T_Particle_info_for_biomolecules<
                    SBL::Models::T_Atom_with_hierarchical_info_and_annotations_traits<>>>,
        std::vector<double>>>     Default_nucleic_acid_representation;
  */

// xfc critical  
    // template <class Nucleic_acid_representation_ = Default_nucleic_acid_representation>
    template <class NucleicAcidRepresentation, class MCSLoader> // = Default_nucleic_acid_representation>
    class T_Nucleic_acid_representation_loader : public Loader_base
    {
    public:
      typedef NucleicAcidRepresentation Nucleic_acid_representation;

      // Nucleic_acids-biomolecules move.  we used to define the builder specifically for nucleic_acids. we now invoke the default MCS builder,
      // and recover that for nucleic_acids, since this package focuses on nucleic_acids !
      //typedef SBL::IO::T_Molecular_covalent_structure_loader<SBL::CSB::T_Molecular_covalent_structure_builder_for_nucleic_acids<typename Nucleic_acid_representation_::Polynucleotide_chain::Molecular_covalent_structure>> Molecular_covalent_structure_loader;
      typedef MCSLoader Molecular_covalent_structure_loader;
      
      // typedef SBL::CSB::T_Molecular_covalent_structure_builder_for_biomolecules<Molecular_covalent_structure> Molecular_covalent_structure_builder;
      typedef typename Molecular_covalent_structure_loader::Molecular_covalent_structure_builder Molecular_covalent_structure_builder_biomolecules; 
      typedef typename Molecular_covalent_structure_builder_biomolecules::MCS_builder_for_nucleic_acids Molecular_covalent_structure_builder;

    private:
      typedef T_Nucleic_acid_representation_loader<Nucleic_acid_representation, Molecular_covalent_structure_loader> Self;

      typedef typename Nucleic_acid_representation::Polynucleotide_chain Polynucleotide_chain;
      typedef typename Polynucleotide_chain::Conformation_type Molecular_conformation;
      typedef SBL::CSB::T_Conformation_traits<Molecular_conformation> Conformation_traits;
      typedef typename Polynucleotide_chain::Molecular_covalent_structure Molecular_covalent_structure;




    public:
      /*!
       * @brief Default destructor.
       */
      virtual ~T_Nucleic_acid_representation_loader(void);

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
       * @brief Load nucleic acid representations.
       * This function loads the nucleic acid representations.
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
      * \brief Get the nucleic acid representations.
      * \return A constant reference to the vector of nucleic acid representations.
      */
      const std::vector<Nucleic_acid_representation*>& get_nucleic_acid_representations(void) const;
      /*!
      * \brief Get the nucleic acid representations.
      * \return A reference to the vector of nucleic acid representations.
      */
      std::vector<Nucleic_acid_representation*>& get_nucleic_acid_representations(void);
      /*!
       * @brief Get the molecular covalent structure loader.
       * @return A reference to the molecular covalent structure loader.
       */
      Molecular_covalent_structure_loader& get_molecular_covalent_structure_loader(void);

      /*!
       * @brief Prints statistics about the loaded nucleic acid representations
       * @param[out] out Output stream for printing the statistics.
       */
      void statistics(std::ostream& out);

    private:
      bool load_nucleic_acid_representations(unsigned verbose, std::ostream& out);

    private:
      Molecular_covalent_structure_loader m_molecular_covalent_structure_loader;

      // TODO: Enquire why several cs for each model ?
      std::vector<std::vector<std::vector<Molecular_covalent_structure*>>> m_molecular_covalent_structures; // Systems -> Models -> Chains
      std::vector<std::vector<std::vector<Molecular_conformation*>>> m_molecular_conformations; // Systems -> Models -> Chains
      std::vector<Nucleic_acid_representation*> m_nucleic_acid_representations;  // Systems
    }; // class T_Nucleic_acid_representation_loader


// Implementation
//i===============================================================================

    template <class NucleicAcidRepresentation, class MCSLoader>
    T_Nucleic_acid_representation_loader<NucleicAcidRepresentation,MCSLoader>::~T_Nucleic_acid_representation_loader(void)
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

      for(auto* pr :m_nucleic_acid_representations) {
        if (pr != nullptr) {
          delete pr;
        }
      }
    }

    template <class NucleicAcidRepresentation, class MCSLoader>
    std::string
    T_Nucleic_acid_representation_loader <NucleicAcidRepresentation,MCSLoader>::
    get_output_prefix(void) const {
      std::ostringstream prefix_oss;
      //TODO: to implement
      return prefix_oss.str();
    }

    template <class NucleicAcidRepresentation, class MCSLoader>
    std::string
    T_Nucleic_acid_representation_loader<NucleicAcidRepresentation,MCSLoader>::
    get_name(void)const {
      return "SBL::IO::T_Nucleic_acid_representation_loader";
    }

    template <class NucleicAcidRepresentation, class MCSLoader>
    const std::vector<NucleicAcidRepresentation*>&
    T_Nucleic_acid_representation_loader<NucleicAcidRepresentation,MCSLoader>
    ::get_nucleic_acid_representations(void) const
    {
      return m_nucleic_acid_representations;
    }

    template <class NucleicAcidRepresentation, class MCSLoader>
    std::vector<NucleicAcidRepresentation*>&
    T_Nucleic_acid_representation_loader<NucleicAcidRepresentation,MCSLoader>
    ::get_nucleic_acid_representations(void)
    {
      return m_nucleic_acid_representations;
    }

    template <class NucleicAcidRepresentation, class MCSLoader>
    typename T_Nucleic_acid_representation_loader<NucleicAcidRepresentation,MCSLoader>::Molecular_covalent_structure_loader&
    T_Nucleic_acid_representation_loader<NucleicAcidRepresentation,MCSLoader>
    ::get_molecular_covalent_structure_loader(void) {
      return m_molecular_covalent_structure_loader;
    }

    template <class NucleicAcidRepresentation, class MCSLoader>
    boost::program_options::options_description
    T_Nucleic_acid_representation_loader<NucleicAcidRepresentation,MCSLoader>
    ::add_options(void) {
      auto molecular_covalent_structure_loader_options = m_molecular_covalent_structure_loader.add_options();

      return molecular_covalent_structure_loader_options;
    }

    template <class NucleicAcidRepresentation, class MCSLoader>
    bool
    T_Nucleic_acid_representation_loader <NucleicAcidRepresentation,MCSLoader>::
    check_options(std::string& message) const {
      std::ostringstream oss;
      oss << "Error: ";
      return true;
    }

    template <class NucleicAcidRepresentation, class MCSLoader>
    bool    T_Nucleic_acid_representation_loader <NucleicAcidRepresentation,MCSLoader>::
    load_nucleic_acid_representations(unsigned verbose, std::ostream& out) {
      // For "classical" molecular systems with a single model:
      //   - one set of conformations is built upon the model's chains and stored
      //   - each one of these conformations is provided to the Nucleic_acid_chain_representation
      // For NMR molecular systems:
      //   - as many sets of conformations as NMR models are built and stored
      //   - the last set of conformations is provided (last NMR model, chain by chain) to the Nucleic_acid_chain_representation
      //   This allows for updating the Nucleic_acid_representation with the various available sets of conformations

      // TODO : There may be less valid molecular covalent structures than valid molecular systems, first implementation will iterate on covalent structures and identify associated molecular systems. Having a map between valid MCS and associated MS would be handy. In the end, there shouldnt be any such link made until here...
      auto& mcsl_files_valid = m_molecular_covalent_structure_loader.are_files_valid();
      auto& msl_files_valid = m_molecular_covalent_structure_loader.T_Molecular_system_loader<typename Molecular_covalent_structure_builder::Molecular_covalent_structure::Particle_info::Particle_traits::Molecular_system>::are_files_valid();
      //TODO check size of both arrays is the same

      // TODO : zip both ?
      //                 ms_i = -1, mcs_i = -1
      // i = 0 -> 1 | 0  ms_i = 0, mcs_i = -1
      // i = 1 -> 0 | 0  ms_i = 0, mcs_i = -1
      // i = 2 -> 1 | 1  ms_i = 1, mcs_i = 0
      // i = 3 -> 1 | 0  ms_i = 2, mcs_i = 0
      // i = 4 -> 0 | 0  ms_i = 2, mcs_i = 0
      int ms_i = -1;
      int mcs_i = -1;
      for(std::size_t i = 0; i < msl_files_valid.size(); ++i) {
        // If msl is not valid, mcsl cannot be valid
        if (!msl_files_valid[i]) { continue; }
        else { ms_i += 1; }

        if (!mcsl_files_valid[i]) { continue; }
        else { mcs_i += 1; }

        // Valid MCS and associated MS
        auto ms = m_molecular_covalent_structure_loader.get_molecular_systems()[ms_i];
        auto& mcs = m_molecular_covalent_structure_loader.get_molecular_covalent_structures()[mcs_i];

        m_molecular_covalent_structures.push_back(std::vector<std::vector<Molecular_covalent_structure*>>());
        m_molecular_conformations.push_back(std::vector<std::vector<Molecular_conformation*>>());
        m_nucleic_acid_representations.push_back(new Nucleic_acid_representation());
        auto& pr = m_nucleic_acid_representations.back();

        // Build all the possible sets of conformations
        for(auto& model_i : ms->models()) {
          m_molecular_covalent_structures.back().push_back(std::vector<Molecular_covalent_structure*>());
          m_molecular_conformations.back().push_back(std::vector<Molecular_conformation*>());

          for(auto& chain_i : model_i.second.chains()) {
            m_molecular_covalent_structures.back().back().push_back(new Molecular_covalent_structure());
            m_molecular_conformations.back().back().push_back(new Molecular_conformation());
            // _c is to remind that these objects model the chain (_c) level and not the model level
            // auto* mc_c = m_molecular_conformations.back().back().back();
	    Molecular_conformation* mc_c = m_molecular_conformations.back().back().back();
            // auto* mcs_c = m_molecular_covalent_structures.back().back().back();
	    Molecular_covalent_structure* mcs_c = m_molecular_covalent_structures.back().back().back();
            mcs.get_chain(chain_i.second.chain_identifier(), *mcs_c);

            std::vector<typename Conformation_traits::FT> coords;
            for(auto it = chain_i.second.atoms_begin(); it != chain_i.second.atoms_end(); ++it) {
              coords.push_back((*it).x());
              coords.push_back((*it).y());
              coords.push_back((*it).z());
            }
            Conformation_traits::build(coords.size(), coords.begin(), coords.end(), (*mc_c));

          }
        }
        // Retrieve the last set of conformations and covalent structures
        // TODO: replace with std ranges and zip (c++20)
        for(auto tup : boost::combine(ms->models().rbegin()->second.chains(), m_molecular_covalent_structures.back().back(), m_molecular_conformations.back().back())) {
          //TODO: while the chain's name might be provided, the chain itself should not be provided, it is comprised within the mcs and mc
          pr->create_chain(boost::get<0>(tup).second.chain_identifier(), boost::get<0>(tup).second, *(boost::get<1>(tup)), *(boost::get<2>(tup)));
        }
      }

      return true;
    }

    template <class NucleicAcidRepresentation, class MCSLoader>
    bool    T_Nucleic_acid_representation_loader <NucleicAcidRepresentation,MCSLoader>::
    load(unsigned verbose, std::ostream& out) {

      std::string message;
      if(!this->check_options(message)) {
        std::cerr << message << std::endl;
        return false;
      }

      m_molecular_covalent_structure_loader.load(verbose, out);
      this->load_nucleic_acid_representations(verbose, out);

      if(verbose) {
        out << "Nucleic_acid Representation Loader statistics: " << std::endl;
        this->statistics(out);
      }

      return true;
    }

    template <class NucleicAcidRepresentation, class MCSLoader>
    void    T_Nucleic_acid_representation_loader <NucleicAcidRepresentation,MCSLoader>::
    statistics(std::ostream& out){

      out << "Number of loaded nucleic_acids: " << m_nucleic_acid_representations.size() << std::endl;
      out << "Details for each nucleic acid :" << std::endl;

      for(unsigned i = 0; i < m_nucleic_acid_representations.size(); ++i){
	      out << "-- structure " << (i+1) << ":" << std::endl;
	      m_nucleic_acid_representations[i]->statistics(out);
	    }
    }

  } // namespace IO
} // namespace SBL
