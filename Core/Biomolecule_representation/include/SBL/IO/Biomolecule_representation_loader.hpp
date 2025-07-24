#pragma once

/** \file Biomolecule_representation_loader.hpp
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

#include <SBL/CSB/Conformation_traits_vector.hpp>
#include <SBL/CSB/Molecular_covalent_structure.hpp>
#include <SBL/CSB/Protein_representation.hpp>

#include <SBL/IO/Molecular_covalent_structure_loader.hpp>

namespace SBL {
  namespace IO {
    /**
       \sbl_add_package_main_class{Protein_representation,T_Biomolecule_representation_loader,
       Loader for proteins from PDB and mmCIF files using SBL,
       \tparam ProteinRepresentation A model of SBL::CSB::T_Protein_representation
       \tparam MolecularCovalentStructureBuilder Builder of the covalent structure.
       }
    */
    // TODO: There seems to be a design issue since one can provide different and incomptible Atom traits, it's actually because the input Molecular_structure and the components one are different... (i.e. one is not supposed to be embedded, the other is)


// xfc critical  
    // template <class Protein_representation_ = Default_protein_representation>
    template <class ProteinRepresentation, class NucleicAcidRepresentation, class MCSLoader> // = Default_protein_representation>
    class T_Biomolecule_representation_loader : public Loader_base
    {
    public:
      // Protein and its chain
      typedef ProteinRepresentation            Protein_representation;
      typedef typename Protein_representation::Polypeptide_chain Polypeptide_chain;

      // Nucleic acid and its chain
      typedef NucleicAcidRepresentation                  Nucleic_acid_representation;
      typedef Nucleic_acid_representation::Polynucleotide_chain    Polynucleotide_chain;
      
      // Can be retrieved from the protein or NA
      typedef typename Polypeptide_chain::Molecular_covalent_structure Molecular_covalent_structure;
      typedef typename Polypeptide_chain::Conformation_type Molecular_conformation;
      typedef SBL::CSB::T_Conformation_traits<Molecular_conformation> Conformation_traits;



      
      // Proteins-biomolecules move.  we used to define the builder specifically for proteins. we now invoke the default MCS builder,
      // and recover that for proteins, since this package focuses on proteins !
      //typedef SBL::IO::T_Molecular_covalent_structure_loader<SBL::CSB::T_Molecular_covalent_structure_builder_for_proteins<typename Protein_representation_::Polypeptide_chain::Molecular_covalent_structure>> Molecular_covalent_structure_loader;
      typedef MCSLoader Molecular_covalent_structure_loader;
      
      // typedef SBL::CSB::T_Molecular_covalent_structure_builder_biomolecules<Molecular_covalent_structure> Molecular_covalent_structure_builder;
      typedef typename Molecular_covalent_structure_loader::Molecular_covalent_structure_builder          Molecular_covalent_structure_builder; 
      typedef typename Molecular_covalent_structure_builder::MCS_builder_for_proteins        MCS_builder_for_proteins;
      typedef typename Molecular_covalent_structure_builder::MCS_builder_for_nucleic_acids   MCS_builder_for_nucleic_acids;
      
    private:
      typedef T_Biomolecule_representation_loader<Protein_representation, Nucleic_acid_representation, Molecular_covalent_structure_loader> Self;


    public:
      /*!
       * @brief Default destructor.
       */
      virtual ~T_Biomolecule_representation_loader(void);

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
      const std::vector<Protein_representation*>& get_protein_representations(void) const {return m_protein_representations;}
      /*!
      * \brief Get the protein representations.
      * \return A reference to the vector of protein representations.
      */
      std::vector<Protein_representation*>& get_protein_representations(void)  {return m_protein_representations;}
      
      const std::vector<Nucleic_acid_representation*>& get_nucleic_acid_representations(void) const {return m_nucleic_acid_representations;}
      std::vector<Nucleic_acid_representation*>& get_nucleic_acid_representations(void)  {return m_nucleic_acid_representations;}

      /*!
       * @brief Get the molecular covalent structure loader.
       * @return A reference to the molecular covalent structure loader.
       */
      Molecular_covalent_structure_loader& get_molecular_covalent_structure_loader(void);

      /*!
       * @brief Prints statistics about the loaded protein representations
       * @param[out] out Output stream for printing the statistics.
       */
      void statistics(std::ostream& out);

    private:
      bool load_protein_and_na_representations(unsigned verbose, std::ostream& out);

    private:
      Molecular_covalent_structure_loader m_molecular_covalent_structure_loader;

      // TODO: Enquire why several cs for each model ?
      std::vector<std::vector<std::vector<Molecular_covalent_structure*>>> m_molecular_covalent_structures; // Systems -> Models -> Chains
      std::vector<std::vector<std::vector<Molecular_conformation*>>> m_molecular_conformations; // Systems -> Models -> Chains
      std::vector<Protein_representation*> m_protein_representations;  // Systems
      std::vector<Nucleic_acid_representation*>      m_nucleic_acid_representations;  // Systems
      

    }; // class T_Biomolecule_representation_loader


// Implementation
//i===============================================================================

    template <class ProteinRepresentation, class NucleicAcidRepresentation, class MCSLoader>
    T_Biomolecule_representation_loader<ProteinRepresentation,NucleicAcidRepresentation,MCSLoader>::~T_Biomolecule_representation_loader(void)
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

    template <class ProteinRepresentation, class NucleicAcidRepresentation, class MCSLoader>
    std::string
    T_Biomolecule_representation_loader <ProteinRepresentation,NucleicAcidRepresentation,MCSLoader>::
    get_output_prefix(void) const {
      std::ostringstream prefix_oss;
      //TODO: to implement
      return prefix_oss.str();
    }

    template <class ProteinRepresentation, class NucleicAcidRepresentation, class MCSLoader>
    std::string
    T_Biomolecule_representation_loader<ProteinRepresentation,NucleicAcidRepresentation,MCSLoader>::
    get_name(void)const {
      return "SBL::IO::T_Biomolecule_representation_loader";
    }
/*
    template <class ProteinRepresentation, class NucleicAcidRepresentation, class MCSLoader>
    const std::vector<ProteinRepresentation*>&
    T_Biomolecule_representation_loader<ProteinRepresentation,NucleicAcidRepresentation,MCSLoader>
    ::get_protein_representations(void) const
    {
      return m_protein_representations;
    }

    template <class ProteinRepresentation, class NucleicAcidRepresentation, class MCSLoader>
    std::vector<ProteinRepresentation*>&
    T_Biomolecule_representation_loader<ProteinRepresentation,NucleicAcidRepresentation,MCSLoader>
    ::get_protein_representations(void)
    {
      return m_protein_representations;
    }
*/

    template <class ProteinRepresentation, class NucleicAcidRepresentation, class MCSLoader>
    typename T_Biomolecule_representation_loader<ProteinRepresentation,NucleicAcidRepresentation,MCSLoader>::Molecular_covalent_structure_loader&
    T_Biomolecule_representation_loader<ProteinRepresentation,NucleicAcidRepresentation,MCSLoader>
    ::get_molecular_covalent_structure_loader(void) {
      return m_molecular_covalent_structure_loader;
    }

    template <class ProteinRepresentation, class NucleicAcidRepresentation, class MCSLoader>
    boost::program_options::options_description
    T_Biomolecule_representation_loader<ProteinRepresentation,NucleicAcidRepresentation,MCSLoader>
    ::add_options(void) {
      auto molecular_covalent_structure_loader_options = m_molecular_covalent_structure_loader.add_options();

      return molecular_covalent_structure_loader_options;
    }

    template <class ProteinRepresentation, class NucleicAcidRepresentation, class MCSLoader>
    bool
    T_Biomolecule_representation_loader <ProteinRepresentation,NucleicAcidRepresentation,MCSLoader>::
    check_options(std::string& message) const {
      std::ostringstream oss;
      oss << "Error: ";
      return true;
    }

    template <class ProteinRepresentation, class NucleicAcidRepresentation, class MCSLoader>
    bool    T_Biomolecule_representation_loader <ProteinRepresentation,NucleicAcidRepresentation,MCSLoader>::
    load_protein_and_na_representations(unsigned verbose, std::ostream& out) {
      // For "classical" molecular systems with a single model:
      //   - one set of conformations is built upon the model's chains and stored
      //   - each one of these conformations is provided to the Protein_chain_representation
      // For NMR molecular systems:
      //   - as many sets of conformations as NMR models are built and stored
      //   - the last set of conformations is provided (last NMR model, chain by chain) to the Protein_chain_representation
      //   This allows for updating the Protein_representation with the various available sets of conformations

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
        else { mcs_i += 1; } // one MCS per file

        // Valid MCS and associated MS
        auto ms = m_molecular_covalent_structure_loader.get_molecular_systems()[ms_i]; // molecular system
	// One MCS per file, see mcs_builder(chain_residue_info, mcs); in Molecular_covalent_structure_loader.hpp
        // auto& mcs = m_molecular_covalent_structure_loader.get_molecular_covalent_structures()[mcs_i]; // MCS
	Molecular_covalent_structure& mcs = m_molecular_covalent_structure_loader.get_molecular_covalent_structures()[mcs_i]; // MCS
	
        m_molecular_covalent_structures.push_back(std::vector<std::vector<Molecular_covalent_structure*>>());
        m_molecular_conformations.push_back(std::vector<std::vector<Molecular_conformation*>>());
	
	// xfc moved below in the zip section
	//m_protein_representations.push_back(new Protein_representation());
        //auto& crep = m_protein_representations.back();
	
        // Build all the possible sets of conformations
	// recal the hierarchy: MODEL > Chain(s) > Residue(s) > Atom(s)
        for(auto& model_i : ms->models()) {
          m_molecular_covalent_structures.back().push_back(std::vector<Molecular_covalent_structure*>());
          m_molecular_conformations.back().push_back(std::vector<Molecular_conformation*>());

	  // Process all chains of all types of this MCS
          for(auto& chain_i : model_i.second.chains()) {
            m_molecular_covalent_structures.back().back().push_back(new Molecular_covalent_structure());
            m_molecular_conformations.back().back().push_back(new Molecular_conformation());
            // _c is to remind that these objects model the chain (_c) level and not the model level
            // auto* mc_c = m_molecular_conformations.back().back().back();
	    Molecular_conformation* mc_c = m_molecular_conformations.back().back().back();
	    // Grab the chain and its type (PROTEIN, NA)
	    Molecular_covalent_structure* mcs_chain = m_molecular_covalent_structures.back().back().back();
            mcs.get_chain(chain_i.second.chain_identifier(), *mcs_chain); // restriction of the global MCS graph to the subgraph of the current chain: result in mcs_chain
	    SBL::CSB::MCS_type bt = mcs_chain->get_unique_type();         // we indeed expect mcs_chain to host a unique chain -- protein or nucleic acid
	    std::cerr << "Build type for chain is " << SBL::CSB::MCS_type_str[bt] << "\n";
	    
            std::vector<typename Conformation_traits::FT> coords;
            for(auto it = chain_i.second.atoms_begin(); it != chain_i.second.atoms_end(); ++it) {
              coords.push_back((*it).x());
              coords.push_back((*it).y());
              coords.push_back((*it).z());
            }
            Conformation_traits::build(coords.size(), coords.begin(), coords.end(), (*mc_c));
          }// chains in a model
        }// models

        // Retrieve the last set of conformations and covalent structures
        // TODO: replace with std ranges and zip (c++20)
        for(auto tup : boost::combine(ms->models().rbegin()->second.chains(), m_molecular_covalent_structures.back().back(), m_molecular_conformations.back().back())) {
          //TODO: while the chain's name might be provided, the chain itself should not be provided, it is comprised within the mcs and mc

	  Molecular_covalent_structure* tmp = boost::get<1>(tup);
	  std::cerr << "Build type check " << tmp->get_unique_type_str() << "\n";

	  // Create the protein representation
	  if (tmp->get_unique_type() == SBL::CSB::BUILD_PROTEIN){
	    m_protein_representations.push_back(new Protein_representation());
	    auto& crep = m_protein_representations.back();
	    // See Protein_representation.hpp: void create_chain(char c, Chain& chain, Molecular_covalent_structure& structure, const Conformation_type& C)
	    crep->create_chain(boost::get<0>(tup).second.chain_identifier(), boost::get<0>(tup).second, *(boost::get<1>(tup)), *(boost::get<2>(tup)));
	  }
	  // Create the nucleic acid representation
	  else if (tmp->get_unique_type() == SBL::CSB::BUILD_NA){
	    m_nucleic_acid_representations.push_back(new Nucleic_acid_representation());
	    auto& crep = m_nucleic_acid_representations.back();
            // See Nucleic_acid_representation.hpp: void create_chain(char c, Chain& chain, Molecular_covalent_structure& structure, const Conformation_type& C);
	    crep->create_chain(boost::get<0>(tup).second.chain_identifier(), boost::get<0>(tup).second, *(boost::get<1>(tup)), *(boost::get<2>(tup)));
	  }
        }// tuples: each tuple yields a chain in a protein or nucleic acid representation
      }

      return true;
    }

    template <class ProteinRepresentation, class NucleicAcidRepresentation, class MCSLoader>
    bool    T_Biomolecule_representation_loader <ProteinRepresentation,NucleicAcidRepresentation,MCSLoader>::
    load(unsigned verbose, std::ostream& out) {

      std::string message;
      if(!this->check_options(message)) {
        std::cerr << message << std::endl;
        return false;
      }

      m_molecular_covalent_structure_loader.load(verbose, out);// step 1: build the global MCS
      this->load_protein_and_na_representations(verbose, out); // step 2: extract proteins and nucleic acids

      if(verbose) {
        out << "Protein Representation Loader statistics: " << std::endl;
        this->statistics(out);
      }

      return true;
    }

    template <class ProteinRepresentation, class NucleicAcidRepresentation, class MCSLoader>
    void    T_Biomolecule_representation_loader <ProteinRepresentation,NucleicAcidRepresentation,MCSLoader>::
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
