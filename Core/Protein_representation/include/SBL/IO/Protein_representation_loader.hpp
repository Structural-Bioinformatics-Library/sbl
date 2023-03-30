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

#include <SBL/IO/Molecular_system_loader.h>

namespace SBL {
  namespace IO {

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
    const std::vector<Protein_representation_>&
    T_Protein_representation_loader<Protein_representation_>
    ::get_protein_representations(void) const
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
    ::add_options(void) const {
      auto molecular_system_loader_options = m_molecular_system_loader.add_options();

      return molecular_system_loader_options;
    }


    template <class Protein_representation_>
    bool
    T_Protein_representation_loader <Protein_representation_>::
    check_options(std::string& message) const {

      Base::check_options(message);

      std::ostringstream oss;
      oss << "Error: ";
      return true;
    }

    template <class Protein_representation_>
    bool
    T_Protein_representation_loader <Protein_representation_>::
    load_protein_representations(unsigned verbose, std::ostream& out) {
      for(auto system : m_molecular_system_loader.get_molecular_systems()) {
          m_molecular_covalent_structures.push_back(std::vector<std::vector<Molecular_covalent_structure>>());
          m_molecular_conformations.push_back(std::vector<std::vector<Molecular_conformation>>());
        for(auto& model_i : system->models()) {
          m_molecular_covalent_structures.back().push_back(std::vector<Molecular_covalent_structure>());
          m_molecular_conformations.back().push_back(std::vector<Molecular_conformation>());
          m_protein_representations.push_back(Protein_representation());
          for(auto& chain_i : model_i.second.chains()) {
            m_molecular_covalent_structures.back().back().push_back(Molecular_covalent_structure());
            auto& mcs = m_molecular_covalent_structures.back().back().back();
            m_molecular_conformations.back().back().push_back(Molecular_conformation());
            auto& mc = m_molecular_conformations.back().back().back();
            // //TODO: make it an option...
            unsigned s_coarse_level = 0;
            double s_max_bond_distance = 3.;
            Molecular_covalent_structure_builder builder(s_coarse_level, s_max_bond_distance);
            builder(chain_i.second, mcs);
            std::vector<typename Conformation_traits::FT> coords;
            for(auto it = mcs.particles_begin(); it != mcs.particles_end(); ++it) {
              coords.push_back(mcs.get_graph()[*it].atom->x());
              coords.push_back(mcs.get_graph()[*it].atom->y());
              coords.push_back(mcs.get_graph()[*it].atom->z());
            }
            Conformation_traits::build(coords.size(), coords.begin(), coords.end(), mc);
            this->m_protein_representations.back().create_chain(chain_i.second.chain_identifier(), chain_i.second, mcs, mc);
          }
        }
      }
      return false;
    }

    template <class Protein_representation_>
    bool
    T_Protein_representation_loader <Protein_representation_>::
    load(unsigned verbose, std::ostream& out) {

      std::string message;
      //TODO : add this properly
      m_molecular_system_loader.check_options(message);

      if(!this->check_options(message)) {

        std::cerr << message << std::endl;
        return false;
      }

      m_molecular_system_loader.load(verbose, out);
      this->load_protein_representations(verbose, out);

      if(verbose) {
        m_molecular_system_loader.statistics(out);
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
	      m_protein_representations[i].statistics(out);
	    }
    }

  }// namespace IO
}// namespace SBL
