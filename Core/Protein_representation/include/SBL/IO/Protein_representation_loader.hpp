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

    template <class Protein_representation_, class Molecular_covalent_structure_builder_>
    std::string
    T_Protein_representation_loader <Protein_representation_, Molecular_covalent_structure_builder_>::
    get_output_prefix(void) const {
      std::ostringstream prefix_oss;
      //TODO: to implement
      return prefix_oss.str();
    }

    template <class Protein_representation_, class Molecular_covalent_structure_builder_>
    std::string
    T_Protein_representation_loader <Protein_representation_, Molecular_covalent_structure_builder_>::
    get_name(void)const {
      return "SBL::IO::T_Protein_representation_loader";
    }

    // template <class Protein_representation_, class Molecular_covalent_structure_builder_>
    // bool
    // T_Protein_representation_loader <Protein_representation_, Molecular_covalent_structure_builder_>::
    // load_protein_representation(Molecular_system& molecular_system)
    // {
    //   //TODO : checks output and print info message
    //   this->load_covalent_structure(molecular_system);

    //   std::cerr << "covalent_structure loaded" << std::endl;
    //   std::cerr << "this->m_structures.back().size() " << this->m_structures.back().size() << std::endl;
    //   for(size_t i = 0; i < this->m_structures.back().size(); i++) {
    //     char current_chain_id = ' ';
    //     std::vector<typename Conformation_traits::FT> coords;
    //     for(typename Molecular_covalent_structure::Particles_iterator it = this->m_structures.back()[i].particles_begin(); it != this->m_structures.back()[i].particles_end(); it++) {
    //       current_chain_id = this->m_structures.back()[i].get_graph()[*it].chain_id;
    //       coords.push_back(this->m_structures.back()[i].get_graph()[*it].atom->x());
    //       coords.push_back(this->m_structures.back()[i].get_graph()[*it].atom->y());
    //       coords.push_back(this->m_structures.back()[i].get_graph()[*it].atom->z());
    //     }

    //     this->m_conformations_ensembles.push_back(std::vector<Conformation_type>());
    //     this->m_conformations_ensembles.back().push_back(Conformation_type());

    //     Conformation_traits::build(coords.size(), coords.begin(), coords.end(), this->m_conformations_ensembles.back().back());
    //     std::size_t j = i;
    //     char chain_id = molecular_system.get_model(Base::s_model_number).chains_begin()->chain_identifier();
    //     std::cerr << "before while" << std::endl;
    //     //TODO: What does this do ? Seem to look for a new chain_id ?
    //     while(chain_id != current_chain_id) {
    //       j++;
    //       chain_id = molecular_system.models().find(get_model(Base::s_model_number).chains_begin()->chain_identifier();
    //     }
    //     std::cerr << "after while" << std::endl;
    //     this->m_proteins.back().create_chain(chain_id, molecular_system.get_model(Base::s_model_number), this->m_structures.back()[i], this->m_conformations_ensembles.back().back());

    //     //TODO: reintroduce name of protein ?
    //     // boost::filesystem::path pdb_path(Base::s_file_names[pos]);
    //     // this->m_proteins.back().get_name() = pdb_path.stem().string();
    //   }
    //   return true;
    //   }

    template <class Protein_representation_, class Molecular_covalent_structure_builder_>
    bool
    T_Protein_representation_loader <Protein_representation_, Molecular_covalent_structure_builder_>::
    load_conformations(unsigned verbose, std::ostream& out) {
      std::cerr << Base::m_molecular_covalent_structures.size() << std::endl;
      for(auto& v_mcs : Base::m_molecular_covalent_structures) {
        m_conformations.push_back(std::vector<Conformation>());
        std::cerr << v_mcs.size() << std::endl;
        for(auto& mcs : v_mcs) {
          std::vector<typename Conformation_traits::FT> coords;
          for(auto it = mcs.particles_begin(); it != mcs.particles_end(); ++it) {
            coords.push_back(mcs.get_graph()[*it].atom->x());
            coords.push_back(mcs.get_graph()[*it].atom->y());
            coords.push_back(mcs.get_graph()[*it].atom->z());
            std::cerr << mcs.get_graph()[*it].chain_id << std::endl;
          }
          m_conformations.back().push_back(Conformation());
          Conformation_traits::build(coords.size(), coords.begin(), coords.end(), m_conformations.back().back());
        }
      }
      return true;
    }

    template <class Protein_representation_, class Molecular_covalent_structure_builder_>
    bool
    T_Protein_representation_loader <Protein_representation_, Molecular_covalent_structure_builder_>::
    check_options(std::string& message) const {

      Base::check_options(message);

      std::ostringstream oss;
      oss << "Error: ";
      return true;
    }

    template <class Protein_representation_, class Molecular_covalent_structure_builder_>
    bool
    T_Protein_representation_loader <Protein_representation_, Molecular_covalent_structure_builder_>::
    load_protein_representations(unsigned verbose, std::ostream& out) {
      return false;
    }

    template <class Protein_representation_, class Molecular_covalent_structure_builder_>
    bool
    T_Protein_representation_loader <Protein_representation_, Molecular_covalent_structure_builder_>::
    load(unsigned verbose, std::ostream& out) {

      std::string message;
      if(!this->check_options(message)) {
        std::cerr << message << std::endl;
        return false;
      }

      BBase::load_molecular_systems();
      Base::load_molecular_covalent_structures();

      this->load_conformations(verbose, out);
      this->load_protein_representations(verbose, out);

      if(verbose) {
        out << "Covalent Structure File Loader statistics: " << std::endl;
        this->statistics(out);
      }
      
      return true;
    }

    template <class Protein_representation_, class Molecular_covalent_structure_builder_>
    void
    T_Protein_representation_loader <Protein_representation_, Molecular_covalent_structure_builder_>::
    statistics(std::ostream& out){

      Base::statistics(out);

      out << "Number of loaded proteins: " << m_proteins.size() << std::endl;
      out << "Details for each protein :" << std::endl;

      for(unsigned i = 0; i < m_proteins.size(); ++i){
	      out << "-- structure " << (i+1) << ":" << std::endl;
	      m_proteins[i].statistics(out);
	    }
    }

  }// namespace IO
}// namespace SBL
