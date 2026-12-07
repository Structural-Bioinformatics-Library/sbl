#pragma once

#include "macros.h"

namespace SBL {
  namespace CSB {
    /*!
      \sbl_add_package_main_class{Molecular_system,
      \class Molecular_SS_bond,
      \brief A class representing a SS bond between two residues,
      \tparam System The class representing a molecular system\, providing the type definitions for its various components
      }
    */
    template<class System>
    class Molecular_SS_bond{
    public:
      typedef typename System::Model                    Model;
      typedef typename Model::Chain                     Chain;
      typedef typename System::Residue                  Residue;
      typedef typename Residue::Atom                    Atom;

      //Attributes

    private:

      System* system = nullptr;
      
    public:
      //common
      // NB: macro defined in   Core/Molecular_system/include/SBL/CSB/macros.h -- ack DECLARE_AND_ACCESS|ack define
      DECLARE_AND_ACCESS(index,int)
      DECLARE_AND_ACCESS(first_residue_name,std::string)
      DECLARE_AND_ACCESS(first_residue_chain,char)
      DECLARE_AND_ACCESS(first_residue_id,int)
      DECLARE_AND_ACCESS(first_residue_inscode,char)
      DECLARE_AND_ACCESS(second_residue_name,std::string)
      DECLARE_AND_ACCESS(second_residue_chain,char)
      DECLARE_AND_ACCESS(second_residue_id,int)
      DECLARE_AND_ACCESS(second_residue_inscode,char)
      //Construction

      public:
      Molecular_SS_bond(System* sys, int index, const std::string& first_residue_name, char first_residue_chain, int fist_residue_id, char first_residue_inscode, const std::string& second_residue_name, char second_residue_chain, int second_residue_id, char second_residue_inscode)
      : system(sys),
        index_(index),
        first_residue_name_(first_residue_name),
        first_residue_chain_(first_residue_chain),
        first_residue_id_(fist_residue_id),
        first_residue_inscode_(first_residue_inscode),
        second_residue_name_(second_residue_name),
        second_residue_chain_(second_residue_chain),
        second_residue_id_(second_residue_id),
        second_residue_inscode_(second_residue_inscode)
      {
      }

      //take informations from another data structure and complete with knowledge of the system
      Molecular_SS_bond(const Molecular_SS_bond<System>& other, System* sys)
        : system(sys),
          index_(other.index_),
          first_residue_name_(other.first_residue_name_),
          first_residue_chain_(other.first_residue_chain_),
          first_residue_id_(other.first_residue_id_),
          first_residue_inscode_(other.first_residue_inscode_),
          second_residue_name_(other.second_residue_name_),
          second_residue_chain_(other.second_residue_chain_),
          second_residue_id_(other.second_residue_id_),
          second_residue_inscode_(other.second_residue_inscode_)
      {
      }

      //queries
      //-------

    public:

      //! Returns the chain of the first residue of the bond in the given
      //! model :
      Chain& get_first_chain(int model = 1)
      {
        assert(this->system != nullptr);
        return this->system->get_model(model).get_or_create_chain(this->first_residue_chain_);
      }

      //! Returns the chain of the second residue of the bond in the given
      //! model :
      Chain& get_second_chain(int model = 1)
      {
        assert(this->system != nullptr);
        return this->system->get_model(model).get_or_create_chain(this->second_residue_chain_);
      }


      //! Returns the first residue of the bond in the given model :
      Residue& get_first_residue(int model = 1)
      {
       // xfc april 2025 return this->get_first_chain(model).get_or_create_residue(this->first_residue_name(),this->first_residue_id(), this->insertion_code);
	return this->get_first_chain(model).get_or_create_residue(this->first_residue_name(),this->first_residue_id(), this->first_residue_inscode());

      }

      //! Returns the second residue of the bond in the given model :
      Residue& get_second_residue(int model = 1)
      {
        // xfc april 2025 return this->get_second_chain(model).get_or_create_residue(this->second_residue_name_, this->second_residue_id_, this->insertion_code_);
	return this->get_second_chain(model).get_or_create_residue(this->second_residue_name_, this->second_residue_id_, this->second_residue_inscode());
      }

    };//end class Molecular_SS_bond
  }// namespace CSB
}// namespace SBL
