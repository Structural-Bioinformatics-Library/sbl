#pragma once

#include "macros.h"

namespace SBL {
/** A class representing a SS bond between two residues.
 * \tparam System is a system (like ESBTL::Molecular_system for example).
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

        System* system;

    public:

        //common
        DECLARE_AND_ACCESS(index,int)
        DECLARE_AND_ACCESS(first_residue_name,std::string)
        DECLARE_AND_ACCESS(first_residue_chain,char)
        DECLARE_AND_ACCESS(first_residue_id,int)
        DECLARE_AND_ACCESS(second_residue_name,std::string)
        DECLARE_AND_ACCESS(second_residue_chain,char)
        DECLARE_AND_ACCESS(second_residue_id,int)

        //Construction

        public:

        template<class Line_format>
        Molecular_SS_bond(const Line_format& line_format,const std::string& line, System* sys)
        : system(sys)
        {
            if(line_format.get_record_name(line).compare("SSBOND") == 0)
            {
                index_ = line_format.get_ssbond_index(line);
                first_residue_name_ = line_format.get_ssbond_first_residue_name(line);
                first_residue_chain_ = line_format.get_ssbond_first_residue_chain(line);
                first_residue_id_ = line_format.get_ssbond_first_residue_id(line);
                second_residue_name_ = line_format.get_ssbond_second_residue_name(line);
                second_residue_chain_ = line_format.get_ssbond_second_residue_chain(line);
                second_residue_id_ = line_format.get_ssbond_second_residue_id(line);
            }
            else
                assert(false);
        }

        //take informations from another data structure and complete with knowledge of the system
        Molecular_SS_bond(const Molecular_SS_bond<System>& other, System* sys)
            : system(sys),
              index_(other.index_),
              first_residue_name_(other.first_residue_name_),
              first_residue_chain_(other.first_residue_chain_),
              first_residue_id_(other.first_residue_id_),
              second_residue_name_(other.second_residue_name_),
              second_residue_chain_(other.second_residue_chain_),
              second_residue_id_(other.second_residue_id_)
        {
        }

        //queries
        //-------

    public:

        //! Returns the chain of the first residue of the bond in the given
        //! model :
        Chain& get_first_chain(int model = 1)
        {
            assert(this->system != NULL);
            return this->system->get_model(model).get_or_create_chain(this->first_residue_chain());
        }

        //! Returns the chain of the second residue of the bond in the given
        //! model :
        Chain& get_second_chain(int model = 1)
        {
            assert(this->system != NULL);
            return this->system->get_model(model).get_or_create_chain(this->second_residue_chain());
        }


        //! Returns the first residue of the bond in the given model :
        Residue& get_first_residue(int model = 1, char insertion_code = ' ')
        {
            return this->get_first_chain(model).get_or_create_residue(this->first_residue_name(),this->first_residue_id(), insertion_code);
        }

        //! Returns the second residue of the bond in the given model :
        Residue& get_second_residue(int model = 1, char insertion_code = ' ')
        {
            return this->get_second_chain(model).get_or_create_residue(this->second_residue_name(),this->second_residue_id(), insertion_code);
        }

    };//end class Molecular_SS_bond
}// namespace SBL
