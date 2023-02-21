#pragma once

#include "macros.h"

namespace SBL {
/** A class representing a secondary structure element.
 * \tparam System is a system (like ESBTL::Molecular_system for example).
 */
    template<class System>
    class Molecular_secondary_structure_element{
    public:
        typedef typename System::Model                    Model;
        typedef typename Model::Chain                     Chain;
        typedef typename System::Residue                  Residue;
        typedef typename Residue::Atom                    Atom;

        enum SSE_type {NONE_SSE_TYPE = 0, HELIX_TYPE = 1, SHEET_TYPE = 2};

        enum Helix_class {NONE_HELIX_CLASS = 0,
                          RIGHT_ALPHA_CLASS = 1, RIGHT_OMEGA_CLASS = 2, RIGHT_PI_CLASS = 3, RIGHT_GAMMA_CLASS = 4, RIGHT_THREE_TEN_CLASS = 5,
                          LEFT_ALPHA_CLASS = 6, LEFT_OMEGA_CLASS = 7, LEFT_GAMMA_CLASS = 8,
                          TWO_SEVEN_RIBOON_CLASS = 9, POLYPROLINE_CLASS = 10};

        enum Sheet_sense  {FIRST_STRAND_SENSE = 0, PARALLEL_SENSE = 1, ANTI_PARALLEL_SENSE = -1};

        class Has_residue_or_atom
        {
            const Molecular_secondary_structure_element<System>* sse_;
        public:
            Has_residue_or_atom(const Molecular_secondary_structure_element<System>* sse = NULL) : sse_(sse){}
            bool operator()(const Residue& res){return sse_->has_residue(res);}
            bool operator()(const Atom& atom){return sse_->has_atom(atom);}
        };

        /** \ingroup grp_iters*/
        typedef boost::filter_iterator<Has_residue_or_atom, typename Model::Residues_iterator>       Residues_iterator;
        /** \ingroup grp_iters*/
        typedef boost::filter_iterator<Has_residue_or_atom, typename Model::Residues_const_iterator> Residues_const_iterator;
        /** \ingroup grp_iters*/
        typedef boost::filter_iterator<Has_residue_or_atom, typename Model::Atoms_iterator>          Atoms_iterator;
        /** \ingroup grp_iters*/
        typedef boost::filter_iterator<Has_residue_or_atom, typename Model::Atoms_const_iterator>    Atoms_const_iterator;

        //Attributes

    private:

        System* system;

    public:

        //common
        DECLARE_AND_ACCESS(type,SSE_type)
        DECLARE_AND_ACCESS(identifier,std::string)
        DECLARE_AND_ACCESS(initial_residue_name,std::string)
        DECLARE_AND_ACCESS(initial_chain_identifier,char)
        DECLARE_AND_ACCESS(initial_residue_sequence_number,int)
        DECLARE_AND_ACCESS(initial_residue_insertion_code,char)
        DECLARE_AND_ACCESS(terminal_residue_name,std::string)
        DECLARE_AND_ACCESS(terminal_chain_identifier,char)
        DECLARE_AND_ACCESS(terminal_residue_sequence_number,int)
        DECLARE_AND_ACCESS(terminal_residue_insertion_code,char)

        private:

        //specific to helices
        DECLARE_AND_ACCESS(helix_serial_number,int)
        DECLARE_AND_ACCESS(helix_class,Helix_class)
        DECLARE_AND_ACCESS(helix_comment,std::string)
        DECLARE_AND_ACCESS(helix_length,int)

        //specific to sheets
        DECLARE_AND_ACCESS(sheet_strand,int)
        DECLARE_AND_ACCESS(sheet_num_strands,int)
        DECLARE_AND_ACCESS(sheet_sense,Sheet_sense)
        DECLARE_AND_ACCESS(sheet_current_strand_atom_name,std::string);
        DECLARE_AND_ACCESS(sheet_current_strand_residue_name,std::string);
        DECLARE_AND_ACCESS(sheet_current_strand_chain_identifier,char);
        DECLARE_AND_ACCESS(sheet_current_strand_residue_sequence_number,int);
        DECLARE_AND_ACCESS(sheet_current_strand_residue_insertion_code, char);
        DECLARE_AND_ACCESS(sheet_previous_strand_atom_name,std::string);
        DECLARE_AND_ACCESS(sheet_previous_strand_residue_name,std::string);
        DECLARE_AND_ACCESS(sheet_previous_strand_chain_identifier,char);
        DECLARE_AND_ACCESS(sheet_previous_strand_residue_sequence_number,int);
        DECLARE_AND_ACCESS(sheet_previous_strand_residue_insertion_code,char);

        //Construction

    public:

        template<class Line_format>
        Molecular_secondary_structure_element(const Line_format& line_format,const std::string& line)
            : system(NULL)
        {
            if(line_format.get_record_name(line).compare("HELIX") == 0)
            {
                type_ = HELIX_TYPE;
                helix_serial_number_ = line_format.get_helix_serial_number(line);
                helix_class_ = Helix_class(line_format.get_helix_class(line));
                helix_comment_ = line_format.get_helix_comment(line);
                helix_length_ = line_format.get_helix_length(line);
                initial_residue_name_ = line_format.get_helix_initial_residue_name(line);
                initial_chain_identifier_ = line_format.get_helix_initial_chain_identifier(line);
                initial_residue_sequence_number_ = line_format.get_helix_initial_residue_sequence_number(line);
                initial_residue_insertion_code_ = line_format.get_helix_initial_residue_insertion_code(line);
                terminal_residue_name_ = line_format.get_helix_terminal_residue_name(line);
                terminal_chain_identifier_ = line_format.get_helix_terminal_chain_identifier(line);
                terminal_residue_sequence_number_ = line_format.get_helix_terminal_residue_sequence_number(line);
                terminal_residue_insertion_code_ = line_format.get_helix_terminal_residue_insertion_code(line);
            }
            else if(line_format.get_record_name(line).compare("SHEET") == 0)
            {
                type_ = SHEET_TYPE;
                sheet_strand_ = line_format.get_sheet_strand(line);
                sheet_num_strands_ = line_format.get_sheet_num_strands(line);
                sheet_sense_ = Sheet_sense(line_format.get_sheet_sense(line));
                sheet_current_strand_atom_name_ = line_format.get_sheet_current_strand_atom_name(line);
                sheet_current_strand_residue_name_ = line_format.get_sheet_current_strand_residue_name(line);
                sheet_current_strand_chain_identifier_ = line_format.get_sheet_current_strand_chain_identifier(line);
                sheet_current_strand_residue_sequence_number_ = line_format.get_sheet_current_strand_residue_sequence_number(line);
                sheet_current_strand_residue_insertion_code_ = line_format.get_sheet_current_strand_residue_insertion_code(line);
                sheet_previous_strand_atom_name_ = line_format.get_sheet_previous_strand_atom_name(line);
                sheet_previous_strand_residue_name_ = line_format.get_sheet_previous_strand_residue_name(line);
                sheet_previous_strand_chain_identifier_ = line_format.get_sheet_previous_strand_chain_identifier(line);
                sheet_previous_strand_residue_sequence_number_ = line_format.get_sheet_previous_strand_residue_sequence_number(line);
                sheet_previous_strand_residue_insertion_code_ = line_format.get_sheet_previous_strand_residue_insertion_code(line);
                initial_residue_name_ = line_format.get_sheet_initial_residue_name(line);
                initial_chain_identifier_ = line_format.get_sheet_initial_chain_identifier(line);
                initial_residue_sequence_number_ = line_format.get_sheet_initial_residue_sequence_number(line);
                initial_residue_insertion_code_ = line_format.get_sheet_initial_residue_insertion_code(line);
                terminal_residue_name_ = line_format.get_sheet_terminal_residue_name(line);
                terminal_chain_identifier_ = line_format.get_sheet_terminal_chain_identifier(line);
                terminal_residue_sequence_number_ = line_format.get_sheet_terminal_residue_sequence_number(line);
                terminal_residue_insertion_code_ = line_format.get_sheet_terminal_residue_insertion_code(line);
            }
            else
                assert(false);

            identifier_ = line_format.get_sse_identifier(line);
        }

        //take informations from another data structure and complete with knowledge of the system
        Molecular_secondary_structure_element(const Molecular_secondary_structure_element<System>& other, System* sys)
            : system(sys),
              type_(other.type_),
              identifier_(other.identifier_),
              initial_residue_name_(other.initial_residue_name_),
              initial_chain_identifier_(other.initial_chain_identifier_),
              initial_residue_sequence_number_(other.initial_residue_sequence_number_),
              initial_residue_insertion_code_(other.initial_residue_insertion_code_),
              terminal_residue_name_(other.terminal_residue_name_),
              terminal_chain_identifier_(other.terminal_chain_identifier_),
              terminal_residue_sequence_number_(other.terminal_residue_sequence_number_),
              terminal_residue_insertion_code_(other.terminal_residue_insertion_code_)
        {
            if(type_ == HELIX_TYPE)
            {
                helix_serial_number_ = other.helix_serial_number_;
                helix_class_ = Helix_class(other.helix_class_);
                helix_comment_ = other.helix_comment_;
                helix_length_ = other.helix_length_;
            }
            else if(type_ == SHEET_TYPE)
            {
                sheet_strand_ = other.sheet_strand_;
                sheet_num_strands_ = other.sheet_num_strands_;
                sheet_sense_ = Sheet_sense(other.sheet_sense_);
                sheet_current_strand_atom_name_ = other.sheet_current_strand_atom_name_;
                sheet_current_strand_residue_name_ = other.sheet_current_strand_residue_name_;
                sheet_current_strand_chain_identifier_ = other.sheet_current_strand_chain_identifier_;
                sheet_current_strand_residue_sequence_number_ = other.sheet_current_strand_residue_sequence_number_;
                sheet_current_strand_residue_insertion_code_ = other.sheet_current_strand_residue_insertion_code_;
                sheet_previous_strand_atom_name_ = other.sheet_previous_strand_atom_name_;
                sheet_previous_strand_residue_name_ = other.sheet_previous_strand_residue_name_;
                sheet_previous_strand_chain_identifier_ = other.sheet_previous_strand_chain_identifier_;
                sheet_previous_strand_residue_sequence_number_ = other.sheet_previous_strand_residue_sequence_number_;
                sheet_previous_strand_residue_insertion_code_ = other.sheet_previous_strand_residue_insertion_code_;

            }
            else
                assert(false);
        }

        bool is_in_system(const System& sys)const{
            if(system != NULL)
                return sys.index() == system->index();
            else
                for(typename System::Models_const_iterator it = sys.models_begin(); it != sys.models_end(); it++)
                    if((*it).has_residue(this->initial_chain_identifier(), this->initial_residue_sequence_number(), this->initial_residue_insertion_code()))
                        return true;

            return false;
        }

        //queries
        //-------

    public:

        //! check if this sse has the residue with the input id, without checking the chain
        bool has_residue(int ressn,char insc=' ')const
        {
            if(ressn < this->initial_residue_sequence_number() || ressn > this->terminal_residue_sequence_number())
                return false;

            if(ressn == this->initial_residue_sequence_number() && insc < this->initial_residue_insertion_code())
                return false;

            if(ressn == this->terminal_residue_sequence_number() && insc > this->terminal_residue_insertion_code())
                return false;

            return true;

        }

        //! check if this sse has the residue with the input id, checking the chain
        bool has_residue(char ch_id, int ressn,char insc=' ')const
        {
            if(ch_id != this->initial_chain_identifier())
                return false;
            else
                return this->has_residue(ressn, insc);
        }

        //! check if this sse has the input residue
        bool has_residue(const Residue& res)const
        {
            return this->has_residue(res.chain_identifier(), res.residue_sequence_number(), res.insertion_code());
        }

        //! check if this sse has the input atom
        bool has_atom(const Atom& atom)const
        {
            return this->has_residue(atom.residue());
        }

        const Chain& chain(unsigned model = 1)const
        {
            return this->residues_begin(model)->chain();
        }

        //iterators
        //---------

    public:

        /** \ingroup grp_iters*/
        Residues_iterator residues_begin(unsigned model = 1)
        {
            assert(system != NULL);
            return Residues_iterator(Has_residue_or_atom(this), system->get_model(model).residues_begin(), system->get_model(model).residues_end());
        }
        /** \ingroup grp_iters*/
        Residues_iterator residues_end(unsigned model = 1)
        {
            assert(system != NULL);
            return Residues_iterator(Has_residue_or_atom(this), system->get_model(model).residues_end(), system->get_model(model).residues_end());
        }
        /** \ingroup grp_iters*/
        Residues_const_iterator residues_begin(unsigned model = 1)const
        {
            assert(system != NULL);
            const Model& M = system->get_model(model);
            return Residues_const_iterator(Has_residue_or_atom(this), M.residues_begin(), M.residues_end());
        }
        /** \ingroup grp_iters*/
        Residues_const_iterator residues_end(unsigned model = 1)const
        {
            assert(system != NULL);
            const Model& M = system->get_model(model);
            return Residues_const_iterator(Has_residue_or_atom(this), M.residues_end(), M.residues_end());
        }
        /** \ingroup grp_iters*/
        Atoms_iterator atoms_begin(unsigned model = 1)
        {
            assert(system != NULL);
            return Atoms_iterator(Has_residue_or_atom(this), system->get_model(model).atoms_begin(), system->get_model(model).atoms_end());
        }
        /** \ingroup grp_iters*/
        Atoms_iterator atoms_end(unsigned model = 1)
        {
            assert(system != NULL);
            return Atoms_iterator(Has_residue_or_atom(this), system->get_model(model).atoms_end(), system->get_model(model).atoms_end());
        }
        /** \ingroup grp_iters*/
        Atoms_const_iterator atoms_begin(unsigned model = 1)const
        {
            assert(system != NULL);
            return Atoms_const_iterator(Has_residue_or_atom(this), system->get_model(model).atoms_begin(), system->get_model(model).atoms_end());
        }
        /** \ingroup grp_iters*/
        Atoms_const_iterator atoms_end(unsigned model = 1)const
        {
            assert(system != NULL);
            return Atoms_const_iterator(Has_residue_or_atom(this), system->get_model(model).atoms_end(), system->get_model(model).atoms_end());
        }

    };//end class Molecular_secondary_structure_element
}// namespace SBL
