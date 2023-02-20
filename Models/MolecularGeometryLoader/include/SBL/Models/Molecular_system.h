#pragma once

#include <map>
#include <set>
#include <list>
#include <vector>
#include <unordered_map>
#include <cassert>
#include <string>
#include <iostream>
#include <boost/tuple/tuple.hpp>
#include <boost/iterator/filter_iterator.hpp>
#include <boost/iterator/transform_iterator.hpp>

#include "iterators.h"
#include <ESBTL/constants.h>

/** \defgroup grp_iters Iterators
 * Iterators and functions offering iteration possibilities are gathered on this page.
 */
namespace SBL {

/**
 * A class representing a molecular system.
 * \tparam Items is a class gathering wrapper defining model, chain , residue and atom types (see Default_system_items or System_items_with_coarse_grain for example).
 * \tparam Point is a point type with coordinates const access methods x(), y() and z().
 */
    template <class Items,class Point>
    class Molecular_system{
        typedef Molecular_system<Items,Point>                                                 Self;
    public:
        typedef typename Items::template Molecular_model<Molecular_system,Point>::Type        Model;
        typedef typename Items::template Molecular_chain<Molecular_system,Point>::Type        Chain;
        typedef typename Items::template Molecular_atom<Molecular_system,Point>::Type         Atom;
        typedef typename Items::template Secondary_structure_element<Molecular_system,Point>::Type  Secondary_structure_element;
        typedef typename Items::template Molecular_residue<Molecular_system,Point>::Type      Residue;


        typedef std::map<int,Model>                                                   Model_container;

        typedef typename Items::template   SS_bond_wrapper<Molecular_system,Point>::Type  SS_bond;

        //iterators
        //---------
        static const Model& dereference (typename Model_container::const_iterator it) {return it->second;}
        static Model& dereference (typename Model_container::iterator it) {return it->second;}

        /** \ingroup grp_iters*/
        typedef internal::Model_iterator_from_system<Self,false>                        Models_iterator;
        /** \ingroup grp_iters*/
        typedef internal::Model_iterator_from_system<Self,true>                   Models_const_iterator;

        /** \ingroup grp_iters*/
        Models_iterator models_begin() {return Models_iterator(model_container_.begin()); }
        /** \ingroup grp_iters*/
        Models_iterator models_end()   {return Models_iterator(model_container_.end()); }
        /** \ingroup grp_iters*/
        Models_const_iterator models_begin() const {return Models_const_iterator(model_container_.begin());}
        /** \ingroup grp_iters*/
        Models_const_iterator models_end()   const {return Models_const_iterator(model_container_.end());  }
        //---------

        Molecular_system(int index,std::string name="no_name"):name_(name),index_(index),alternate_location_(' '){}

        bool has_no_model() const{
            return model_container_.empty();
        }

        bool has_model(int i) const{
            return model_container_.find(i)!=model_container_.end();
        }

        size_t number_of_models() const {
            return model_container_.size();
        }

        void set_altloc(char c) {alternate_location_=c;}

        //member variables
        //DECLARE_AND_ACCESS(model_container,Model_container)
        DECLARE_AND_ACCESS(name,std::string)
        DECLARE_AND_ACCESS(index,int)
        DECLARE_AND_ACCESS(alternate_location,char)

        //create the model if it does not exist
        Model& get_or_create_model(int i){
            typename Model_container::iterator itm=model_container_.find(i);
            if (itm==model_container_.end()){
                itm=model_container_.insert( std::make_pair(i,Model(i,*this)) ).first;
            }
            return itm->second;
        }

        Model& get_model(int i){
            typename Model_container::iterator itm=model_container_.find(i);
            if (itm==model_container_.end()){std::cerr <<"Cannot find model " << i << std::endl; exit(EXIT_FAILURE);}
            return itm->second;
        }

        const Model& get_model(int i)const{
            typename Model_container::const_iterator itm=model_container_.find(i);
            if (itm==model_container_.end()){std::cerr <<"Cannot find model " << i << std::endl; exit(EXIT_FAILURE);}
            return itm->second;
        }

        //SSE are added per system since they are independent from the NMR
        //model. However, it should be accessible from the molecular chain.
        Secondary_structure_element& add_secondary_structure_element(const Secondary_structure_element& sse){

            Secondary_structure_element* added_sse = NULL;

            if(sse.type() == Secondary_structure_element::HELIX_TYPE)
            {
                helix_container_.push_back(Secondary_structure_element(sse, this));
                added_sse = &helix_container_.back();
            }
            else if(sse.type() == Secondary_structure_element::SHEET_TYPE)
            {
                sheet_id_container_.insert(sse.identifier());
                typename std::multimap<std::string, std::list<Secondary_structure_element> >::iterator
                        it = sheet_container_.find(sse.identifier());
                if(it == sheet_container_.end())
                    it = sheet_container_.insert(std::make_pair(sse.identifier(), std::list<Secondary_structure_element>()));

                it->second.push_back(Secondary_structure_element(sse, this));
                added_sse = &it->second.back();
            }
            else
                assert(false);

            for(typename Model_container::const_iterator it = model_container_.begin(); it != model_container_.end(); it++)
                for(typename Secondary_structure_element::Residues_iterator jt = added_sse->residues_begin(it->first);  jt != added_sse->residues_end(it->first); jt++)
                    jt->set_sse(*added_sse);

            return *added_sse;
        }

        void add_ss_bond(SS_bond ss_bond) {
            ss_bonds_.push_back(ss_bond);
            return;
        }

        //Model_container& model_container(){return model_container_;}
    private:
        Model_container model_container_;
        std::list<Secondary_structure_element> helix_container_;
        std::multimap<std::string, std::list<Secondary_structure_element> > sheet_container_;
        std::set<std::string> sheet_id_container_;
        std::list<SS_bond> ss_bonds_;

    public:
        unsigned number_of_ss_bonds(void)const
        {
            return ss_bonds_.size();
        }

        //iterators
        //---------

    public:

        /** \ingroup grp_iters*/
        typedef typename std::list<Secondary_structure_element>::iterator       Helices_iterator;
        /** \ingroup grp_iters*/
        typedef typename std::list<Secondary_structure_element>::const_iterator Helices_const_iterator;

        /** \ingroup grp_iters*/
        typedef typename std::set<std::string>::iterator       Sheet_identifiers_iterator;
        /** \ingroup grp_iters*/
        typedef typename std::set<std::string>::const_iterator Sheet_identifiers_const_iterator;
        /** \ingroup grp_iters*/
        typedef typename std::list<Secondary_structure_element>::iterator       Sheet_iterator;
        /** \ingroup grp_iters*/
        typedef typename std::list<Secondary_structure_element>::const_iterator Sheet_const_iterator;

        /** \ingroup grp_iters*/
        typedef typename std::list<SS_bond>::iterator       SS_bonds_iterator;
        /** \ingroup grp_iters*/
        typedef typename std::list<SS_bond>::const_iterator SS_bonds_const_iterator;

        Chain& get_chain_from_sheet_identifier(const std::string& id)
        {
            assert(sheet_container_.find(id) != sheet_container_.end());
            return sheet_container_.find(id)->second.front().chain();
        }
        const Chain& get_chain_from_sheet_identifier(const std::string& id)const
        {
            assert(sheet_container_.find(id) != sheet_container_.end());
            return sheet_container_.find(id)->second.front().chain();
        }

        /** \ingroup grp_iters*/
        Helices_iterator helices_begin(void)
        {
            return helix_container_.begin();
        }

        /** \ingroup grp_iters*/
        Helices_iterator helices_end(void)
        {
            return helix_container_.end();
        }

        /** \ingroup grp_iters*/
        Helices_const_iterator helices_begin(void)const
        {
            return helix_container_.begin();
        }

        /** \ingroup grp_iters*/
        Helices_const_iterator helices_end(void)const
        {
            return helix_container_.end();
        }

        /** \ingroup grp_iters*/
        Sheet_identifiers_iterator sheet_identifiers_begin(void)
        {
            return sheet_id_container_.begin();
        }

        /** \ingroup grp_iters*/
        Sheet_identifiers_iterator sheet_identifiers_end(void)
        {
            return sheet_id_container_.end();
        }

        /** \ingroup grp_iters*/
        Sheet_identifiers_const_iterator sheet_identifiers_begin(void)const
        {
            return sheet_id_container_.begin();
        }

        /** \ingroup grp_iters*/
        Sheet_identifiers_const_iterator sheet_identifiers_end(void)const
        {
            return sheet_id_container_.end();
        }

        /** \ingroup grp_iters*/
        Sheet_iterator sheet_begin(const std::string& id)
        {
            assert(sheet_container_.find(id) != sheet_container_.end());
            return sheet_container_.find(id)->second.begin();
        }

        /** \ingroup grp_iters*/
        Sheet_iterator sheet_end(const std::string& id)
        {
            assert(sheet_container_.find(id) != sheet_container_.end());
            return sheet_container_.find(id)->second.end();
        }

        /** \ingroup grp_iters*/
        Sheet_const_iterator sheet_begin(const std::string& id)const
        {
            assert(sheet_container_.find(id) != sheet_container_.end());
            return sheet_container_.find(id)->second.begin();
        }

        /** \ingroup grp_iters*/
        Sheet_const_iterator sheet_end(const std::string& id)const
        {
            assert(sheet_container_.find(id) != sheet_container_.end());
            return sheet_container_.find(id)->second.end();
        }

        /** \ingroup grp_iters*/
        SS_bonds_const_iterator ss_bonds_begin(void)const
        {
            return ss_bonds_.begin();
        }

        /** \ingroup grp_iters*/
        SS_bonds_const_iterator ss_bonds_end(void)const
        {
            return ss_bonds_.end();
        }

        /** \ingroup grp_iters*/
        SS_bonds_iterator ss_bonds_begin(void)
        {
            return ss_bonds_.begin();
        }

        /** \ingroup grp_iters*/
        SS_bonds_iterator ss_bonds_end(void)
        {
            return ss_bonds_.end();
        }

    };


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

/** A class representing a model.
 * \tparam System_ is a system (like ESBTL::Molecular_system for example).
 */
    template<class System_>
    class Molecular_model{

    public:
        typedef System_                          System;
        typedef typename System::Chain           Chain;
        typedef std::map<char,Chain>             Chain_container;
    private:
        typedef Molecular_model<System_>         Self;
        const System& system_;
        Chain_container chain_container_;
    public:
        const System& system() const {return system_;}

        Molecular_model(int nbm,const System& sys):system_(sys),model_number_(nbm){}

        template <class Line_format>
        Chain& get_or_create_chain(const Line_format& line_format,const std::string& line){
            char ch=line_format.get_chain_identifier(line);
            typename Chain_container::iterator itch=chain_container_.find(ch);
            if (itch==chain_container_.end())
                itch=chain_container_.insert(std::make_pair(ch,Chain(line_format,line,*this))).first;
            return itch->second;
        }

        Chain& get_or_create_chain(char id){
            typename Chain_container::iterator itch=chain_container_.find(id);
            if (itch==chain_container_.end())
                itch=chain_container_.insert(std::make_pair(id,Chain(id,*this))).first;
            return itch->second;
        }

        bool has_chain(char id) const {
            typename Chain_container::const_iterator itch=chain_container_.find(id);
            return (itch!=chain_container_.end());
        }

        const Chain& get_chain(char id) const {
            typename Chain_container::const_iterator itch=chain_container_.find(id);
            assert (itch!=chain_container_.end());
            return itch->second;
        }

        bool has_residue(char ch_id,int ressn,char insc=' ') const {
            if(!has_chain(ch_id))
                return false;
            else
                return get_chain(ch_id).has_residue(ressn,insc);
        }

        const typename System::Residue& get_residue(char ch_id,int ressn,char insc=' ') const {
            return get_chain(ch_id).get_residue(ressn,insc);
        }

        const typename System::Atom& get_atom(char ch_id,int ressn,char insc,unsigned atom_sn) const {
            return get_chain(ch_id).get_residue(ressn,insc).get_atom(atom_sn);
        }

        size_t number_of_chains() const {
            return chain_container_.size();
        }

        size_t number_of_residues() const {
            size_t total=0;
            for (typename Chain_container::const_iterator it=chain_container_.begin();it!=chain_container_.end();++it)
                total+=it->second.number_of_residues();
            return total;
        }

        size_t number_of_atoms() const {
            size_t total=0;
            for (typename Chain_container::const_iterator it=chain_container_.begin();it!=chain_container_.end();++it)
                total+=it->second.number_of_atoms();
            return total;
        }
        //iterators
        //---------
        //functions needed by generic iterator in iterators.h
        static const Chain& dereference (typename Chain_container::const_iterator it) {return it->second;}
        static Chain& dereference (typename Chain_container::iterator it) {return it->second;}

        /** \ingroup grp_iters*/
        typedef internal::Chains_iterator_from_model<Self,true>  Chains_const_iterator;
        /** \ingroup grp_iters*/
        typedef internal::Chains_iterator_from_model<Self,false> Chains_iterator;

        /** \ingroup grp_iters*/
        Chains_iterator chains_begin() {return Chains_iterator(chain_container_.begin());}
        /** \ingroup grp_iters*/
        Chains_iterator chains_end()   {return Chains_iterator(chain_container_.end());}

        /** \ingroup grp_iters*/
        Chains_const_iterator chains_begin() const {return Chains_const_iterator(chain_container_.begin());}
        /** \ingroup grp_iters*/
        Chains_const_iterator chains_end()   const {return Chains_const_iterator(chain_container_.end());}

        /** \ingroup grp_iters*/
        typedef internal::Residues_iterator_from_model<Self,true>  Residues_const_iterator;
        /** \ingroup grp_iters*/
        typedef internal::Residues_iterator_from_model<Self,false> Residues_iterator;

        /** \ingroup grp_iters*/
        Residues_iterator residues_begin() {return Residues_iterator(*this);}
        Residues_iterator residues_end()   {return Residues_iterator(*this,true);}

        /** \ingroup grp_iters*/
        Residues_const_iterator residues_begin() const {return Residues_const_iterator(*this);}
        /** \ingroup grp_iters*/
        Residues_const_iterator residues_end()   const {return Residues_const_iterator(*this,true);}

        /** \ingroup grp_iters*/
        typedef internal::Atoms_iterator_from_model<Self,true>  Atoms_const_iterator;
        /** \ingroup grp_iters*/
        typedef internal::Atoms_iterator_from_model<Self,false> Atoms_iterator;

        /** \ingroup grp_iters*/
        Atoms_iterator atoms_begin() {return Atoms_iterator(*this);}
        /** \ingroup grp_iters*/
        Atoms_iterator atoms_end()   {return Atoms_iterator(*this,true);}

        /** \ingroup grp_iters*/
        Atoms_const_iterator atoms_begin() const {return Atoms_const_iterator(*this);}
        /** \ingroup grp_iters*/
        Atoms_const_iterator atoms_end()   const {return Atoms_const_iterator(*this,true);}
        //---------

        //DECLARE_AND_ACCESS(chain_container,Chain_container)
        DECLARE_AND_ACCESS(model_number,int)

    };

/** A class representing a chain.
 * \tparam System is a system (like ESBTL::Molecular_system for example).
 */
    template<class System>
    class Molecular_chain{
    public:
        typedef typename System::Residue                  Residue;
        typedef typename Residue::Atom                    Atom;
        /* struct hash_pair */
        /* { */
        /*   std::size_t operator()(const std::pair<int, char>&p)const */
        /*   { return p.first ^ std::hash<char>()(p.second);} */
        /* }; */
        /* typedef std::unordered_map<std::pair<int,char>,Residue, hash_pair>     Residue_container;      */
        typedef std::map<std::pair<int,char>,Residue>     Residue_container;
        typedef typename System::Model                    Model;
    private:
        typedef Molecular_chain<System>                   Self;
        const Model& model_;
        Residue_container residue_container_;
    public:

        template<class Line_format>
        Molecular_chain(const Line_format& line_format,const std::string& line, const Model& mod):
            model_(mod),
            chain_identifier_(line_format.get_chain_identifier(line)) {}

        Molecular_chain(char id, const Model& mod):model_(mod),chain_identifier_(id) {}

        const Model& model() const {return model_;}

        template<class Line_format>
        Residue& get_or_create_residue(const Line_format& line_format,const std::string& line){
            int ressn=line_format.get_residue_sequence_number(line);
            char insc=line_format.get_insertion_code(line);
            typename Residue_container::iterator it=residue_container_.find(std::make_pair(ressn,insc));
            if (it==residue_container_.end())
                it=residue_container_.insert( std::make_pair(std::make_pair(ressn,insc),Residue(line_format,line,*this) ) ).first;
            return it->second;
        }

        Residue& get_or_create_residue(const std::string& resname,int ressn,char insc){
            typename Residue_container::iterator it=residue_container_.find(std::make_pair(ressn,insc));
            if (it==residue_container_.end())
                it=residue_container_.insert( std::make_pair(std::make_pair(ressn,insc),Residue(resname,ressn,insc,*this) ) ).first;
            return it->second;
        }

        bool has_residue(int ressn,char insc=' ')const{
            typename Residue_container::const_iterator it=residue_container_.find(std::make_pair(ressn,insc));
            return (it!=residue_container_.end());
        }

        const Residue& get_residue(int ressn,char insc=' ')const{
            typename Residue_container::const_iterator it=residue_container_.find(std::make_pair(ressn,insc));
            assert (it!=residue_container_.end());
            return it->second;
        }

        const typename System::Atom get_atom(int ressn,char insc,unsigned atom_sn) const {
            return get_residue(ressn,insc).get_atom(atom_sn);
        }

        size_t number_of_residues() const {
            return residue_container_.size();
        }

        size_t number_of_atoms() const {
            size_t total=0;
            for (typename Residue_container::const_iterator it=residue_container_.begin();it!=residue_container_.end();++it)
                total+=it->second.number_of_atoms();
            return total;
        }

        //iterators
        //---------
        //functions needed by generic iterator in iterators.h
        static const Residue& dereference (typename Residue_container::const_iterator it) {return it->second;}
        static Residue& dereference (typename Residue_container::iterator it) {return it->second;}

        /** \ingroup grp_iters*/
        typedef internal::Residues_iterator_from_chain<Self,true>  Residues_const_iterator;
        /** \ingroup grp_iters*/
        typedef internal::Residues_iterator_from_chain<Self,false> Residues_iterator;

        /** \ingroup grp_iters*/
        Residues_iterator residues_begin() {return Residues_iterator(residue_container_.begin());}
        /** \ingroup grp_iters*/
        Residues_iterator residues_end()   {return Residues_iterator(residue_container_.end());}

        /** \ingroup grp_iters*/
        Residues_const_iterator residues_begin() const {return Residues_const_iterator(residue_container_.begin());}
        /** \ingroup grp_iters*/
        Residues_const_iterator residues_end()   const {return Residues_const_iterator(residue_container_.end());}

        /** \ingroup grp_iters*/
        typedef internal::Atoms_iterator_from_chain<Self,true>  Atoms_const_iterator;
        /** \ingroup grp_iters*/
        typedef internal::Atoms_iterator_from_chain<Self,false> Atoms_iterator;

        /** \ingroup grp_iters*/
        Atoms_iterator atoms_begin() {return Atoms_iterator(*this);}
        /** \ingroup grp_iters*/
        Atoms_iterator atoms_end()   {return Atoms_iterator(*this,true);}

        /** \ingroup grp_iters*/
        Atoms_const_iterator atoms_begin() const {return Atoms_const_iterator(*this);}
        /** \ingroup grp_iters*/
        Atoms_const_iterator atoms_end()   const {return Atoms_const_iterator(*this,true);}
        //-------

        DECLARE_AND_ACCESS(chain_identifier,char)

        //SSE manipulators

        //types

        public:

        typedef typename System::Secondary_structure_element      Secondary_structure_element;

        class Is_in_chain
        {
            const Self* self_;
        public:
            Is_in_chain(const Self* self = NULL) : self_(self){}
            inline bool operator()(const Secondary_structure_element& sse)const{assert(self_ != NULL); return sse.chain().chain_identifier() == self_->chain_identifier();}
            inline bool operator()(const std::string& id)const{assert(self_ != NULL); return self_->model().system().get_chain_from_sheet_identifier(id).chain_identifier() == self_->chain_identifier();}
        };

        typedef boost::filter_iterator<Is_in_chain,typename System::Helices_iterator> Helices_iterator;
        typedef boost::filter_iterator<Is_in_chain,typename System::Helices_const_iterator> Helices_const_iterator;
        typedef boost::filter_iterator<Is_in_chain,typename System::Sheet_identifiers_iterator>       Sheet_identifiers_iterator;
        typedef boost::filter_iterator<Is_in_chain,typename System::Sheet_identifiers_const_iterator> Sheet_identifiers_const_iterator;
        typedef boost::filter_iterator<Is_in_chain,typename System::Sheet_iterator>   Sheet_iterator;
        typedef boost::filter_iterator<Is_in_chain,typename System::Sheet_const_iterator> Sheet_const_iterator;

        //queries

    public:

        Secondary_structure_element* get_secondary_structure_element_of(const Residue& res)
        {
            if(res.chain().chain_identifier() != this->chain_identifier())
                return NULL;
            for(Helices_iterator it = this->helices_begin(); it != this->helices_end(); it++)
                if((*it).has_residue(res))
                    return &*it;

            for(Sheet_identifiers_iterator it = this->sheet_identifiers_begin(); it != this->sheet_identifiers_end(); it++)
                for(Sheet_iterator jt = this->sheet_begin(*it); jt != this->sheet_end(*it); jt++)
                    if((*jt).has_residue(res))
                        return &*jt;
            return NULL;
        }

        const Secondary_structure_element* get_secondary_structure_element_of(const Residue& res)const
        {
            if(res.chain().chain_identifier() != this->chain_identifier())
                return NULL;
            for(Helices_const_iterator it = this->helices_begin(); it != this->helices_end(); it++)
                if((*it).has_residue(res))
                    return &*it;

            for(Sheet_identifiers_const_iterator it = this->sheet_identifiers_begin(); it != this->sheet_identifiers_end(); it++)
                for(Sheet_const_iterator jt = this->sheet_begin(*it); jt != this->sheet_end(*it); jt++)
                    if((*jt).has_residue(res))
                        return &*jt;
            return NULL;
        }

        Secondary_structure_element* get_secondary_structure_element_of(const Atom& atom)
        {
            if(atom.residue().chain().chain_identifier() != this->chain_identifier())
                return NULL;
            for(Helices_iterator it = this->helices_begin(); it != this->helices_end(); it++)
                if((*it).has_atom(atom))
                    return &*it;

            for(Sheet_identifiers_iterator it = this->sheet_identifiers_begin(); it != this->sheet_identifiers_end(); it++)
                for(Sheet_iterator jt = this->sheet_begin(*it); jt != this->sheet_end(*it); jt++)
                    if((*jt).has_atom(atom))
                        return &*jt;
            return NULL;
        }

        const Secondary_structure_element* get_secondary_structure_element_of(const Atom& atom)const
        {
            if(atom.residue().chain().chain_identifier() != this->chain_identifier())
                return NULL;
            for(Helices_const_iterator it = this->helices_begin(); it != this->helices_end(); it++)
                if((*it).has_atom(atom))
                    return &*it;

            for(Sheet_identifiers_const_iterator it = this->sheet_identifiers_begin(); it != this->sheet_identifiers_end(); it++)
                for(Sheet_const_iterator jt = this->sheet_begin(*it); jt != this->sheet_end(*it); jt++)
                    if((*jt).has_atom(atom))
                        return &*jt;
            return NULL;
        }

        //iterators

    public:

        /** \ingroup grp_iters*/
        Helices_iterator helices_begin(void)
        {
            return Helices_iterator(Is_in_chain(this),
                    const_cast<System&>(this->model().system()).helices_begin(),
                    const_cast<System&>(this->model().system()).helices_end());
        }

        /** \ingroup grp_iters*/
        Helices_iterator helices_end(void)
        {
            return Helices_iterator(Is_in_chain(this),
                    const_cast<System&>(this->model().system()).helices_end(),
                    const_cast<System&>(this->model().system()).helices_end());
        }

        /** \ingroup grp_iters*/
        Helices_const_iterator helices_begin(void)const
        {
            return Helices_const_iterator(Is_in_chain(this),
                    this->model().system().helices_begin(),
                    this->model().system().helices_end());
        }

        /** \ingroup grp_iters*/
        Helices_const_iterator helices_end(void)const
        {
            return Helices_const_iterator(Is_in_chain(this),
                    this->model().system().helices_end(),
                    this->model().system().helices_end());
        }

        /** \ingroup grp_iters*/
        Sheet_identifiers_iterator sheet_identifiers_begin(void)
        {
            return Sheet_identifiers_iterator(Is_in_chain(this),
                    const_cast<System&>(this->model().system()).sheet_identifiers_begin(),
                    const_cast<System&>(this->model().system()).sheet_identifiers_end());
        }

        /** \ingroup grp_iters*/
        Sheet_identifiers_iterator sheet_identifiers_end(void)
        {
            return Sheet_identifiers_iterator(Is_in_chain(this),
                    const_cast<System&>(this->model().system()).sheet_identifiers_end(),
                    const_cast<System&>(this->model().system()).sheet_identifiers_end());
        }

        /** \ingroup grp_iters*/
        Sheet_identifiers_const_iterator sheet_identifiers_begin(void)const
        {
            return Sheet_identifiers_iterator(Is_in_chain(this),
                    this->model().system().sheet_identifiers_begin(),
                    this->model().system().sheet_identifiers_end());
        }

        /** \ingroup grp_iters*/
        Sheet_identifiers_const_iterator sheet_identifiers_end(void)const
        {
            return Sheet_identifiers_iterator(Is_in_chain(this),
                    this->model().system().sheet_identifiers_end(),
                    this->model().system().sheet_identifiers_end());
        }

        /** \ingroup grp_iters*/
        Sheet_iterator sheet_begin(const std::string& id)
        {
            return Sheet_iterator(Is_in_chain(this),
                    const_cast<System&>(this->model().system()).sheet_begin(id),
                    const_cast<System&>(this->model().system()).sheet_end(id));
        }

        /** \ingroup grp_iters*/
        Sheet_iterator sheet_end(const std::string& id)
        {
            return Sheet_iterator(Is_in_chain(this),
                    const_cast<System&>(this->model().system()).sheet_end(id),
                    const_cast<System&>(this->model().system()).sheet_end(id));
        }

        /** \ingroup grp_iters*/
        Sheet_const_iterator sheet_begin(const std::string& id)const
        {
            return Sheet_const_iterator(Is_in_chain(this),
                    this->model().system().sheet_begin(id),
                    this->model().system().sheet_end(id));
        }

        /** \ingroup grp_iters*/
        Sheet_const_iterator sheet_end(const std::string& id)const
        {
            return Sheet_const_iterator(Is_in_chain(this),
                    this->model().system().sheet_end(id),
                    this->model().system().sheet_end(id));
        }
    };

/** A class representing a residue.
 * \tparam System is a system (like ESBTL::Molecular_system for example).
 */
    template<class System>
    class Molecular_residue{
    public:
        typedef typename System::Atom          Atom;
        typedef std::map<unsigned,Atom>        Atom_container;
        typedef typename System::Chain         Chain;
        typedef typename System::Secondary_structure_element Secondary_structure_element;
        //typedef typename Secondary_structure_element::SSE_type SSE_type;

    private:
        typedef Molecular_residue<System>      Self;
        const Chain& chain_;
        const Secondary_structure_element* sse_;

    protected:
        Atom_container atom_container_;
    public:
        const Chain& chain() const {return chain_;}
        char chain_identifier() const {return chain_.chain_identifier();}
        void set_sse(const Secondary_structure_element& sse){sse_=&sse;}
        int sse_type()const{
            //SSE_type sse_type() const {
            if(sse_ == NULL)
                return Secondary_structure_element::NONE_SSE_TYPE;
            else
                return sse_->type();
        }
        //XRT: MODIFIED THIS FOR THE MOMENT, DISCUSS WITH TOM
        const Secondary_structure_element* sse() const {/* assert(sse_type() != Secondary_structure_element::NONE_SSE_TYPE); */return sse_;}

        template<class Line_format>
        Molecular_residue(const Line_format& line_format, const std::string& line,const Chain& ch):
            chain_(ch),
            sse_(NULL),
            residue_name_(line_format.get_residue_name(line)),
            residue_sequence_number_(line_format.get_residue_sequence_number(line)),
            insertion_code_(line_format.get_insertion_code(line)){}

        Molecular_residue(const std::string& resname,int index,char insc,const Chain& ch):
            chain_(ch),sse_(NULL),residue_name_(resname),residue_sequence_number_(index),insertion_code_(insc){}

        template<class Line_format>
        void add_atom(const Line_format& line_format, const std::string& line)
        {
            unsigned sn=line_format.get_atom_serial_number(line);
            assert (atom_container_.find(sn)==atom_container_.end() || !"Two atoms with same serial numbers.");
            atom_container_.insert(std::make_pair(sn,Atom(line_format,line,*this)));
        }

        size_t number_of_atoms() const {
            return atom_container_.size();
        }

        const Atom& get_atom(unsigned sn) const {
            typename Atom_container::const_iterator  it=atom_container_.find(sn);
            assert(atom_container_.find(sn)!=atom_container_.end());
            return it->second;
        }

        //iterators
        //---------
        //functions needed by generic iterator in iterators.h
        static const Atom& dereference (typename Atom_container::const_iterator it) {return it->second;}
        static Atom& dereference (typename Atom_container::iterator it) {return it->second;}

        /** \ingroup grp_iters*/
        typedef internal::Atoms_iterator_from_residue<Self,true>  Atoms_const_iterator;
        /** \ingroup grp_iters*/
        typedef internal::Atoms_iterator_from_residue<Self,false> Atoms_iterator;

        /** \ingroup grp_iters*/
        Atoms_iterator atoms_begin() {return Atoms_iterator(atom_container_.begin(),atom_container_.end());}
        /** \ingroup grp_iters*/
        Atoms_iterator atoms_end()   {return Atoms_iterator(atom_container_.end());}

        /** \ingroup grp_iters*/
        Atoms_const_iterator atoms_begin() const {return Atoms_const_iterator(atom_container_.begin(),atom_container_.end());}
        /** \ingroup grp_iters*/
        Atoms_const_iterator atoms_end()   const {return Atoms_const_iterator(atom_container_.end());}
        //-------

        DECLARE_AND_ACCESS(residue_name,std::string)
        DECLARE_AND_ACCESS(residue_sequence_number,int)
        DECLARE_AND_ACCESS(insertion_code,char)
    };


/** A class representing an atom.
 * \tparam System_ is a system (like ESBTL::Molecular_system for example).
 * \tparam Point is a point type with coordinates const access methods x(), y() and z().
 */
    template<class System_,class Point>
    class Molecular_atom: public Point{
    public:
        typedef System_                                      System;
        typedef Point                                        Point_3;
        typedef typename Point::Rep::R::FT                   FT;
        typedef typename System::Residue                     Residue;

    private:
        const Residue* residue_;

    public:

        /* Molecular_atom(const Molecular_atom& other): */
        /*   Point(other), */
        /*     residue_(other.residue_), */
        /*   is_hetatm_(other.is_hetatm_), */
        /*   atom_serial_number_(other.atom_serial_number_), */
        /*   atom_name_(other.atom_name_), */
        /*   alternate_location_(other.alternate_location_), */
        /*   occupancy_(other.occupancy_), */
        /*   temperature_factor_(other.temperature_factor_), */
        /*   element_(other.element_), */
        /*   charge_(other.charge_) */
        /* { */
        /* } */

        Molecular_atom():Point(),residue_(NULL){}
        //TODO should use the number type of the Point
        Molecular_atom(const FT& x, const FT& y, const FT& z):Point(x,y,z),residue_(NULL){}

        //System functions
        int system_index() const {return residue_->chain().model().system().index();};

        //Chain functions
        char chain_identifier() const {return residue_->chain().chain_identifier();}
        //Residue functions
        const Residue& residue() const {return *residue_;}
        const std::string& residue_name() const {return residue_->residue_name();}
        int residue_sequence_number() const {return residue_->residue_sequence_number();}
        char insertion_code() const {return residue_->insertion_code();}

        //member variables
        DECLARE_AND_ACCESS(is_hetatm,bool)
        DECLARE_AND_ACCESS(atom_serial_number,int)
        DECLARE_AND_ACCESS(atom_name,std::string)
        DECLARE_AND_ACCESS(alternate_location,char)
        DECLARE_AND_ACCESS(occupancy,double)
        DECLARE_AND_ACCESS(temperature_factor,double)
        DECLARE_AND_ACCESS(element,std::string)
        DECLARE_AND_ACCESS(charge,int)
    };

//global access functions
//for chains
    template <class System>
    char get_chain_identifier(const Molecular_chain<System>& c) {return c.chain_identifier();}
//for residues
    template <class System>
    const std::string& get_residue_name(const Molecular_residue<System>& r) {return r.residue_name();}
    template <class System>
    int get_residue_sequence_number(const Molecular_residue<System>& r) {return r.residue_sequence_number();}
    template <class System>
    char get_insertion_code(const Molecular_residue<System>& r) {return r.insertion_code();}
//for atoms
    template <class System,class Point>
    bool get_is_hetatm(const Molecular_atom<System,Point>& a) {return a.is_hetatm() ;}
    template <class System,class Point>
    int get_atom_serial_number(const Molecular_atom<System,Point>& a) {return a.atom_serial_number() ;}
    template <class System,class Point>
    const std::string& get_atom_name(const Molecular_atom<System,Point>& a) {return a.atom_name() ;}
    template <class System,class Point>
    char get_alternate_location(const Molecular_atom<System,Point>& a) {return a.alternate_location() ;}
    template <class System,class Point>
    double get_occupancy(const Molecular_atom<System,Point>& a) {return a.occupancy() ;}
    template <class System,class Point>
    double get_temperature_factor(const Molecular_atom<System,Point>& a) {return a.temperature_factor() ;}
    template <class System,class Point>
    const std::string& get_element(const Molecular_atom<System,Point>& a) {return a.element() ;}
    template <class System,class Point>
    int get_charge(const Molecular_atom<System,Point>& a) {return a.charge() ;}
    template <class System,class Point>
    char get_chain_identifier(const Molecular_atom<System,Point>& a) {return a.chain_identifier() ;}
    template <class System,class Point>
    const std::string& get_residue_name(const Molecular_atom<System,Point>& a) {return a.residue_name() ;}
    template <class System,class Point>
    int get_residue_sequence_number(const Molecular_atom<System,Point>& a) {return a.residue_sequence_number() ;}
    template <class System,class Point>
    char get_insertion_code(const Molecular_atom<System,Point>& a) {return a.insertion_code() ;}
    template <class System,class Point>
    char get_x(const Molecular_atom<System,Point>& a) {return a.x() ;}
    template <class System,class Point>
    char get_y(const Molecular_atom<System,Point>& a) {return a.y() ;}
    template <class System,class Point>
    char get_z(const Molecular_atom<System,Point>& a) {return a.z() ;}

}// namespace SBL
