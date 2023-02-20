#pragma once

#include <map>
#include <set>
#include <list>
#include <cassert>
#include <string>
#include <iostream>

#include <boost/tuple/tuple.hpp>
#include <boost/iterator/filter_iterator.hpp>
#include <boost/iterator/transform_iterator.hpp>

#include "iterators.h"

#include "Molecular_chain.h"
#include "Molecular_residue.h"
#include "Molecular_atom.h"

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
        typedef Molecular_system<Items,Point> Self;
    public:
        typedef typename Items::template Molecular_model<Molecular_system,Point>::Type Model;
        typedef typename Items::template Molecular_chain<Molecular_system,Point>::Type Chain;
        typedef typename Items::template Molecular_atom<Molecular_system,Point>::Type  Atom;
        typedef typename Items::template Secondary_structure_element<Molecular_system,Point>::Type  Secondary_structure_element;
        typedef typename Items::template Molecular_residue<Molecular_system,Point>::Type Residue;

        typedef std::map<int,Model>                                                   Model_container;

        typedef typename Items::template   Molecular_SS_bond<Molecular_system,Point>::Type  SS_bond;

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
