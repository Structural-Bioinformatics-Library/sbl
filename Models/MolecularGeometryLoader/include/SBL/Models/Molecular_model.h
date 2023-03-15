#pragma once

#include "macros.h"
#include "iterators.h"

#include <map>

namespace SBL {
/** A class representing a model.
 * \tparam System_ is a system (like ESBTL::Molecular_system for example).
 */
    template<class System_>
    class Molecular_model {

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
}// namespace SBL
