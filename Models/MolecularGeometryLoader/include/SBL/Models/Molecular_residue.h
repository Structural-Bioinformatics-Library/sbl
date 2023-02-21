#pragma once

#include "macros.h"

namespace SBL {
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

        void add_atom(int sn, const Atom&atom)
        {
            assert (atom_container_.find(sn)==atom_container_.end() || !"Two atoms with same serial numbers.");
            atom_container_.insert(std::make_pair(sn,atom));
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
}// namespace SBL
