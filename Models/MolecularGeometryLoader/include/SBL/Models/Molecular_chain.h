#pragma once

#include "macros.h"

namespace SBL {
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
}// namespace SBL
