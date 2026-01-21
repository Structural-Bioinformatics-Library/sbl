// Copyright (c) 2009-2010  INRIA Sophia-Antipolis (France).
// All rights reserved.
//
//This file is part of ESBTL.
//
//ESBTL is free software: you can redistribute it and/or modify
//it under the terms of the GNU General Public License as published by
//the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.
//
//ESBTL is distributed in the hope that it will be useful,
//but WITHOUT ANY WARRANTY; without even the implied warranty of
//MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//GNU General Public License for more details.
//
//You should have received a copy of the GNU General Public License
//along with ESBTL.  If not, see <http://www.gnu.org/licenses/>.
//
//
//Additional permission under GNU GPL version 3 section 7
//
//If you modify this Library, or any covered work, by linking or
//combining it with CGAL (or a modified version of that library), the
//licensors of this Library grant you additional permission to convey
//the resulting work. Corresponding Source for a non-source form of
//such a combination shall include the source code for the parts of CGAL
//used as well as that of the covered work. 
//
//
//
// Author(s)     :  Tom Dreyfus



#ifndef ESBTL_MOLECULAR_SYSTEM_WITH_SSE_H
#define ESBTL_MOLECULAR_SYSTEM_WITH_SSE_H

#include <ESBTL/molecular_system.h>

/** \defgroup grp_iters Iterators 
  * Iterators and functions offering iteration possibilities are gathered on this page.
  */

namespace ESBTL{

  template<class System> class Molecular_chain_with_SSE;
  template<class System> class Molecular_secondary_structure_element;
  template<class System> class Molecular_SS_bond;
  template<class System> class Molecular_residue_with_SSE;

/** An all-atom system items gathering wrappers including secondary structure elements
  * (needed to break the cyclic dependency) 
  * that allow to define a model, chain, residue and atom type
  * from the types Molecular_model, Molecular_chain, Molecular_residue and Molecular_atom respectively.
  */
struct System_items_with_SSE{
  template <class System,class Point>
  struct Model_wrapper{
    typedef Molecular_model<System>         Type;
  };
  
  template <class System,class Point>
  struct Chain_wrapper{
    typedef Molecular_chain_with_SSE<System>         Type;
  };
  
  template <class System,class Point>
  struct Secondary_structure_element_wrapper{
    typedef Molecular_secondary_structure_element<System>         Type;
  };
  
  template <class System,class Point>
  struct SS_bond_wrapper{
    typedef Molecular_SS_bond<System>         Type;
  };
  
  template <class System,class Point>
  struct Residue_wrapper{
    typedef Molecular_residue_with_SSE<System>       Type;
  };
  
  template <class System,class Point>
  struct Atom_wrapper{
    typedef Molecular_atom<System,Point>  Type;
  };  
};
  
/** 
  * A class representing a molecular system.
  * \tparam Items is a class gathering wrapper defining model, chain , residue and atom types (see Default_system_items or System_items_with_coarse_grain for example).
  * \tparam Point is a point type with coordinates const access methods x(), y() and z().
  */
template <class Point>
  class Molecular_system<System_items_with_SSE, Point> : public Molecular_system_base<System_items_with_SSE, Point> {
  typedef Molecular_system<System_items_with_SSE,Point>         Self;
  typedef Molecular_system_base<System_items_with_SSE, Point>   Base;
  typedef System_items_with_SSE                                 Items;
public:
  typedef typename Items::template Chain_wrapper<Self,Point>::Type  Chain;  
  typedef typename Items::template Residue_wrapper<Self,Point>::Type  Residue;  
  typedef typename Items::template Secondary_structure_element_wrapper<Self,Point>::Type  Secondary_structure_element;  
  typedef typename Items::template SS_bond_wrapper<Self,Point>::Type  SS_bond;
  
 Molecular_system(int index,std::string name="no_name"):Base(index, name){}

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

    return *added_sse;
  }
  
  template <class Line_format>
    SS_bond& add_ss_bond(const Line_format& line_format,const std::string& line){
    ss_bonds_.push_back(SS_bond(line_format, line, this));
    return ss_bonds_.back();
  }

  //Model_container& model_container(){return model_container_;}
private:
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

  enum SSE_type {NONE_SSE_TYPE, HELIX_TYPE, SHEET_TYPE};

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

};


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

};

/** A class representing a chain.
  * \tparam System is a system (like ESBTL::Molecular_system for example).
  */
template<class System>
  class Molecular_chain_with_SSE : public Molecular_chain<System>{

  typedef Molecular_chain_with_SSE<System> Self;
  typedef Molecular_chain<System> Base;
public:

  typedef typename Base::Residue Residue;
  typedef typename Base::Atom Atom;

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
  typedef  boost::filter_iterator<Is_in_chain,typename System::Sheet_identifiers_iterator>       Sheet_identifiers_iterator;
  typedef  boost::filter_iterator<Is_in_chain,typename System::Sheet_identifiers_const_iterator> Sheet_identifiers_const_iterator;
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
  class Molecular_residue_with_SSE : public Molecular_residue<System>{
  typedef Molecular_residue_with_SSE<System>      Self;
  typedef Molecular_residue<System>      Base;
public:
  typedef typename Base::Chain Chain;
  
  template<class Line_format>
    Molecular_residue_with_SSE(const Line_format& line_format, const std::string& line,const Chain& ch):Base(line_format, line, ch){}

 Molecular_residue_with_SSE(const std::string& resname,int index,char insc,const Chain& ch):Base(resname, index, insc, ch){}
};

}// namespace ESBTL

#endif //ESBTL_MOLECULAR_SYSTEM_WITH_SSE_H
