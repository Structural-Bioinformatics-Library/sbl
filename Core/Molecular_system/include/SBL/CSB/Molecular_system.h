#pragma once

#include <map>
#include <set>
#include <list>
#include <cassert>
#include <string>
#include <iostream>

#include <boost/iterator/filter_iterator.hpp>
#include <boost/iterator/transform_iterator.hpp>

#include "macros.h"
#include "iterators.h"
#include "coarse_grain.h"

namespace SBL {
  namespace CSB {
    /*!
      \sbl_add_package_main_class{Molecular_system,
      \class Molecular_system,
      \brief A class representing a molecular system,
      \tparam Items The class that provides the type definitions for different components of the molecular system
      \tparam Point A point type with coordinates and const access methods x()\, y()\, and z()
      }
    */
    template <class Items, class Point>
    class Molecular_system{
      typedef Molecular_system<Items, Point> Self;
    public:
      // Type definitions for different components of the molecular system
      typedef typename Items::template Model_wrapper<Molecular_system,Point>::Type Model;
      typedef typename Items::template Chain_wrapper<Molecular_system,Point>::Type Chain;
      typedef typename Items::template Atom_wrapper<Molecular_system,Point>::Type  Atom;
      typedef typename Items::template Residue_wrapper<Molecular_system,Point>::Type Residue;

      typedef typename Items::template Secondary_structure_element_wrapper<Molecular_system,Point>::Type  Secondary_structure_element;
      typedef typename Items::template SS_bond_wrapper<Molecular_system,Point>::Type  SS_bond;

      typedef std::map<int, Model> Model_container;

      /*!
       * \brief Constructs a Molecular_system object.
       *
       * \param index The index of the molecular system.
       * \param name (Optional) The name of the molecular system. Defaults to "no_name" if not provided.
       *
       * \return A Molecular_system object.
       */
      Molecular_system(int index,std::string name="no_name") : name_(name),index_(index),alternate_location_(' '){}

      /*!
       * \brief Check if the Molecular_system has at least a model or none.
       * \return True if the Molecular_system has none, false if it has at least one model.
       */
      bool has_no_model() const{
        return model_container_.empty();
      }

      /*!
       * \brief Check if the Molecular_system has a model with the specified index.
       * \param i The index of the model to check.
       * \return True if the Molecular_system has a model with the specified index, false otherwise.
       */
      bool has_model(int i) const{
        return model_container_.find(i)!=model_container_.end();
      }

      /*!
       * \brief Get the number of models in the Molecular_system.
       * \return The number of models in the Molecular_system.
       */
      size_t number_of_models() const {
        return model_container_.size();
      }

      DECLARE_AND_ACCESS(name,std::string)
      DECLARE_AND_ACCESS(index,int)
      DECLARE_AND_ACCESS(alternate_location,char)

      /*!
       * \brief Get or create a model with the specified index.
       * If the model does not exist, it will be created empty and added to the Molecular_system.
       * \param i The index of the model.
       * \return A reference to the model with the specified index.
       */
      Model& get_or_create_model(int i){
        typename Model_container::iterator itm=model_container_.find(i);
        if (itm==model_container_.end()){
          itm=model_container_.insert( std::make_pair(i,Model(i,*this)) ).first;
        }
        return itm->second;
      }

      /*!
       * \brief Get the model with the specified index.
       * \param i The index of the model to retrieve.
       * \return A reference to the model with the specified index.
       * \throw std::runtime_error If the model with the specified index does not exist.
       */
      Model& get_model(int i){
        typename Model_container::iterator itm=model_container_.find(i);
        if (itm==model_container_.end()){std::cerr <<"Cannot find model " << i << std::endl; exit(EXIT_FAILURE);}
        return itm->second;
      }

      /*!
       * \brief Get the model with the specified index (const version).
       * \param i The index of the model to retrieve.
       * \return A const reference to the model with the specified index.
       * \throw std::runtime_error If the model with the specified index does not exist.
       */
      const Model& get_model(int i) const{
        typename Model_container::const_iterator itm=model_container_.find(i);
        if (itm==model_container_.end()){std::cerr <<"Cannot find model " << i << std::endl; exit(EXIT_FAILURE);}
        return itm->second;
      }

      /*!
       * \brief Add a Secondary_structure_element to the Molecular_system.
       * The Secondary_structure_element can be a helix or a sheet.
       * SSE are added per system since they are independent from the NMR model.
       * However, it should be accessible from the Molecular_chain.
       * \param sse The Secondary_structure_element to add.
       * \return A reference to the added Secondary_structure_element.
       */
      Secondary_structure_element& add_secondary_structure_element(const Secondary_structure_element& sse){

        Secondary_structure_element* added_sse = nullptr;

        if(sse.type() == Secondary_structure_element::HELIX_TYPE) {
          helix_container_.push_back(Secondary_structure_element(sse, this));
          added_sse = &helix_container_.back();
        } else if(sse.type() == Secondary_structure_element::SHEET_TYPE) {
          sheet_id_container_.insert(sse.identifier());
          typename std::multimap<std::string, std::list<Secondary_structure_element> >::iterator it = sheet_container_.find(sse.identifier());
          if(it == sheet_container_.end()) {
            it = sheet_container_.insert(std::make_pair(sse.identifier(), std::list<Secondary_structure_element>()));
          }
          it->second.push_back(Secondary_structure_element(sse, this));
          added_sse = &it->second.back();
        } else {
          assert(false);
        }

        for(typename Model_container::const_iterator it = model_container_.begin(); it != model_container_.end(); it++) {
          for(typename Secondary_structure_element::Residues_iterator jt = added_sse->residues_begin(it->first);  jt != added_sse->residues_end(it->first); jt++) {
            jt->set_sse(*added_sse);
          }
        }
        return *added_sse;
      }
      /*!
       * @brief Adds an SS_bond (Disulfide bond) to the system.
       * @param ss_bond The SS_bond (Disulfide bond) to add.
       */
      void add_ss_bond(SS_bond ss_bond) {
        ss_bonds_.push_back(ss_bond);
        return;
      }

      /*!
       * @brief Returns a const reference to the model container.
       * @details To retrieve the Molecular_model with smallest id of a Molecular_system object
       * auto& model = (molecular_system->models().begin())->second;
       * @return The const reference to the model container.
       */
      const Model_container& models() const {return model_container_;}
      /*!
       * @brief Returns a reference to the model container.
       * @return The reference to the model container.
       */
      Model_container& models() {return model_container_;}

    private:
      Model_container model_container_;
      std::list<Secondary_structure_element> helix_container_;
      std::multimap<std::string, std::list<Secondary_structure_element> > sheet_container_;
      std::set<std::string> sheet_id_container_;
      std::list<SS_bond> ss_bonds_;

    public:
      /*!
       * @brief Returns the number of SS_bond (Disulfide bond) in the system.
       * @return The number of SS_bond (Disulfide bond).
       */
      unsigned number_of_ss_bonds(void)const {
        return ss_bonds_.size();
      }
      /*!
       * @brief Returns the container of SS_bond (Disulfide bond)
       * @return A const reference to the container of SS_bond (Disulfide bond)
       */
      const std::list<SS_bond>& get_ss_bonds(void) const {
        return ss_bonds_;
      }

    public:
      /*!
       * @brief Returns a reference to the Chain associated with the given sheet identifier.
       * @param id The identifier of the sheet.
       * @return A reference to the Chain associated with the sheet identifier.
       * @note This function assumes that the sheet identifier exists in the Molecular_system, or triggers an assertion.
       */
      Chain& get_chain_from_sheet_identifier(const std::string& id)
      {
        assert(sheet_container_.find(id) != sheet_container_.end());
        return sheet_container_.find(id)->second.front().chain();
      }

      /*!
       * @brief Returns a const reference to the Chain associated with the given sheet identifier.
       * @param id The identifier of the sheet.
       * @return A const reference to the Chain associated with the sheet identifier.
       * @note This function assumes that the sheet identifier exists in the Molecular_system, or triggers an assertion.
       */
      const Chain& get_chain_from_sheet_identifier(const std::string& id)const
      {
        assert(sheet_container_.find(id) != sheet_container_.end());
        return sheet_container_.find(id)->second.front().chain();
      }

      static const Model& dereference (typename Model_container::const_iterator it) {return it->second;}
      static Model& dereference (typename Model_container::iterator it) {return it->second;}

      typedef typename std::list<Secondary_structure_element>::iterator       Helices_iterator;
      typedef typename std::list<Secondary_structure_element>::const_iterator Helices_const_iterator;
      typedef typename std::set<std::string>::iterator Sheet_identifiers_iterator;
      typedef typename std::set<std::string>::const_iterator Sheet_identifiers_const_iterator;
      typedef typename std::list<Secondary_structure_element>::iterator Sheet_iterator;
      typedef typename std::list<Secondary_structure_element>::const_iterator Sheet_const_iterator;
      typedef typename std::list<SS_bond>::iterator SS_bonds_iterator;
      typedef typename std::list<SS_bond>::const_iterator SS_bonds_const_iterator;

      Helices_iterator helices_begin(void) { return helix_container_.begin(); }
      Helices_iterator helices_end(void) { return helix_container_.end(); }
      Helices_const_iterator helices_begin(void) const { return helix_container_.begin(); }
      Helices_const_iterator helices_end(void) const { return helix_container_.end(); }

      Sheet_identifiers_iterator sheet_identifiers_begin(void) { return sheet_id_container_.begin(); }
      Sheet_identifiers_iterator sheet_identifiers_end(void) { return sheet_id_container_.end(); }
      Sheet_identifiers_const_iterator sheet_identifiers_begin(void) const { return sheet_id_container_.begin(); }
      Sheet_identifiers_const_iterator sheet_identifiers_end(void) const { return sheet_id_container_.end(); }

      Sheet_iterator sheet_begin(const std::string& id) {
        assert(sheet_container_.find(id) != sheet_container_.end());
        return sheet_container_.find(id)->second.begin();
      }
      Sheet_iterator sheet_end(const std::string& id)
      {
        assert(sheet_container_.find(id) != sheet_container_.end());
        return sheet_container_.find(id)->second.end();
      }

      Sheet_const_iterator sheet_begin(const std::string& id)const
      {
        assert(sheet_container_.find(id) != sheet_container_.end());
        return sheet_container_.find(id)->second.begin();
      }
      Sheet_const_iterator sheet_end(const std::string& id)const
      {
        assert(sheet_container_.find(id) != sheet_container_.end());
        return sheet_container_.find(id)->second.end();
      }

      SS_bonds_const_iterator ss_bonds_begin(void) const { return ss_bonds_.begin(); }
      SS_bonds_const_iterator ss_bonds_end(void) const { return ss_bonds_.end(); }
      SS_bonds_iterator ss_bonds_begin(void) { return ss_bonds_.begin(); }
      SS_bonds_iterator ss_bonds_end(void) { return ss_bonds_.end(); }

      typedef internal::Model_iterator_from_system<Self,false>                        Models_iterator;
      typedef internal::Model_iterator_from_system<Self,true>                   Models_const_iterator;

      /*!
        \brief Get an iterator pointing to the beginning of the models in the Molecular_system.
        \return An iterator pointing to the beginning of the models.
      **/
      Models_iterator models_begin() {return Models_iterator(model_container_.begin()); }

      /*!
        \brief Get an iterator pointing to the end of the models in the Molecular_system.
        \return An iterator pointing to the end of the models.
      **/
      Models_iterator models_end()   {return Models_iterator(model_container_.end()); }

      /*!
        \brief Get a const iterator pointing to the beginning of the models in the Molecular_system.
        \return A const iterator pointing to the beginning of the models.
      **/
      Models_const_iterator models_begin() const {return Models_const_iterator(model_container_.begin());}
      /*!
        \brief Get a const iterator pointing to the end of the models in the Molecular_system.
        \return A const iterator pointing to the end of the models.
      **/
      Models_const_iterator models_end() const {return Models_const_iterator(model_container_.end());  }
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
  }// namespace CSB
}// namespace SBL
