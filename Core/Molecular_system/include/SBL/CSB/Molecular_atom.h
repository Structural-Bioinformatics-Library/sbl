#pragma once

#include "macros.h"

namespace SBL {
  namespace CSB {
    /*!
      \sbl_add_package_main_class{Molecular_system,
      \class Molecular_atom,
      \brief A class representing a molecular atom,
      \tparam System The class representing a molecular system\, providing the type definitions for its various components
      \tparam Point A point type with coordinates and const access methods x()\, y()\, and z()
      }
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

      Molecular_atom(const Molecular_atom& other):
        Point(other),
        residue_(other.residue_),
        is_hetatm_(other.is_hetatm_),
        atom_serial_number_(other.atom_serial_number_),
        atom_name_(other.atom_name_),
        alternate_location_(other.alternate_location_),
        occupancy_(other.occupancy_),
        temperature_factor_(other.temperature_factor_),
        element_(other.element_),
        charge_(other.charge_) {}

      Molecular_atom():Point(),residue_(NULL) {}
      //TODO should use the number type of the Point
      Molecular_atom(const FT& x, const FT& y, const FT& z):Point(x,y,z),residue_(NULL){}
      Molecular_atom(const FT& x, const FT& y, const FT& z, const Residue* residue) : Point(x,y,z), residue_(residue) {}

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
  }// namespace CSB
}// namespace SBL
