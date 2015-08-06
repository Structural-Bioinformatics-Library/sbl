// Copyright (c) 2008-2014 Inria Sophia Antipolis - Méditerranée (France).
// All rights reserved.
//
// This file is part of the STRUCTURAL BIOINFORMATICS LIBRARY (SBL, see http://sbl.inria.fr).
// Inria freely grants, for the duration of the copyright, the worldwide non-exclusive right
// to use this file for non-commercial research purposes only.
// This file remains at your institution and is not published, distributed, 
// or otherwise transferred or made available to other than institution employees
// and students involved in research under your supervision.
//
// NO COMMERCIAL USE, EXPLOITATION NOR DISTRIBUTION IS AUTHORIZED BY THIS LICENSE. 
// PLEASE CONTACT Inria IF SUCH USE IS DESIRED (sbl-contact@inria.fr).
//
// This file is provided "as is" and user undertakes to use the file on its own and entire liability. 
// Any express or implied warranties, including, but not limited to, the implied warranties of merchantability 
// and fitness for a particular purpose are disclaimed.
//
// You should have received a copy of the license along with SBL (see LICENSE.txt). 
// If not, see <http://sbl.inria.fr/license>
//
// Author(s)     : Frédéric Cazals <frederic.cazals@inria.fr>
//                 Tom Dreyfus <tom.dreyfus@inria.fr>
//                
//                
#ifndef _SBL_CSB_MOLECULAR_CONFORMATION_HPP_
#define _SBL_CSB_MOLECULAR_CONFORMATION_HPP_

#ifndef _SBL_GT_TRIGONOMETRIC_INTERVAL_KERNEL_HPP_
#include <SBL/GT/Trigonometric_interval_kernel.hpp>
#endif

#ifndef _CGAL_NT_CONVERTER_H_
#define _CGAL_NT_CONVERTER_H_
#include <CGAL/NT_converter.h>
#endif

#ifndef _CGAL_INTERVAL_NT_H_
#define _CGAL_INTERVAL_NT_H_
#include <CGAL/Interval_nt.h>
#endif

#ifndef _STL_IOSTREAM_
#define _STL_IOSTREAM_
#include <iostream>
#endif

namespace SBL
{

  namespace CSB
  {

    //List of classes
    template <class KernelD, class InexactFT>
    class T_Molecular_conformation;


    template <class KernelD, class InexactFT = double>
    class T_Molecular_conformation : public KernelD::Point_d
    {

      //Types

    public:

      typedef T_Molecular_conformation<KernelD, InexactFT> Self;

      typedef typename KernelD::Point_d                    Base;

      typedef InexactFT                                    Inexact_ft;

      typedef typename KernelD::FT                         FT;

      enum Coordinates_mode
	{
	  CARTESIAN_MODE,
	  INTERNAL_MODE
	};

    private:

      typedef typename SBL::GT::
      Trigonometric_interval_kernel::Get_arc_cosinus       Get_arc_cosinus;

      typedef typename CGAL::NT_converter<FT, Inexact_ft>  Inexact_ft_converter;

      //! \name Attributes
      //! @{

    private:

      Get_arc_cosinus     m_acos;

      Inexact_ft_converter m_converter;

      Coordinates_mode    m_coordinates_mode;

      //! Store the exact squared distances (first value is 0).
      std::vector<FT>     m_squared_distances;

      //! Store the exact squared cosine of bond angles (two first values are 1).
      std::vector<FT>     m_cos2_bonds;

      //! Store the exact squared cosine of dihedral angles (three first values are 1).
      std::vector<FT>     m_signed_cos2_dihedrals;

      //! @}
      //! \name Constructors
      //! @{

    public:

      inline T_Molecular_conformation(void);

      inline T_Molecular_conformation(const Self& other);

      template <class InputIterator>
      inline T_Molecular_conformation(unsigned dim, InputIterator begin, InputIterator end);

      //! @}
      //! \name Coordinates
      //! @{

    public:

      inline void set_cartesian_mode(void);

      inline void set_internal_mode(void);

      inline unsigned number_of_particles(void)const;

      inline const FT& squared_distance(unsigned i)const;

      inline const FT& squared_bond_cosine(unsigned i)const;

      inline FT squared_dihedral_cosine(unsigned i)const;

      inline const FT& signed_squared_dihedral_cosine(unsigned i)const;

      inline Inexact_ft distance(unsigned i)const;

      inline Inexact_ft bond_angle(unsigned i)const;

      inline Inexact_ft dihedral_angle(unsigned i)const;

      inline Inexact_ft internal(unsigned i)const;

      inline Inexact_ft operator[](unsigned i)const; 

      //! @}
      //! \name Building Coordinates
      //! @{

    private:

      template <bool PROTECTED>
      inline void get_bond_angle(unsigned i, CGAL::Interval_nt<PROTECTED>& coordinate)const;

      template <class IFT>
      inline void get_bond_angle(unsigned i, IFT& coordinate)const;

      template <bool PROTECTED>
      inline void get_dihedral_angle(unsigned i, CGAL::Interval_nt<PROTECTED>& coordinate)const;

      template <class IFT>
      inline void get_dihedral_angle(unsigned i, IFT& coordinate)const;

      inline void build_distance_coordinates(void);

      inline void build_bond_coordinates(void);

      inline void build_dihedral_coordinates(void);

      inline void build_internal_coordinates(void);

      //! @}
      //! \name In / Out
      //! @{

    public:

      friend inline std::istream& operator>>(std::istream& in, Self& conformation)
      {
	in >> (Base&)conformation;
	conformation.build_internal_coordinates();
	return in;
      }

      inline void print_internal_coordinates(std::ostream& out)const;

      //! @}
      
    };//end class T_Molecular_conformation
    
    template <class KernelD, class InexactFT>
    T_Molecular_conformation<KernelD, InexactFT>::
    T_Molecular_conformation(void)
      : Base(),
	m_coordinates_mode(CARTESIAN_MODE)
    {
    }

    template <class KernelD, class InexactFT>
    T_Molecular_conformation<KernelD, InexactFT>::
    T_Molecular_conformation(const Self& other)
      : Base(other),
	m_coordinates_mode(other.m_coordinates_mode),
	m_squared_distances(other.m_squared_distances),
	m_cos2_bonds(other.m_cos2_bonds),
	m_signed_cos2_dihedrals(other.m_signed_cos2_dihedrals)
    {
      assert(Base::dimension() % 3 == 0);
    }

    template <class KernelD, class InexactFT>
    template<class InputIterator>
    T_Molecular_conformation<KernelD, InexactFT>::
    T_Molecular_conformation(unsigned dim, InputIterator begin, InputIterator end)
      : Base(dim, begin, end),
	m_coordinates_mode(CARTESIAN_MODE)
    {
      
      //CHECK THE SIGNS OF ANGLES
      assert(Base::dimension() % 3 == 0);
      this->build_internal_coordinates();
    }

    template <class KernelD, class InexactFT>
    void 
    T_Molecular_conformation<KernelD, InexactFT>::
    set_cartesian_mode(void)
    {
      this->m_coordinates_mode = CARTESIAN_MODE;
    }

    template <class KernelD, class InexactFT>
    void 
    T_Molecular_conformation<KernelD, InexactFT>::
    set_internal_mode(void)
    {
      this->m_coordinates_mode = INTERNAL_MODE;
    }


    template <class KernelD, class InexactFT>
    unsigned 
    T_Molecular_conformation<KernelD, InexactFT>::
    number_of_particles(void)const
    {
      assert(Base::dimension() % 3 == 0);
      return Base::dimension() / 3;
    }

    template <class KernelD, class InexactFT>
    const typename T_Molecular_conformation<KernelD, InexactFT>::FT& 
    T_Molecular_conformation<KernelD, InexactFT>::
    squared_distance(unsigned i)const
    {
      assert(i < this->number_of_particles());
      return this->m_squared_distances[i];
    }

    template <class KernelD, class InexactFT>
    const typename T_Molecular_conformation<KernelD, InexactFT>::FT& 
    T_Molecular_conformation<KernelD, InexactFT>::
    squared_bond_cosine(unsigned i)const
    {
      assert(i < this->number_of_particles());
      return this->m_cos2_bonds[i];
    }

    template <class KernelD, class InexactFT>
    typename T_Molecular_conformation<KernelD, InexactFT>::FT 
    T_Molecular_conformation<KernelD, InexactFT>::
    squared_dihedral_cosine(unsigned i)const
    {
      assert(i < this->number_of_particles());
      return CGAL::abs(this->m_signed_cos2_dihedrals[i]);
    }

    template <class KernelD, class InexactFT>
    const typename T_Molecular_conformation<KernelD, InexactFT>::FT& 
    T_Molecular_conformation<KernelD, InexactFT>::
    signed_squared_dihedral_cosine(unsigned i)const
    {
      assert(i < this->number_of_particles());
      return this->m_signed_cos2_dihedrals[i];
    }

    template <class KernelD, class InexactFT>
    typename T_Molecular_conformation<KernelD, InexactFT>::Inexact_ft
    T_Molecular_conformation<KernelD, InexactFT>::
    distance(unsigned i)const
    {
      assert(i < this->number_of_particles());
      return CGAL::sqrt(this->m_converter(this->m_squared_distances[i]));
    }

    template <class KernelD, class InexactFT>
    typename T_Molecular_conformation<KernelD, InexactFT>::Inexact_ft
    T_Molecular_conformation<KernelD, InexactFT>::
    bond_angle(unsigned i)const
    {
      assert(i < this->number_of_particles());
      InexactFT coordinate;
      this->get_bond_angle(i, coordinate);
      return coordinate;
    }

    template <class KernelD, class InexactFT>
    typename T_Molecular_conformation<KernelD, InexactFT>::Inexact_ft
    T_Molecular_conformation<KernelD, InexactFT>::
    dihedral_angle(unsigned i)const
    {
      assert(i < this->number_of_particles());
      InexactFT coordinate;
      this->get_dihedral_angle(i, coordinate);
      return coordinate;
    }

    template <class KernelD, class InexactFT>
    typename T_Molecular_conformation<KernelD, InexactFT>::Inexact_ft
    T_Molecular_conformation<KernelD, InexactFT>::
    internal(unsigned i)const
    {
      assert(i < Base::dimension());
      switch(i % 3)
	{
	case 0  : return this->distance(i / 3); break; 
	case 1  : return this->bond_angle(i / 3); break;
	case 2  : return this->dihedral_angle(i / 3); break;
	default : assert(false);
	}
    }

    template <class KernelD, class InexactFT>
    typename T_Molecular_conformation<KernelD, InexactFT>::Inexact_ft
    T_Molecular_conformation<KernelD, InexactFT>::
    operator[](unsigned i)const
    {
      switch(this->m_coordinates_mode)
	{
	case CARTESIAN_MODE: return this->m_converter(Base::operator[](i)); break;
	case INTERNAL_MODE : return this->internal(i); break;
	default            : assert(false);
	}
    }

    template <class KernelD, class InexactFT>
    template <class IFT>
    void
    T_Molecular_conformation<KernelD, InexactFT>::
    get_bond_angle(unsigned i, IFT& coordinate)const
    {
      assert(i < this->number_of_particles());
      if(i < 2)
	coordinate = 0;
      else
	coordinate = std::acos(this->m_converter(2*this->m_cos2_bonds[i] - 1)) / 2;
    }

    template <class KernelD, class InexactFT>
    template <bool PROTECTED>
    void
    T_Molecular_conformation<KernelD, InexactFT>::
    get_bond_angle(unsigned i, CGAL::Interval_nt<PROTECTED>& coordinate)const
    {
      assert(i < this->number_of_particles());
      if(i < 2)
	coordinate = 0;
      else
	coordinate = this->m_acos(this->m_converter(2*this->m_cos2_bonds[i] - 1)) / 2;
    }

    template <class KernelD, class InexactFT>
    template <class IFT>
    void
    T_Molecular_conformation<KernelD, InexactFT>::
    get_dihedral_angle(unsigned i, IFT& coordinate)const
    {
      assert(i < this->number_of_particles());
      if(i < 3)
	coordinate = 0;
      else
	coordinate = CGAL::sign(this->m_signed_cos2_dihedrals[i])*std::acos(this->m_converter(2*this->squared_dihedral_cosine(i) - 1)) / 2;
    }

    template <class KernelD, class InexactFT>
    template <bool PROTECTED>
    void
    T_Molecular_conformation<KernelD, InexactFT>::
    get_dihedral_angle(unsigned i, CGAL::Interval_nt<PROTECTED>& coordinate)const
    {
      assert(i < this->number_of_particles());  
      if(i < 3)
	coordinate = 0;
      else    
	coordinate = CGAL::sign(this->m_signed_cos2_dihedrals[i])*this->m_acos(this->m_converter(2*this->squared_dihedral_cosine(i) - 1)) / 2;
    }

    template <class KernelD, class InexactFT>
    void
    T_Molecular_conformation<KernelD, InexactFT>::
    build_distance_coordinates(void)
    {
      this->m_squared_distances.reserve(this->number_of_particles());
      this->m_squared_distances.resize(this->number_of_particles(), 0);

      for(unsigned i = 1; i < this->number_of_particles(); i++)
	{
	  FT x = Base::operator[](3*i-3) - Base::operator[](3*i);
	  FT y = Base::operator[](3*i-2) - Base::operator[](3*i+1);
	  FT z = Base::operator[](3*i-1) - Base::operator[](3*i+2);
	  this->m_squared_distances[i] = x*x + y*y + z*z;
	}
    }

    template <class KernelD, class InexactFT>
    void
    T_Molecular_conformation<KernelD, InexactFT>::
    build_bond_coordinates(void)
    {
      this->m_cos2_bonds.reserve(this->number_of_particles());
      this->m_cos2_bonds.resize(this->number_of_particles(), 1);

      for(unsigned i = 2; i < this->number_of_particles(); i++)
	{
	  FT xu = Base::operator[](3*i-3) - Base::operator[](3*i-6);
	  FT yu = Base::operator[](3*i-2) - Base::operator[](3*i-5);
	  FT zu = Base::operator[](3*i-1) - Base::operator[](3*i-4);
	  FT xv = Base::operator[](3*i)   - Base::operator[](3*i-3);
	  FT yv = Base::operator[](3*i+1) - Base::operator[](3*i-2);
	  FT zv = Base::operator[](3*i+2) - Base::operator[](3*i-1);
	  
	  FT dot_product = xv*xu + yv*yu + zv*zu;
	  this->m_cos2_bonds[i] = dot_product*dot_product / (this->squared_distance(i-1)*this->squared_distance(i));
	}
    }

    template <class KernelD, class InexactFT>
    void
    T_Molecular_conformation<KernelD, InexactFT>::
    build_dihedral_coordinates(void)
    {
      this->m_signed_cos2_dihedrals.reserve(this->number_of_particles());
      this->m_signed_cos2_dihedrals.resize(this->number_of_particles(), 1);

      for(unsigned i = 3; i < this->number_of_particles(); i++)
	{
	  FT xu = Base::operator[](3*i-9) - Base::operator[](3*i-6);
	  FT yu = Base::operator[](3*i-8) - Base::operator[](3*i-5);
	  FT zu = Base::operator[](3*i-7) - Base::operator[](3*i-4);
	  FT xv = Base::operator[](3*i-3) - Base::operator[](3*i-6);
	  FT yv = Base::operator[](3*i-2) - Base::operator[](3*i-5);
	  FT zv = Base::operator[](3*i-1) - Base::operator[](3*i-4);
	  FT xw = Base::operator[](3*i)   - Base::operator[](3*i-3);
	  FT yw = Base::operator[](3*i+1) - Base::operator[](3*i-2);
	  FT zw = Base::operator[](3*i+2) - Base::operator[](3*i-1);
	  
	  FT x_cross_product = yu*zv - zu*yv;
	  FT y_cross_product = zu*xv - xu*zv;
	  FT z_cross_product = xu*yv - yu*xv;

	  CGAL::Sign sign = CGAL::sign(x_cross_product*xw + y_cross_product*yw + z_cross_product*zw);

	  FT dot_product = xv*xw + yv*yw + zv*zw;

	  this->m_signed_cos2_dihedrals[i] = sign * (dot_product*dot_product / (this->squared_distance(i-1)*this->squared_distance(i)));
	}
    }

    template <class KernelD, class InexactFT>
    void
    T_Molecular_conformation<KernelD, InexactFT>::
    build_internal_coordinates(void)
    {
      this->build_distance_coordinates();
      this->build_bond_coordinates();
      this->build_dihedral_coordinates();
    }

    template <class KernelD, class InexactFT>
    void
    T_Molecular_conformation<KernelD, InexactFT>::
    print_internal_coordinates(std::ostream& out)const
    {
      out << this->number_of_particles() << std::endl;
      for(unsigned i = 0; i < this->number_of_particles(); i++)
	out << this->distance(i) << " " << this->bond_angle(i) << " " << this->dihedral_angle(i) << std::endl;
    }
    
  }//end namespace CSB

}//end namespace SBL


#endif
