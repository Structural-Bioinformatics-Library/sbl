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
// Author(s)     : Frédéric Cazals
//                 Tom Dreyfus
// Contact       : sbl-contact@inria.fr
//                
//

#ifndef _SBL_CSB_MOLECULAR_PRIMITIVE_INTERNAL_COORDINATES_HPP_
#define _SBL_CSB_MOLECULAR_PRIMITIVE_INTERNAL_COORDINATES_HPP_

/**
   \file Molecular_primitive_internal_coordinates.hpp
   \brief Computes the internal coordinates from the covalent structure of a molecular conformation.
   \author Frederic Cazals and Tom Dreyfus
   \details
   <b>Namespace</b>: CSB\n

   <b>Dependency level</b>: 1\n
 
   <b>Dependency list</b> : 

   \li  SBL/GT/Trigonometric_interval_kernel.hpp

   <b>External Dependency list</b> : 

   \li CGAL

   \li Boost
*/

#ifndef _CGAL_UTILITY_H_
#define _CGAL_UTILITY_H_
#include <CGAL/utility.h>
#endif

#ifndef _CGAL_NUMBER_UTILS_H_
#define _CGAL_NUMBER_UTILS_H_
#include <CGAL/number_utils.h>
#endif

#ifndef _SBL_GT_TRIGONOMETRIC_INTERVAL_KERNEL_HPP_
#include <SBL/GT/Trigonometric_interval_kernel.hpp>
#endif

#ifndef _SBL_MODELS_CONFORMATION_TRAITS_HPP_
#include <SBL/CSB/Conformation_traits.hpp>
#endif

namespace SBL
{

  namespace CSB
  {

    //List of classes
    template <class ConformationType, class CovalentStructure> class T_Molecular_primitive_internal_coordinates;

    /**
       \sbl_add_package_main_class{Molecular_coordinates, T_Molecular_primitive_internal_coordinates,
       Computes the internal coordinates from the covalent structure of a molecular conformation.,

       \details Computes the internal coordinates from the covalent structure of a molecular conformation.

       \tparam ConformationType Geometry of a molecule (coordinates of its particles).

       \tparam CovalentStructure Graph representing the covalent structure of a conformation.
       }
    */
    template <class ConformationType, class CovalentStructure>
    class T_Molecular_primitive_internal_coordinates
    {

      //Types

    public:

      typedef T_Molecular_primitive_internal_coordinates<ConformationType, CovalentStructure>                        Self;

      typedef ConformationType                                                                             Conformation;

      typedef CovalentStructure                                                                            Covalent_structure;

      
      typedef SBL::CSB::T_Conformation_traits<Conformation>                            Conformation_traits;
      
      typedef typename Conformation_traits::FT FT;

      typedef typename Covalent_structure::Particle_rep                                                    Particle_rep;

      typedef typename Covalent_structure::Bond_rep                                                        Bond_rep;

      typedef typename Covalent_structure::Bond_angle_rep                                                  Bond_angle_rep;

      typedef typename Covalent_structure::Torsion_angle_rep                                               Torsion_angle_rep;

      typedef typename Covalent_structure::Particles_iterator                                              Particles_iterator;

      typedef typename Covalent_structure::Bonds_iterator                                                  Bonds_iterator;

      typedef typename Covalent_structure::Bond_angles_iterator                                            Bond_angles_iterator;

      typedef typename Covalent_structure::Dihedral_angles_iterator                                        Dihedral_angles_iterator;

      typedef typename Covalent_structure::Improper_angles_iterator                                        Improper_angles_iterator;

      typedef typename Covalent_structure::Incident_bonds_iterator                                         Incident_bonds_iterator;

      typedef CGAL::Sign                                                                                   Isomerism_type;
      

      //! \name Attributes
      //! @{

    public:
      
      static Isomerism_type ISOMERISM_CIS;// CGAL::POSITIVE
      
      static Isomerism_type ISOMERISM_TRANS;// CGAL::NEGATIVE
      
      static Isomerism_type ISOMERISM_UNDEF;// CGAL::ZERO
      
      //! @}
      //! \name Constructors
      //! @{

    public:

      //! Builds an empty covalent structure.
      inline T_Molecular_primitive_internal_coordinates(void);
      
      //! @}
      //! \name Internal calculations
      //! @{
  
    private:

      //Get the x coordinates distance between the ith and jth particle of the input conformation.
      inline FT get_dx(const Conformation& C, const CovalentStructure& S, Particle_rep p, Particle_rep q)const;

      //Get the x coordinates distance between the ith and jth particle of the input conformation.
      inline FT get_dx(const Conformation& C, const CovalentStructure& S, Bond_rep u)const;

      //Get the x coordinates distance between the ith and jth particle of the input conformation.
      inline FT get_dy(const Conformation& C, const CovalentStructure& S, Particle_rep p, Particle_rep q)const;

      //Get the x coordinates distance between the ith and jth particle of the input conformation.
      inline FT get_dy(const Conformation& C, const CovalentStructure& S, Bond_rep u)const;

      //Get the x coordinates distance between the ith and jth particle of the input conformation.
      inline FT get_dz(const Conformation& C, const CovalentStructure& S, Particle_rep p, Particle_rep q)const;

      //Get the x coordinates distance between the ith and jth particle of the input conformation.
      inline FT get_dz(const Conformation& C, const CovalentStructure& S, Bond_rep u)const;

      //Given four particles at i, i+1, j and j+1, get the dot product
      //between the vectors (const Conformation& C, const CovalentStructure& S, i, i+1) and (const Conformation& C, const CovalentStructure& S, j, j+1)
      inline FT get_dot_product(const Conformation& C, const CovalentStructure& S, Bond_rep u, Bond_rep v)const;

      //Get the x coordinate of the cross product of the vectors (const Conformation& C, const CovalentStructure& S, i, i+1) and (const Conformation& C, const CovalentStructure& S, j, j+1).
      inline FT get_x_cross_product(const Conformation& C, const CovalentStructure& S, Bond_rep u, Bond_rep v)const;

      //Get the y coordinate of cross product of the vectors (const Conformation& C, const CovalentStructure& S, i, i+1) and (const Conformation& C, const CovalentStructure& S, j, j+1).
      inline FT get_y_cross_product(const Conformation& C, const CovalentStructure& S, Bond_rep u, Bond_rep v)const;

      //Get the z coordinate of the cross product of the vectors (const Conformation& C, const CovalentStructure& S, i, i+1) and (const Conformation& C, const CovalentStructure& S, j, j+1).
      inline FT get_z_cross_product(const Conformation& C, const CovalentStructure& S, Bond_rep u, Bond_rep v)const;

      //Get the squared norm of the cross product of the vectors (const Conformation& C, const CovalentStructure& S, i, i+1) and (const Conformation& C, const CovalentStructure& S, j, j+1).
      inline FT get_squared_norm_of_cross_product(const Conformation& C, const CovalentStructure& S, Bond_rep u, Bond_rep v)const;

      inline FT get_angle_from_signed_squared_cosine(const FT& squared_cosine)const;
      
      //! @}
      //! \name Internal coordinates
      //! @{

    public:

      //Get the squared distance between the ith and jth particle of the input conformation.
      inline FT get_squared_distance(const Conformation& C, const CovalentStructure& S, Particle_rep p, Particle_rep q)const;

      //Get the distance between the ith and jth particle of the input conformation.
      inline FT get_distance(const Conformation& C, const CovalentStructure& S, Particle_rep p, Particle_rep q)const;
      
      //Get the squared cosine of the bond angle designed by particles
      //(i, i+1, i+2). Since the square remove the sign, we add it to
      //remember the orientation. Note also that for bond angle, the
      //sign is always negative.
      inline FT get_signed_squared_cosine_of_bond_angle(const Conformation& C, const CovalentStructure& S, const Bond_angle_rep& b)const;

      //Get the bond angle designed by particles (i, i+1, i+2).
      inline FT get_bond_angle(const Conformation& C, const CovalentStructure& S, const Bond_angle_rep& b)const;
      
      //Alias of get_bond_angle
      inline FT get_valence_angle(const Conformation& C, const CovalentStructure& S, const Bond_angle_rep& b)const;

      //Get the squared sine of the torsion angle designed by
      //particles (i, i+1, i+2, i+3). Since the square remove the
      //sign, we add it to remember the orientation.
      inline FT get_signed_squared_cosine_of_torsion_angle(const Conformation& C, const CovalentStructure& S, const Torsion_angle_rep& b)const;

      inline CGAL::Sign get_sign_of_torsion_angle(const Conformation& C, const CovalentStructure& S, const Torsion_angle_rep& b)const;

      inline Isomerism_type get_cis_trans_orientation(const Conformation& C, const CovalentStructure& S, const Torsion_angle_rep& b)const;
      
      //Get the torsion angle designed by particles (i, i+1, i+2, i+3).
      inline FT get_torsion_angle(const Conformation& C, const CovalentStructure& S, const Torsion_angle_rep& b)const;
      
      //Alias of get_torsion_angle
      inline FT get_dihedral_angle(const Conformation& C, const CovalentStructure& S, const Torsion_angle_rep& b)const;
        
      //! @}
      //! \name Approximate internal coordinates
      //! @{
      
    public:

      template <class OutputIterator>
      inline OutputIterator get_bond_distances(const Conformation& C, const CovalentStructure& S, OutputIterator out)const;

      template <class OutputIterator>
      inline OutputIterator get_bond_angles(const Conformation& C, const CovalentStructure& S, OutputIterator out)const;

      template <class OutputIterator>
      inline OutputIterator get_valence_angles(const Conformation& C, const CovalentStructure& S, OutputIterator out)const;

      template <class OutputIterator>
      inline OutputIterator get_dihedral_angles(const Conformation& C, const CovalentStructure& S, OutputIterator out)const;

      template <class OutputIterator>
      inline OutputIterator get_improper_angles(const Conformation& C, const CovalentStructure& S, OutputIterator out)const;

      //! @}
      //! \name Exact internal coordinates
      //! @{
        
    public:

      template <class OutputIterator>
      inline OutputIterator get_squared_bond_distances(const Conformation& C, const CovalentStructure& S, OutputIterator out)const;

      template <class OutputIterator>
      inline OutputIterator get_signed_squared_cosine_of_bond_angles(const Conformation& C, const CovalentStructure& S, OutputIterator out)const;

      template <class OutputIterator>
      inline OutputIterator get_signed_squared_cosine_of_dihedral_angles(const Conformation& C, const CovalentStructure& S, OutputIterator out)const;

      template <class OutputIterator>
      inline OutputIterator get_signed_squared_cosine_of_improper_angles(const Conformation& C, const CovalentStructure& S, OutputIterator out)const;
      
      //! @}
  
    };//end class T_Molecular_primitive_internal_coordinates

    //Implementation
      
    template <class ConformationType, class CovalentStructure>
    typename T_Molecular_primitive_internal_coordinates<ConformationType, CovalentStructure>::Isomerism_type
    T_Molecular_primitive_internal_coordinates<ConformationType, CovalentStructure>::ISOMERISM_CIS = CGAL::POSITIVE;
    
    template <class ConformationType, class CovalentStructure>
    typename T_Molecular_primitive_internal_coordinates<ConformationType, CovalentStructure>::Isomerism_type
    T_Molecular_primitive_internal_coordinates<ConformationType, CovalentStructure>::ISOMERISM_TRANS = CGAL::NEGATIVE;
    
    template <class ConformationType, class CovalentStructure>
    typename T_Molecular_primitive_internal_coordinates<ConformationType, CovalentStructure>::Isomerism_type
    T_Molecular_primitive_internal_coordinates<ConformationType, CovalentStructure>::ISOMERISM_UNDEF = CGAL::ZERO;
      
    template <class ConformationType, class CovalentStructure>
    T_Molecular_primitive_internal_coordinates<ConformationType, CovalentStructure>::T_Molecular_primitive_internal_coordinates(void)
    {
    }
          
    template <class ConformationType, class CovalentStructure>
    template <class OutputIterator>
    OutputIterator
    T_Molecular_primitive_internal_coordinates<ConformationType, CovalentStructure>::
    get_bond_distances(const Conformation& C, const CovalentStructure& S, OutputIterator out)const
    {
      // *out = 0;
      for(Bonds_iterator it = S.bonds_begin(); it != S.bonds_end(); it++)
	{
	  std::pair<Particle_rep, Particle_rep> p = S.get_particles(*it);
	  *out = this->get_distance(C, S, p.first, p.second);
	}
	
      return out;
    }

    template <class ConformationType, class CovalentStructure>
    template <class OutputIterator>
    OutputIterator T_Molecular_primitive_internal_coordinates<ConformationType, CovalentStructure>::get_bond_angles(const Conformation& C, const CovalentStructure& S, OutputIterator out)const
    {
      // *out = 0;
      // *out = 0;
      for(Bond_angles_iterator it = S.bond_angles_begin(); it != S.bond_angles_end(); it++)
	*out = this->get_bond_angle(C, S, *it);
	    	
      return out;
    }

    template <class ConformationType, class CovalentStructure>
    template <class OutputIterator>
    OutputIterator T_Molecular_primitive_internal_coordinates<ConformationType, CovalentStructure>::get_valence_angles(const Conformation& C, const CovalentStructure& S, OutputIterator out)const
    {
      return this->get_bond_angles(C, S, out);
    }

    template <class ConformationType, class CovalentStructure>
    template <class OutputIterator>
    OutputIterator T_Molecular_primitive_internal_coordinates<ConformationType, CovalentStructure>::get_dihedral_angles(const Conformation& C, const CovalentStructure& S, OutputIterator out)const
    {
      // *out = 0;
      // *out = 0;
      // *out = 0;
      for(Dihedral_angles_iterator it = S.dihedral_angles_begin(); it != S.dihedral_angles_end(); it++)
	*out = this->get_torsion_angle(C, S, *it);
      return out;
    }

    template <class ConformationType, class CovalentStructure>
    template <class OutputIterator>
    OutputIterator T_Molecular_primitive_internal_coordinates<ConformationType, CovalentStructure>::get_improper_angles(const Conformation& C, const CovalentStructure& S, OutputIterator out)const
    {
      // *out = 0;
      // *out = 0;
      // *out = 0;
      for(Improper_angles_iterator it = S.improper_angles_begin(); it != S.improper_angles_end(); it++)
	*out = this->get_torsion_angle(C, S, *it);
      return out;
    }

    template <class ConformationType, class CovalentStructure>
    template <class OutputIterator>
    OutputIterator T_Molecular_primitive_internal_coordinates<ConformationType, CovalentStructure>::get_squared_bond_distances(const Conformation& C, const CovalentStructure& S, OutputIterator out)const
    {
      *out = 0;
      for(Bonds_iterator it = S.bonds_begin(); it != S.bonds_end(); it++)
	{
	  std::pair<Particle_rep, Particle_rep> p = S.get_particles(*it);
	  *out = this->get_squared_distance(C, S, p.first, p.second);
	}
	
      return out;

    }

    template <class ConformationType, class CovalentStructure>
    template <class OutputIterator>
    OutputIterator T_Molecular_primitive_internal_coordinates<ConformationType, CovalentStructure>::get_signed_squared_cosine_of_bond_angles(const Conformation& C, const CovalentStructure& S, OutputIterator out)const
    {
      *out = 0;
      *out = 0;
      for(Bond_angles_iterator it = S.bond_angles_begin(); it != S.bond_angles_end(); it++)
	*out = this->get_signed_squared_cosine_of_bond_angle(C, S, *it);
      return out;
    }

    template <class ConformationType, class CovalentStructure>
    template <class OutputIterator>
    OutputIterator T_Molecular_primitive_internal_coordinates<ConformationType, CovalentStructure>::get_signed_squared_cosine_of_dihedral_angles(const Conformation& C, const CovalentStructure& S, OutputIterator out)const
    {
      *out = 0;
      *out = 0;
      *out = 0;
      for(Dihedral_angles_iterator it = S.dihedral_angles_begin(); it != S.dihedral_angles_end(); it++)
	*out = this->get_signed_squared_cosine_of_torsion_angle(C, S, *it);
      return out;
    }

    template <class ConformationType, class CovalentStructure>
    template <class OutputIterator>
    OutputIterator T_Molecular_primitive_internal_coordinates<ConformationType, CovalentStructure>::get_signed_squared_cosine_of_improper_angles(const Conformation& C, const CovalentStructure& S, OutputIterator out)const
    {
      *out = 0;
      *out = 0;
      *out = 0;
      for(Improper_angles_iterator it = S.improper_angles_begin(); it != S.improper_angles_end(); it++)
	*out = this->get_signed_squared_cosine_of_torsion_angle(C, S, *it);
      return out;
    }

    template <class ConformationType, class CovalentStructure>
    typename T_Molecular_primitive_internal_coordinates<ConformationType, CovalentStructure>::FT
    T_Molecular_primitive_internal_coordinates<ConformationType, CovalentStructure>::get_dx(const Conformation& C, const CovalentStructure& S, Particle_rep p, Particle_rep q)const
    {
      return S.get_x(C, q) - S.get_x(C, p);
    }

    template <class ConformationType, class CovalentStructure>
    typename T_Molecular_primitive_internal_coordinates<ConformationType, CovalentStructure>::FT
    T_Molecular_primitive_internal_coordinates<ConformationType, CovalentStructure>::get_dx(const Conformation& C, const CovalentStructure& S, Bond_rep u)const
    {
      std::pair<Particle_rep, Particle_rep> p = S.get_particles(u);
      return this->get_dx(C, S, p.first, p.second);
    }

    template <class ConformationType, class CovalentStructure>
    typename T_Molecular_primitive_internal_coordinates<ConformationType, CovalentStructure>::FT
    T_Molecular_primitive_internal_coordinates<ConformationType, CovalentStructure>::get_dy(const Conformation& C, const CovalentStructure& S, Particle_rep p, Particle_rep q)const
    {
      return S.get_y(C, q) - S.get_y(C, p);
    }

    template <class ConformationType, class CovalentStructure>
    typename T_Molecular_primitive_internal_coordinates<ConformationType, CovalentStructure>::FT
    T_Molecular_primitive_internal_coordinates<ConformationType, CovalentStructure>::get_dy(const Conformation& C, const CovalentStructure& S, Bond_rep u)const
    {
      std::pair<Particle_rep, Particle_rep> p = S.get_particles(u);
      return this->get_dy(C, S, p.first, p.second);
    }

    template <class ConformationType, class CovalentStructure>
    typename T_Molecular_primitive_internal_coordinates<ConformationType, CovalentStructure>::FT
    T_Molecular_primitive_internal_coordinates<ConformationType, CovalentStructure>::get_dz(const Conformation& C, const CovalentStructure& S, Particle_rep p, Particle_rep q)const
    {
      return S.get_z(C, q) - S.get_z(C, p);
    }

    template <class ConformationType, class CovalentStructure>
    typename T_Molecular_primitive_internal_coordinates<ConformationType, CovalentStructure>::FT
    T_Molecular_primitive_internal_coordinates<ConformationType, CovalentStructure>::get_dz(const Conformation& C, const CovalentStructure& S, Bond_rep u)const
    {
      std::pair<Particle_rep, Particle_rep> p = S.get_particles(u);
      return this->get_dz(C, S, p.first, p.second);
    }

    template <class ConformationType, class CovalentStructure>
    typename T_Molecular_primitive_internal_coordinates<ConformationType, CovalentStructure>::FT
    T_Molecular_primitive_internal_coordinates<ConformationType, CovalentStructure>::get_squared_distance(const Conformation& C, const CovalentStructure& S, Particle_rep p, Particle_rep q)const
    {
      FT dx = this->get_dx(C, S, p, q);
      FT dy = this->get_dy(C, S, p, q);
      FT dz = this->get_dz(C, S, p, q);
      return dx*dx + dy*dy + dz*dz;
    }

    template <class ConformationType, class CovalentStructure>
    typename T_Molecular_primitive_internal_coordinates<ConformationType, CovalentStructure>::FT
    T_Molecular_primitive_internal_coordinates<ConformationType, CovalentStructure>::get_distance(const Conformation& C, const CovalentStructure& S, Particle_rep p, Particle_rep q)const
    {
      return CGAL::sqrt(this->get_squared_distance(C, S, p, q));
    }

    template <class ConformationType, class CovalentStructure>
    typename T_Molecular_primitive_internal_coordinates<ConformationType, CovalentStructure>::FT
    T_Molecular_primitive_internal_coordinates<ConformationType, CovalentStructure>::get_dot_product(const Conformation& C, const CovalentStructure& S, Bond_rep u, Bond_rep v)const
    {
      FT dxu = this->get_dx(C, S, u);
      FT dyu = this->get_dy(C, S, u);
      FT dzu = this->get_dz(C, S, u);
      FT dxv = this->get_dx(C, S, v);
      FT dyv = this->get_dy(C, S, v);
      FT dzv = this->get_dz(C, S, v);
      return dxu*dxv + dyu*dyv + dzu*dzv;
    }

    template <class ConformationType, class CovalentStructure>
    typename T_Molecular_primitive_internal_coordinates<ConformationType, CovalentStructure>::FT
    T_Molecular_primitive_internal_coordinates<ConformationType, CovalentStructure>::get_x_cross_product(const Conformation& C, const CovalentStructure& S, Bond_rep u, Bond_rep v)const
    {
      FT dyu = this->get_dy(C, S, u);
      FT dzu = this->get_dz(C, S, u);
      FT dyv = this->get_dy(C, S, v);
      FT dzv = this->get_dz(C, S, v);
      return dyu*dzv - dyv*dzu;  
    }

    template <class ConformationType, class CovalentStructure>
    typename T_Molecular_primitive_internal_coordinates<ConformationType, CovalentStructure>::FT
    T_Molecular_primitive_internal_coordinates<ConformationType, CovalentStructure>::get_y_cross_product(const Conformation& C, const CovalentStructure& S, Bond_rep u, Bond_rep v)const
    {
      FT dxu = this->get_dx(C, S, u);
      FT dzu = this->get_dz(C, S, u);
      FT dxv = this->get_dx(C, S, v);
      FT dzv = this->get_dz(C, S, v);
      return dxv*dzu - dxu*dzv;  
    }

    template <class ConformationType, class CovalentStructure>
    typename T_Molecular_primitive_internal_coordinates<ConformationType, CovalentStructure>::FT
    T_Molecular_primitive_internal_coordinates<ConformationType, CovalentStructure>::get_z_cross_product(const Conformation& C, const CovalentStructure& S, Bond_rep u, Bond_rep v)const
    {
      FT dxu = this->get_dx(C, S, u);
      FT dyu = this->get_dy(C, S, u);
      FT dxv = this->get_dx(C, S, v);
      FT dyv = this->get_dy(C, S, v);
      return dxu*dyv - dxv*dyu;  
    }

    template <class ConformationType, class CovalentStructure>
    typename T_Molecular_primitive_internal_coordinates<ConformationType, CovalentStructure>::FT
    T_Molecular_primitive_internal_coordinates<ConformationType, CovalentStructure>::get_squared_norm_of_cross_product(const Conformation& C, const CovalentStructure& S, Bond_rep u, Bond_rep v)const
    {
      FT dot_product_uu = this->get_dot_product(C, S, u, u);
      FT dot_product_vv = this->get_dot_product(C, S, v, v);
      FT dot_product_uv = this->get_dot_product(C, S, u, v);
      return dot_product_uu*dot_product_vv - dot_product_uv*dot_product_uv;
    }

    template <class ConformationType, class CovalentStructure>
    typename T_Molecular_primitive_internal_coordinates<ConformationType, CovalentStructure>::FT
    T_Molecular_primitive_internal_coordinates<ConformationType, CovalentStructure>::get_angle_from_signed_squared_cosine(const FT& squared_cosine)const
    {
      CGAL::Sign sign = CGAL::sign(squared_cosine);
      FT double_angle_cosine = 2*CGAL::abs(squared_cosine) - 1;
      FT angle = SBL::GT::Trigonometric_interval_kernel::Get_arc_cosinus()(double_angle_cosine)/2;
      if(sign == CGAL::NEGATIVE)
	angle = CGAL_PI - angle;
      
      return angle;
    }

    template <class ConformationType, class CovalentStructure>
    typename T_Molecular_primitive_internal_coordinates<ConformationType, CovalentStructure>::FT
    T_Molecular_primitive_internal_coordinates<ConformationType, CovalentStructure>::get_signed_squared_cosine_of_bond_angle(const Conformation& C, const CovalentStructure& S, const Bond_angle_rep& b)const
    {
      Bond_rep u = S.get_bond(b,0);//b.template get<0>();
      Bond_rep v = S.get_bond(b,1);//b.template get<1>();
      
      FT dot_product_uu = this->get_dot_product(C, S, u, u);
      FT dot_product_vv = this->get_dot_product(C, S, v, v);
      FT dot_product_uv = this->get_dot_product(C, S, u, v);

      //Note that sign of the cosine of the bond angle is removed with the square operation. We add the sign here to remember it.
      return -FT(CGAL::sign(dot_product_uv))*dot_product_uv*dot_product_uv/(dot_product_uu*dot_product_vv);
    }

    template <class ConformationType, class CovalentStructure>
    typename T_Molecular_primitive_internal_coordinates<ConformationType, CovalentStructure>::FT
    T_Molecular_primitive_internal_coordinates<ConformationType, CovalentStructure>:: get_bond_angle(const Conformation& C, const CovalentStructure& S, const Bond_angle_rep& b)const
    {
      return this->get_angle_from_signed_squared_cosine(this->get_signed_squared_cosine_of_bond_angle(C, S, b));
    }

    template <class ConformationType, class CovalentStructure>
    typename T_Molecular_primitive_internal_coordinates<ConformationType, CovalentStructure>::FT
    T_Molecular_primitive_internal_coordinates<ConformationType, CovalentStructure>:: get_valence_angle(const Conformation& C, const CovalentStructure& S, const Bond_angle_rep& b)const
    {
      return this->get_bond_angle(C, S, b);
    }

    template <class ConformationType, class CovalentStructure>
    typename T_Molecular_primitive_internal_coordinates<ConformationType, CovalentStructure>::FT
    T_Molecular_primitive_internal_coordinates<ConformationType, CovalentStructure>::get_signed_squared_cosine_of_torsion_angle(const Conformation& C, const CovalentStructure& S, const Torsion_angle_rep& b)const
    {  
      //I denote u(i, i+1), v(i+1, i+2) and w(i+2, i+3) for dihedrals and u(i, i+1), v(i, i+2) and w(i, i+3) for impropers.
      Bond_rep u = S.get_bond(b,0);//b.template get<0>();
      Bond_rep v = S.get_bond(b,1);//b.template get<1>();
      Bond_rep w = S.get_bond(b,2);//b.template get<2>();

      FT x_normal_uv = this->get_x_cross_product(C, S, u, v);
      FT y_normal_uv = this->get_y_cross_product(C, S, u, v);
      FT z_normal_uv = this->get_z_cross_product(C, S, u, v);

      FT x_normal_vw = this->get_x_cross_product(C, S, v, w);
      FT y_normal_vw = this->get_y_cross_product(C, S, v, w);
      FT z_normal_vw = this->get_z_cross_product(C, S, v, w);

      FT dot_product_uv_vw = x_normal_uv*x_normal_vw + y_normal_uv*y_normal_vw + z_normal_uv*z_normal_vw;
      FT dot_product_uv_uv = x_normal_uv*x_normal_uv + y_normal_uv*y_normal_uv + z_normal_uv*z_normal_uv;
      FT dot_product_vw_vw = x_normal_vw*x_normal_vw + y_normal_vw*y_normal_vw + z_normal_vw*z_normal_vw;

      
      return FT(CGAL::sign(dot_product_uv_vw))*dot_product_uv_vw*dot_product_uv_vw/(dot_product_uv_uv*dot_product_vw_vw);
    }

    template <class ConformationType, class CovalentStructure>
    typename T_Molecular_primitive_internal_coordinates<ConformationType, CovalentStructure>::Isomerism_type
    T_Molecular_primitive_internal_coordinates<ConformationType, CovalentStructure>::get_cis_trans_orientation(const Conformation& C, const CovalentStructure& S, const Torsion_angle_rep& b)const
    {  
      //Computes the sign of the scalar product between uxv and vxw :
      //if positive, it is a cis isomer. If negative, it is trans
      //isomer. If it is 0, it is an impossible conformation.

      //I denote u(i, i+1), v(i+1, i+2) and w(i+2, i+3) for dihedrals.
      Bond_rep u = S.get_bond(b,0);//b.template get<0>();
      Bond_rep v = S.get_bond(b,1);//b.template get<1>();
      Bond_rep w = S.get_bond(b,2);//b.template get<2>();

      FT uv_x = this->get_dy(C, S, u)*this->get_dz(C, S, v) - this->get_dz(C, S, u)*this->get_dy(C, S, v);
      FT uv_y = this->get_dz(C, S, u)*this->get_dx(C, S, v) - this->get_dx(C, S, u)*this->get_dz(C, S, v);
      FT uv_z = this->get_dx(C, S, u)*this->get_dy(C, S, v) - this->get_dy(C, S, u)*this->get_dx(C, S, v);

      FT vw_x = this->get_dy(C, S, v)*this->get_dz(C, S, w) - this->get_dz(C, S, v)*this->get_dy(C, S, w);
      FT vw_y = this->get_dz(C, S, v)*this->get_dx(C, S, w) - this->get_dx(C, S, v)*this->get_dz(C, S, w);
      FT vw_z = this->get_dx(C, S, v)*this->get_dy(C, S, w) - this->get_dy(C, S, v)*this->get_dx(C, S, w);

      FT product = uv_x*vw_x + uv_y*vw_y + uv_z*vw_z;

      return CGAL::sign(product);
    }

    template <class ConformationType, class CovalentStructure>
    CGAL::Sign
    T_Molecular_primitive_internal_coordinates<ConformationType, CovalentStructure>::get_sign_of_torsion_angle(const Conformation& C, const CovalentStructure& S, const Torsion_angle_rep& b)const
    {
      //ADAPTED FROM Wales; original text is:
  
      // angle is returned in the range 0 to Pi.  dummy should take the
      // opposite sign from the torsion angle. Negative values of the
      // torsion should be subtracted from 2*pi.  This is only necessary
      // when the potential contains cos(phi+pi/4) terms because the
      // gradient is discontinuous when phi goes through pi for such terms
      // if phi is restricted to 0 < phi < pi.

      //FROM Tom
  
      //I use a slightly different calculation in order to obtain a
      //squared cosine for rational representation of internal coordinates
      //(I use dot product of normals, computed from cross products of uXv
      //and vXw). Here the trouble is that we loose the orientation of the
      //angle, so that this dummy thing allows to sign the angle
      //correctly.

      //I denote u(i, i+1), v(i+1, i+2) and w(i+2, i+3) for dihedrals and u(i, i+1), v(i, i+2) and w(i, i+3) for impropers.
      Bond_rep u = S.get_bond(b,0);//b.template get<0>();
      Bond_rep v = S.get_bond(b,1);//b.template get<1>();
      Bond_rep w = S.get_bond(b,2);//b.template get<2>();
      FT dummy =
	this->get_dx(C, S, w)*(-this->get_dy(C, S, u)*this->get_dz(C, S, v) + this->get_dy(C, S, v)*this->get_dz(C, S, u)) +  
	this->get_dy(C, S, w)*(-this->get_dx(C, S, v)*this->get_dz(C, S, u) + this->get_dx(C, S, u)*this->get_dz(C, S, v)) +   
	this->get_dz(C, S, w)*(-this->get_dx(C, S, u)*this->get_dy(C, S, v) + this->get_dx(C, S, v)*this->get_dy(C, S, u));


            return -CGAL::sign(dummy);
    }

    template <class ConformationType, class CovalentStructure>
    typename T_Molecular_primitive_internal_coordinates<ConformationType, CovalentStructure>::FT
    T_Molecular_primitive_internal_coordinates<ConformationType, CovalentStructure>:: get_torsion_angle(const Conformation& C, const CovalentStructure& S, const Torsion_angle_rep& b)const
    {
      FT angle = this->get_angle_from_signed_squared_cosine(this->get_signed_squared_cosine_of_torsion_angle(C, S, b));
      
      // The sign is ZERO when the four atoms are coplanar: the angle is then 0 or pi, whatever its sign
      if(this->get_sign_of_torsion_angle(C, S, b) == CGAL::NEGATIVE)
        angle = -angle;
      
      return angle;
    }

    template <class ConformationType, class CovalentStructure>
    typename T_Molecular_primitive_internal_coordinates<ConformationType, CovalentStructure>::FT
    T_Molecular_primitive_internal_coordinates<ConformationType, CovalentStructure>:: get_dihedral_angle(const Conformation& C, const CovalentStructure& S, const Torsion_angle_rep& b)const
    {
      return this->get_torsion_angle(C, S, b);
    }

  }//end namespace CSB

}//end namespace SBL

#endif
