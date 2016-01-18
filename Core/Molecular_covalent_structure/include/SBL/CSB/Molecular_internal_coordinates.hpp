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

#ifndef _SBL_CSB_MOLECULAR_INTERNAL_COORDINATES_HPP_
#define _SBL_CSB_MOLECULAR_INTERNAL_COORDINATES_HPP_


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

//NOTE: the format for internal coordinate is (bond distance, bond angle, torsion angle).

//However, it is possible to have an equivalent system with exact calculation of coordinates with
//(squared bond distance, signed squared cosine of bond angle, signed squared cosine of torsion angle)

//The two versions are possible with the constructions provided here,
//allowing exact calculations even in internal coordinates (may be for
//energy evaluation).

//Note also that in the computation of the torsion angle, a trick is
//necessary to give the sign to the angle, that is an additional step
//from the signed squared cosine. This should be removed at the end,
//by a better way to guess the angle.

namespace SBL
{

  namespace CSB
  {

    //List of classes
    template <class ConformationTraits> class T_Molecular_internal_coordinates;

    template <class ConformationTraits>
    class T_Molecular_internal_coordinates
    {

    public:

      typedef T_Molecular_internal_coordinates<ConformationTraits> Self;
  
      typedef typename ConformationTraits::FT                      FT; 
  
      typedef typename ConformationTraits::Conformation_type       Conformation_type; 
  
      typedef typename ConformationTraits::Particle_type           Particle_type; 
  
      typedef typename ConformationTraits::Bond_type               Bond_type; 

      //Approximate accessors:
  
    public:

      template <class OutputIterator>
      inline OutputIterator get_bond_distances(Conformation_type& C, OutputIterator out)const;

      template <class OutputIterator>
      inline OutputIterator get_bond_angles(Conformation_type& C, OutputIterator out)const;

      template <class OutputIterator>
      inline OutputIterator get_torsion_angles(Conformation_type& C, OutputIterator out)const;

      //Exact accessors:
  
    public:

      template <class OutputIterator>
      inline OutputIterator get_squared_bond_distances(Conformation_type& C, OutputIterator out)const;

      template <class OutputIterator>
      inline OutputIterator get_signed_squared_cosine_of_bond_angles(Conformation_type& C, OutputIterator out)const;

      template <class OutputIterator>
      inline OutputIterator get_signed_squared_cosine_of_torsion_angles(Conformation_type& C, OutputIterator out)const;

      //Private accessors:
  
    private:

      inline bool are_bonded(const Conformation_type& C, Bond_type u, Bond_type v)const;

      inline bool are_bonded(const Conformation_type& C, Particle_type p, Particle_type q, Particle_type r, Particle_type s)const;

      inline bool are_bonded(const Conformation_type& C, Bond_type u, Bond_type v, Bond_type w)const;

      //Get the x coordinate of the ith particle in the input conformation.
      inline FT get_x(const Conformation_type& C, Particle_type p)const;

      //Get the y coordinate of the ith particle in the input conformation.
      inline FT get_y(const Conformation_type& C, Particle_type p)const;

      //Get the z coordinate of the ith particle in the input conformation.
      inline FT get_z(const Conformation_type& C, Particle_type p)const;

      //Get the x coordinates distance between the ith and jth particle of the input conformation.
      inline FT get_dx(const Conformation_type& C, Particle_type p, Particle_type q)const;

      //Get the x coordinates distance between the ith and jth particle of the input conformation.
      inline FT get_dx(const Conformation_type& C, Bond_type u)const;

      //Get the x coordinates distance between the ith and jth particle of the input conformation.
      inline FT get_dy(const Conformation_type& C, Particle_type p, Particle_type q)const;

      //Get the x coordinates distance between the ith and jth particle of the input conformation.
      inline FT get_dy(const Conformation_type& C, Bond_type u)const;

      //Get the x coordinates distance between the ith and jth particle of the input conformation.
      inline FT get_dz(const Conformation_type& C, Particle_type p, Particle_type q)const;

      //Get the x coordinates distance between the ith and jth particle of the input conformation.
      inline FT get_dz(const Conformation_type& C, Bond_type u)const;

      //Given four particles at i, i+1, j and j+1, get the dot product
      //between the vectors (i, i+1) and (j, j+1)
      inline FT get_dot_product(const Conformation_type& C, Bond_type u, Bond_type v)const;

      //Get the x coordinate of the cross product of the vectors (i, i+1) and (j, j+1).
      inline FT get_x_cross_product(const Conformation_type& C, Bond_type u, Bond_type v)const;

      //Get the y coordinate of cross product of the vectors (i, i+1) and (j, j+1).
      inline FT get_y_cross_product(const Conformation_type& C, Bond_type u, Bond_type v)const;

      //Get the z coordinate of the cross product of the vectors (i, i+1) and (j, j+1).
      inline FT get_z_cross_product(const Conformation_type& C, Bond_type u, Bond_type v)const;

      //Get the squared norm of the cross product of the vectors (i, i+1) and (j, j+1).
      inline FT get_squared_norm_of_cross_product(const Conformation_type& C, Bond_type u, Bond_type v)const;

      inline FT get_angle_from_signed_squared_cosine(const FT& squared_cosine)const;

    public:

      //Get the squared distance between the ith and jth particle of the input conformation.
      inline FT get_squared_distance(const Conformation_type& C, Particle_type p, Particle_type q)const;

      //Get the distance between the ith and jth particle of the input conformation.
      inline FT get_distance(const Conformation_type& C, Particle_type p, Particle_type q)const;
      
      //Get the squared cosine of the bond angle designed by particles
      //(i, i+1, i+2). Since the square remove the sign, we add it to
      //remember the orientation. Note also that for bond angle, the
      //sign is always negative.
      inline FT get_signed_squared_cosine_of_bond_angle(const Conformation_type& C, Bond_type u, Bond_type v)const;

      //Get the bond angle designed by particles (i, i+1, i+2).
      inline FT get_bond_angle(const Conformation_type& C, Bond_type u, Bond_type v)const;

      //Get the squared sine of the torsion angle designed by
      //particles (i, i+1, i+2, i+3). Since the square remove the
      //sign, we add it to remember the orientation.
      inline FT get_signed_squared_cosine_of_torsion_angle(const Conformation_type& C, Bond_type u, Bond_type v, Bond_type w)const;

      inline CGAL::Sign get_sign_of_torsion_angle(const Conformation_type& C, Bond_type u, Bond_type v, Bond_type w)const;
      
      //Get the torsion angle designed by particles (i, i+1, i+2, i+3).
      inline FT get_torsion_angle(const Conformation_type& C, Bond_type u, Bond_type v, Bond_type w)const;
  
    };//end class T_Molecular_internal_coordinates

    template <class ConformationTraits>
    template <class OutputIterator>
    OutputIterator T_Molecular_internal_coordinates<ConformationTraits>::get_bond_distances(Conformation_type& C, OutputIterator out)const
    {
      *out = 0;
      for(typename ConformationTraits::Bonds_iterator it = ConformationTraits::bonds_begin(C); it != ConformationTraits::bonds_end(C); it++)
	*out = this->get_distance(C, ConformationTraits::get_particles(C, *it).first, ConformationTraits::get_particles(C, *it).second);
	
      return out;
    }

    template <class ConformationTraits>
    template <class OutputIterator>
    OutputIterator T_Molecular_internal_coordinates<ConformationTraits>::get_bond_angles(Conformation_type& C, OutputIterator out)const
    {
      *out = 0;
      *out = 0;
      for(typename ConformationTraits::Particles_iterator it = ConformationTraits::particles_begin(C); it != ConformationTraits::particles_end(C); it++)
	for(typename ConformationTraits::Bonds_from_particle_iterator jt = ConformationTraits::bonds_begin(C, *it); jt != ConformationTraits::bonds_end(C, *it); jt++)
	  for(typename ConformationTraits::Bonds_from_particle_iterator kt = jt; kt != ConformationTraits::bonds_end(C, *it); kt++)
	    if(this->are_bonded(C, ConformationTraits::get_mirror_bond(C, *jt), *kt))
	      *out = this->get_bond_angle(C, ConformationTraits::get_mirror_bond(C, *jt), *kt);
	
      return out;
    }

    template <class ConformationTraits>
    template <class OutputIterator>
    OutputIterator T_Molecular_internal_coordinates<ConformationTraits>::get_torsion_angles(Conformation_type& C, OutputIterator out)const
    {
      *out = 0;
      *out = 0;
      *out = 0;
      for(typename ConformationTraits::Bonds_iterator it = ConformationTraits::bonds_begin(C); it != ConformationTraits::bonds_end(C); it++)
	for(typename ConformationTraits::Bonds_from_particle_iterator jt = ConformationTraits::bonds_begin(C, ConformationTraits::get_particles(C,*it).first);
	    jt != ConformationTraits::bonds_end(C,  ConformationTraits::get_particles(C,*it).first); jt++)
	  for(typename ConformationTraits::Bonds_from_particle_iterator kt = ConformationTraits::bonds_begin(C, ConformationTraits::get_particles(C,*it).second);
	      kt != ConformationTraits::bonds_end(C,  ConformationTraits::get_particles(C,*it).second); kt++)
	    if(this->are_bonded(C, ConformationTraits::get_mirror_bond(C, *jt), *it, *kt))
	      *out = this->get_torsion_angle(C, ConformationTraits::get_mirror_bond(C, *jt), *it, *kt);
	
      return out;
    }

    template <class ConformationTraits>
    template <class OutputIterator>
    OutputIterator T_Molecular_internal_coordinates<ConformationTraits>::get_squared_bond_distances(Conformation_type& C, OutputIterator out)const
    {
      *out = 0;
      for(typename ConformationTraits::Bonds_iterator it = ConformationTraits::bonds_begin(C); it = ConformationTraits::bonds_end(C); it++)
	*out = this->get_squared_distance(C, ConformationTraits::get_particles(*it).first, ConformationTraits::get_particles(*it).second);
	
      return out;

    }

    template <class ConformationTraits>
    template <class OutputIterator>
    OutputIterator T_Molecular_internal_coordinates<ConformationTraits>::get_signed_squared_cosine_of_bond_angles(Conformation_type& C, OutputIterator out)const
    {
      *out = 0;
      *out = 0;
      for(typename ConformationTraits::Particles_iterator it = ConformationTraits::particles_begin(C); it = ConformationTraits::particles_end(C); it++)
	for(typename ConformationTraits::Bonds_from_particle_iterator jt = ConformationTraits::bonds_begin(C, *it); jt = ConformationTraits::bonds_end(C, *it); jt++)
	  for(typename ConformationTraits::Bonds_from_particle_iterator kt = jt; kt != ConformationTraits::bonds_end(C, *it); kt++)
	    if(this->are_bonded(C, ConformationTraits::get_particles(C, *jt).second, *it, ConformationTraits::get_particles(C, *kt).second))
	      *out = this->get_signed_squared_cosine_of_bond_angle(C, ConformationTraits::get_particles(C, *jt).second, *it, ConformationTraits::get_particles(C, *kt).second);
      
      return out;

    }

    template <class ConformationTraits>
    template <class OutputIterator>
    OutputIterator T_Molecular_internal_coordinates<ConformationTraits>::get_signed_squared_cosine_of_torsion_angles(Conformation_type& C, OutputIterator out)const
    {
      *out = 0;
      *out = 0;
      *out = 0;
      for(typename ConformationTraits::Bonds_iterator it = ConformationTraits::particles_begin(C); it = ConformationTraits::particles_end(C); it++)
	for(typename ConformationTraits::Bonds_from_particle_iterator jt = ConformationTraits::bonds_begin(C, ConformationTraits::get_particles(C,*it).first);
	    jt = ConformationTraits::bonds_end(C,  ConformationTraits::get_particles(C,*it).first); jt++)
	  for(typename ConformationTraits::Bonds_from_particle_iterator kt = ConformationTraits::bonds_begin(C, ConformationTraits::get_particles(C,*it).second);
	      kt = ConformationTraits::bonds_end(C,  ConformationTraits::get_particles(C,*it).second); kt++)
	    if(this->are_bonded(C, ConformationTraits::get_particles(C, *jt).second,
					      ConformationTraits::get_particles(C, *it).first, 
					      ConformationTraits::get_particles(C, *it).second, 
					      ConformationTraits::get_particles(C, *kt).second))
	      *out = this->get_signed_squared_cosine_of_torsion_angle(C, ConformationTraits::get_particles(C, *jt).second, ConformationTraits::get_particles(C, *it).first,
								      ConformationTraits::get_particles(C, *it).second, ConformationTraits::get_particles(C, *kt).second);
      return out;
    }

    template <class ConformationTraits>
    bool
    T_Molecular_internal_coordinates<ConformationTraits>::are_bonded(const Conformation_type& C, Bond_type u, Bond_type v)const
    {
      return ConformationTraits::get_particles(C, u).second == ConformationTraits::get_particles(C, v).first &&
	ConformationTraits::get_particles(C, u).first != ConformationTraits::get_particles(C, v).second &&
	ConformationTraits::are_bonded(C, ConformationTraits::get_particles(C, u).first,
				       ConformationTraits::get_particles(C, u).second) &&
	ConformationTraits::are_bonded(C, ConformationTraits::get_particles(C, v).first,
				       ConformationTraits::get_particles(C, v).second);
    }

    template <class ConformationTraits>
    bool
    T_Molecular_internal_coordinates<ConformationTraits>::are_bonded(const Conformation_type& C, Bond_type u, Bond_type v, Bond_type w)const
    {
      return ConformationTraits::get_particles(C, u).first != ConformationTraits::get_particles(C, w).second &&
	this->are_bonded(C, u, v) && this->are_bonded(C, v, w);
    }

    template <class ConformationTraits>
    bool
    T_Molecular_internal_coordinates<ConformationTraits>::are_bonded(const Conformation_type& C, Particle_type p, Particle_type q, Particle_type r, Particle_type s)const
    {
      return p != r && p != s && q != s &&
	ConformationTraits::are_bonded(C, p, q) &&
	ConformationTraits::are_bonded(C, q, r) &&
	ConformationTraits::are_bonded(C, r, s);
    }


    template <class ConformationTraits>
    typename  T_Molecular_internal_coordinates<ConformationTraits>::FT
    T_Molecular_internal_coordinates<ConformationTraits>::get_x(const Conformation_type& C, Particle_type p)const
    {
      return ConformationTraits::get_x(C, p);
    }

    template <class ConformationTraits>
    typename  T_Molecular_internal_coordinates<ConformationTraits>::FT
    T_Molecular_internal_coordinates<ConformationTraits>::get_y(const Conformation_type& C, Particle_type p)const
    {
      return ConformationTraits::get_y(C, p);
    }

    template <class ConformationTraits>
    typename  T_Molecular_internal_coordinates<ConformationTraits>::FT
    T_Molecular_internal_coordinates<ConformationTraits>::get_z(const Conformation_type& C, Particle_type p)const
    {
      return ConformationTraits::get_z(C, p);
    }

    template <class ConformationTraits>
    typename T_Molecular_internal_coordinates<ConformationTraits>::FT
    T_Molecular_internal_coordinates<ConformationTraits>::get_dx(const Conformation_type& C, Particle_type p, Particle_type q)const
    {
      return this->get_x(C, q) - this->get_x(C, p);
    }

    template <class ConformationTraits>
    typename T_Molecular_internal_coordinates<ConformationTraits>::FT
    T_Molecular_internal_coordinates<ConformationTraits>::get_dx(const Conformation_type& C, Bond_type u)const
    {
      return this->get_dx(C, ConformationTraits::get_particles(C, u).first, ConformationTraits::get_particles(C, u).second);
    }

    template <class ConformationTraits>
    typename T_Molecular_internal_coordinates<ConformationTraits>::FT
    T_Molecular_internal_coordinates<ConformationTraits>::get_dy(const Conformation_type& C, Particle_type p, Particle_type q)const
    {
      return this->get_y(C, q) - this->get_y(C, p);
    }

    template <class ConformationTraits>
    typename T_Molecular_internal_coordinates<ConformationTraits>::FT
    T_Molecular_internal_coordinates<ConformationTraits>::get_dy(const Conformation_type& C, Bond_type u)const
    {
      return this->get_dy(C, ConformationTraits::get_particles(C, u).first, ConformationTraits::get_particles(C, u).second);
    }

    template <class ConformationTraits>
    typename T_Molecular_internal_coordinates<ConformationTraits>::FT
    T_Molecular_internal_coordinates<ConformationTraits>::get_dz(const Conformation_type& C, Particle_type p, Particle_type q)const
    {
      return this->get_z(C, q) - this->get_z(C, p);
    }

    template <class ConformationTraits>
    typename T_Molecular_internal_coordinates<ConformationTraits>::FT
    T_Molecular_internal_coordinates<ConformationTraits>::get_dz(const Conformation_type& C, Bond_type u)const
    {
      return this->get_dz(C, ConformationTraits::get_particles(C, u).first, ConformationTraits::get_particles(C, u).second);
    }

    template <class ConformationTraits>
    typename T_Molecular_internal_coordinates<ConformationTraits>::FT
    T_Molecular_internal_coordinates<ConformationTraits>::get_squared_distance(const Conformation_type& C, Particle_type p, Particle_type q)const
    {
      FT dx = this->get_dx(C, p, q);
      FT dy = this->get_dy(C, p, q);
      FT dz = this->get_dz(C, p, q);
      return dx*dx + dy*dy + dz*dz;
    }

    template <class ConformationTraits>
    typename T_Molecular_internal_coordinates<ConformationTraits>::FT
    T_Molecular_internal_coordinates<ConformationTraits>::get_distance(const Conformation_type& C, Particle_type p, Particle_type q)const
    {
      return CGAL::sqrt(this->get_squared_distance(C, p, q));
    }

    template <class ConformationTraits>
    typename T_Molecular_internal_coordinates<ConformationTraits>::FT
    T_Molecular_internal_coordinates<ConformationTraits>::get_dot_product(const Conformation_type& C, Bond_type u, Bond_type v)const
    {
      FT dxi = this->get_dx(C, ConformationTraits::get_particles(C, u).first, ConformationTraits::get_particles(C, u).second);
      FT dyi = this->get_dy(C, ConformationTraits::get_particles(C, u).first, ConformationTraits::get_particles(C, u).second);
      FT dzi = this->get_dz(C, ConformationTraits::get_particles(C, u).first, ConformationTraits::get_particles(C, u).second);
      FT dxj = this->get_dx(C, ConformationTraits::get_particles(C, v).first, ConformationTraits::get_particles(C, v).second);
      FT dyj = this->get_dy(C, ConformationTraits::get_particles(C, v).first, ConformationTraits::get_particles(C, v).second);
      FT dzj = this->get_dz(C, ConformationTraits::get_particles(C, v).first, ConformationTraits::get_particles(C, v).second);
      return dxi*dxj + dyi*dyj + dzi*dzj;
    }

    template <class ConformationTraits>
    typename T_Molecular_internal_coordinates<ConformationTraits>::FT
    T_Molecular_internal_coordinates<ConformationTraits>::get_x_cross_product(const Conformation_type& C, Bond_type u, Bond_type v)const
    {
      FT dyi = this->get_dy(C, ConformationTraits::get_particles(C, u).first, ConformationTraits::get_particles(C, u).second);
      FT dzi = this->get_dz(C, ConformationTraits::get_particles(C, u).first, ConformationTraits::get_particles(C, u).second);
      FT dyj = this->get_dy(C, ConformationTraits::get_particles(C, v).first, ConformationTraits::get_particles(C, v).second);
      FT dzj = this->get_dz(C, ConformationTraits::get_particles(C, v).first, ConformationTraits::get_particles(C, v).second);
      return dyi*dzj - dyj*dzi;  
    }

    template <class ConformationTraits>
    typename T_Molecular_internal_coordinates<ConformationTraits>::FT
    T_Molecular_internal_coordinates<ConformationTraits>::get_y_cross_product(const Conformation_type& C, Bond_type u, Bond_type v)const
    {
      FT dxi = this->get_dx(C, ConformationTraits::get_particles(C, u).first, ConformationTraits::get_particles(C, u).second);
      FT dzi = this->get_dz(C, ConformationTraits::get_particles(C, u).first, ConformationTraits::get_particles(C, u).second);
      FT dxj = this->get_dx(C, ConformationTraits::get_particles(C, v).first, ConformationTraits::get_particles(C, v).second);
      FT dzj = this->get_dz(C, ConformationTraits::get_particles(C, v).first, ConformationTraits::get_particles(C, v).second);
      return dxj*dzi - dxi*dzj;  
    }

    template <class ConformationTraits>
    typename T_Molecular_internal_coordinates<ConformationTraits>::FT
    T_Molecular_internal_coordinates<ConformationTraits>::get_z_cross_product(const Conformation_type& C, Bond_type u, Bond_type v)const
    {
      FT dxi = this->get_dx(C, ConformationTraits::get_particles(C, u).first, ConformationTraits::get_particles(C, u).second);
      FT dyi = this->get_dy(C, ConformationTraits::get_particles(C, u).first, ConformationTraits::get_particles(C, u).second);
      FT dxj = this->get_dx(C, ConformationTraits::get_particles(C, v).first, ConformationTraits::get_particles(C, v).second);
      FT dyj = this->get_dy(C, ConformationTraits::get_particles(C, v).first, ConformationTraits::get_particles(C, v).second);
      return dxi*dyj - dxj*dyi;  
    }

    template <class ConformationTraits>
    typename T_Molecular_internal_coordinates<ConformationTraits>::FT
    T_Molecular_internal_coordinates<ConformationTraits>::get_squared_norm_of_cross_product(const Conformation_type& C, Bond_type u, Bond_type v)const
    {
      FT dot_product_uu = this->get_dot_product(C, u, u);
      FT dot_product_vv = this->get_dot_product(C, v, v);
      FT dot_product_uv = this->get_dot_product(C, u, v);
      return dot_product_uu*dot_product_vv - dot_product_uv*dot_product_uv;
    }

    template <class ConformationTraits>
    typename T_Molecular_internal_coordinates<ConformationTraits>::FT
    T_Molecular_internal_coordinates<ConformationTraits>::get_angle_from_signed_squared_cosine(const FT& squared_cosine)const
    {
      CGAL::Sign sign = CGAL::sign(squared_cosine);
      FT double_angle_cosine = 2*CGAL::abs(squared_cosine) - 1;
      FT angle = SBL::GT::Trigonometric_interval_kernel::Get_arc_cosinus()(double_angle_cosine)/2;
      if(sign == CGAL::NEGATIVE)
	angle = CGAL_PI - angle;
      return angle;
    }

    template <class ConformationTraits>
    typename T_Molecular_internal_coordinates<ConformationTraits>::FT
    T_Molecular_internal_coordinates<ConformationTraits>::get_signed_squared_cosine_of_bond_angle(const Conformation_type& C, Bond_type u, Bond_type v)const
    {
      assert(this->are_bonded(C, u, v));
      FT dot_product_uu = this->get_dot_product(C, u, u);
      FT dot_product_vv = this->get_dot_product(C, v, v);
      FT dot_product_uv = this->get_dot_product(C, u, v);

      //Note that the cosine of the bond angle should be negative, but its
      //squared from remove the sign. We add the sign here to remember it  
      return -dot_product_uv*dot_product_uv/(dot_product_uu*dot_product_vv);
    }

    template <class ConformationTraits>
    typename T_Molecular_internal_coordinates<ConformationTraits>::FT
    T_Molecular_internal_coordinates<ConformationTraits>:: get_bond_angle(const Conformation_type& C, Bond_type u, Bond_type v)const
    {
      return this->get_angle_from_signed_squared_cosine(this->get_signed_squared_cosine_of_bond_angle(C, u, v));
    }

    template <class ConformationTraits>
    typename T_Molecular_internal_coordinates<ConformationTraits>::FT
    T_Molecular_internal_coordinates<ConformationTraits>::get_signed_squared_cosine_of_torsion_angle(const Conformation_type& C, Bond_type u, Bond_type v, Bond_type w)const
    {
      assert(this->are_bonded(C, u, v, w));
  
      //I denote u(i, i+1), v(i+1, i+2) and w(i+2, i+3).

      FT x_normal_uv = this->get_x_cross_product(C, u, v);
      FT y_normal_uv = this->get_y_cross_product(C, u, v);
      FT z_normal_uv = this->get_z_cross_product(C, u, v);

      FT x_normal_vw = this->get_x_cross_product(C, v, w);
      FT y_normal_vw = this->get_y_cross_product(C, v, w);
      FT z_normal_vw = this->get_z_cross_product(C, v, w);

      FT dot_product_uv_vw = x_normal_uv*x_normal_vw + y_normal_uv*y_normal_vw + z_normal_uv*z_normal_vw;
      FT dot_product_uv_uv = x_normal_uv*x_normal_uv + y_normal_uv*y_normal_uv + z_normal_uv*z_normal_uv;
      FT dot_product_vw_vw = x_normal_vw*x_normal_vw + y_normal_vw*y_normal_vw + z_normal_vw*z_normal_vw;

      return CGAL::sign(dot_product_uv_vw)*dot_product_uv_vw*dot_product_uv_vw/(dot_product_uv_uv*dot_product_vw_vw);
    }

    template <class ConformationTraits>
    CGAL::Sign
    T_Molecular_internal_coordinates<ConformationTraits>::get_sign_of_torsion_angle(const Conformation_type& C, Bond_type u, Bond_type v, Bond_type w)const
    {
      //ADAPTED FROM Wales; original text is:
  
      // angle is returned in the range 0 to Pi.  dummy should take the
      // opposite sign from the dihedral angle. Negative values of the
      // dihedral should be subtracted from 2*pi.  This is only necessary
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

      FT dummy =
	this->get_dx(C, w)*(-this->get_dy(C, u)*this->get_dz(C, v) + this->get_dy(C, v)*this->get_dz(C, u)) +  
	this->get_dy(C, w)*(-this->get_dx(C, v)*this->get_dz(C, u) + this->get_dx(C, u)*this->get_dz(C, v)) +   
	this->get_dz(C, w)*(-this->get_dx(C, u)*this->get_dy(C, v) + this->get_dx(C, v)*this->get_dy(C, u));

      return -CGAL::sign(dummy);
    }

    template <class ConformationTraits>
    typename T_Molecular_internal_coordinates<ConformationTraits>::FT
    T_Molecular_internal_coordinates<ConformationTraits>:: get_torsion_angle(const Conformation_type& C, Bond_type u, Bond_type v, Bond_type w)const
    {
      FT angle = this->get_angle_from_signed_squared_cosine(this->get_signed_squared_cosine_of_torsion_angle(C, u, v, w));

      return this->get_sign_of_torsion_angle(C, u, v, w) * angle;
    }

  }//end namespace CSB

}//end namespace SBL

#endif
