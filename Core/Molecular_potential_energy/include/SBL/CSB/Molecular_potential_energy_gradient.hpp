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
#ifndef _SBL_CSB_MOLECULAR_POTENTIAL_ENERGY_GRADIENT_HPP_
#define _SBL_CSB_MOLECULAR_POTENTIAL_ENERGY_GRADIENT_HPP_


/**
   \file Molecular_potential_energy_gradient.hpp
   \brief Potential energy gradient calculation of a molecular conformation from its covalent structure.
   \author Frederic Cazals and Tom Dreyfus
   \details
   <b>Namespace</b>: CSB\n

  <b>Dependency level</b>: 0\n
 
   <b>Dependency list</b> : None\n

   <b>External Dependency list</b> : 

*/

#ifndef _STL_STDC_PREDEF_H_
#define _STL_STDC_PREDEF_H_
#include <stdc-predef.h>
#endif

#ifndef _STL_MATH_H_
#define _STL_MATH_H_
#include <math.h>
#endif

#ifndef _STL_ASSERT_H_
#define _STL_ASSERT_H_
#include <assert.h>
#endif

#ifndef _SBL_CSB_AD_BUFFER_HPP_
#include <SBL/CSB/AD_buffer.hpp>
#endif

namespace SBL
{
  namespace CSB
  {
  
    //List of classes
    template <class MolecularCovalentStructure,
	      class MolecularForceFieldsParameters>
    class T_Molecular_potential_energy_gradient;

    /**
       \sbl_add_package_main_class{Molecular_potential_energy,T_Molecular_potential_energy_gradient,
       
       Potential energy gradient calculation of a molecular conformation from its covalent structure.,

       \details Potential energy gradient calculation of a molecular conformation from its covalent structure.


       \tparam MolecularCovalentStructure Representation of the covalent structure of a molecule.

       \tparam MolecularForceFieldsParameters Model of parameters used for defining the equilibrium bond lengths\, bond angles and torsion angles.
       }
    */    
    template <class MolecularCovalentStructure,
	      class MolecularForceFieldsParameters>
    class T_Molecular_potential_energy_gradient
    {

    public:

      typedef T_AD_buffer<> AD_buffer;

      typedef T_AD_stack<> AD_stack;

      /******************** Conformation_traits_BLN.C */

    public:

      typedef struct
      {
	unsigned index;
	double   coordinates[3];
	char     particle_name;
	char     secondary_structure_name;
      } Particle_type;
      
      typedef struct
      {
	unsigned first;
	unsigned second;
      } Bond_type;

      typedef struct
      {
	Particle_type     particles[69];
	Bond_type         bonds[68];
      } Conformation_type;

      typedef struct
      {
	const Particle_type* x;
      } Particles_iterator;

      typedef struct
      {
	const Bond_type* x;
      } Bonds_iterator;
      
      typedef struct
      {
	const Bond_type* x;	
      } Bonds_from_particle_iterator;
      
      typedef struct {
	double coordinates[3];
      } Particle_type_b;
      typedef struct {
	Particle_type_b particles[69];
      } Conformation_type_b;
      typedef struct {
	Particle_type_b *x;
      } Particles_iterator_b;
      typedef struct {
	double coordinates[3];
      } Particle_type_d;
      typedef struct {
	Particle_type_d particles[69];
      } Conformation_type_d;
      typedef struct {
	Particle_type_d *x;
      } Particles_iterator_d;
      
      static const unsigned Conformation_number_of_particle_types;

      static const unsigned Conformation_number_of_sse_types;

      static const unsigned Conformation_number_of_particles;
      
      static const char Conformation_particle_name[69];
      
      static const char Conformation_secondary_structure[69];
      
      static const unsigned Conformation_get_dimension(const Conformation_type* C)
      {
	return 3*69;
      }
      static double Conformation_get_x(const Conformation_type* C, const Particle_type* p)
      {
	return p->coordinates[0];
      }

      static double Conformation_get_y(const Conformation_type* C, const Particle_type* p)
      {
	return p->coordinates[1];
      }

      static double Conformation_get_z(const Conformation_type* C, const Particle_type* p)
      {
	return p->coordinates[2];
      }

      static const char Conformation_get_particle_name(const Conformation_type* C, const Particle_type* p)
      {
	return p->particle_name;
      }

      static const char Conformation_get_secondary_structure(const Conformation_type* C, const Particle_type* p)
      {
	return p->secondary_structure_name;
      }

      static Particles_iterator Conformation_particles_begin(const Conformation_type* C)
      {
	Particles_iterator it;
	it.x = &C->particles[0];
	return it;
      }

      static Particles_iterator Conformation_particles_end(const Conformation_type* C)
      {
	Particles_iterator it;
	it.x = &C->particles[69];
	return it;
      }

      static Bonds_iterator Conformation_bonds_begin(const Conformation_type* C)
      {
	Bonds_iterator it;
	it.x = &C->bonds[0];
	return it;
      }

      static Bonds_iterator Conformation_bonds_end(const Conformation_type* C)
      {
	Bonds_iterator it;
	it.x = &C->bonds[68];
	return it;
      }

      static Bonds_from_particle_iterator Conformation_bonds_from_particle_begin(const Conformation_type* C, const Particle_type* p)
      {
	Bonds_from_particle_iterator it;
	if(p->index == 68)
	  it.x = &C->bonds[p->index - 1];
	else
	  it.x = &C->bonds[p->index];
	return it;
      }

      static Bonds_from_particle_iterator Conformation_bonds_from_particle_end(const Conformation_type* C, const Particle_type* p)
      {
	Bonds_from_particle_iterator it;
	if(p->index == 68)
	  it.x = &C->bonds[p->index - 1];
	else
	  it.x = &C->bonds[p->index + 1];
	return it;
      }

      static Particles_iterator* Conformation_particles_increment(Particles_iterator* it)
      {
	it->x++;
	return it;
      }

      static int Conformation_particles_are_equal(Particles_iterator* it, Particles_iterator* jt)
      {
	return it->x == jt->x;
      }

      static const Particle_type* Conformation_particles_value(Particles_iterator* it)
      {
	return it->x;
      }

      static Bonds_iterator* Conformation_bonds_increment(Bonds_iterator* it)
      {
	it->x++;
	return it;
      }

      static int Conformation_bonds_are_equal(Bonds_iterator* it, Bonds_iterator* jt)
      {
	return it->x == jt->x;
      }

      static const Bond_type* Conformation_bonds_value(Bonds_iterator* it)
      {
	return it->x;
      }

      static Bonds_from_particle_iterator* Conformation_bonds_from_particle_increment(Bonds_from_particle_iterator* it)
      {
	it->x++;
	return it;
      }

      static int Conformation_bonds_from_particle_are_equal(Bonds_from_particle_iterator* it, Bonds_from_particle_iterator* jt)
      {
	return it->x == jt->x;
      }

      static const Bond_type* Conformation_bonds_from_particle_value(Bonds_from_particle_iterator* it)
      {
	return it->x;
      }

      static int Conformation_are_equal(const Conformation_type* C, const Particle_type* p, const Particle_type* q)
      {
	return p->index == q->index;
      }


      static int Conformation_are_bonded(const Conformation_type* C, const Particle_type* p, const Particle_type* q)
      {
	if(p->index < q->index)
	  return p->index + 1 == q->index;
	else
	  return q->index + 1 == p->index;
      }

      static Bond_type Conformation_get_bond(const Conformation_type* C, const Particle_type* p, const Particle_type* q)
      {
	Bond_type u;
	u.first = p->index;
	u.second = q->index;
	return u;
      }

      static Bond_type Conformation_get_mirror_bond(const Conformation_type* C, const Bond_type* u)
      {
	Bond_type v;
	v.first = u->second;
	v.second = u->first;
	return v;
      }

      static const Particle_type* Conformation_get_first_particle(const Conformation_type* C, const Bond_type* u)
      {
	return &C->particles[u->first];
      }

      static const Particle_type* Conformation_get_second_particle(const Conformation_type* C, const Bond_type* u)
      {
	return &C->particles[u->second];
      }




      /******************** Molecular_force_fields_parameters_BLN.c */

      

      static unsigned ForceFieldsParameters_get_index_from_particle_name(char i)
      {
	unsigned j;
	switch(i)
	  {
	  case 'B' : j = 0; break;
	  case 'L' : j = 1; break;
	  case 'N' : j = 2; break;
	  }
	return j; 
      }

      static unsigned ForceFieldsParameters_get_index_from_sse(char i)
      {
	unsigned j;
	switch(i)
	  {
	  case 'H' : j = 0; break;
	  case 'E' : j = 1; break;
	  case 'T' : j = 2; break;
	  }
	return j; 
      }

      
      static const double ForceFieldsParameters_equilibrium_bond_length[9];
      
      static unsigned ForceFieldsParameters_get_bond_length_index(char i, char j)
      {
	return ForceFieldsParameters_get_index_from_particle_name(i) + ForceFieldsParameters_get_index_from_particle_name(j)*3;
      }
  
      static const double ForceFieldsParameters_bond_length_force_constant;
      
      static const double ForceFieldsParameters_equilibrium_bond_angle[27];

      static unsigned ForceFieldsParameters_get_bond_angle_index(char i, char j, char k)
      {
	return ForceFieldsParameters_get_index_from_particle_name(i) + ForceFieldsParameters_get_index_from_particle_name(j)*3 + ForceFieldsParameters_get_index_from_particle_name(k)*9;
      }

      static const double ForceFieldsParameters_bond_angle_force_constant;
      
      static const double ForceFieldsParameters_dihedral_coefficients[12];

      static unsigned ForceFieldsParameters_get_dihedral_index(char i, unsigned j)
      {
	return j + ForceFieldsParameters_get_index_from_sse(i)*4;
      }
  
      static const unsigned ForceFieldsParameters_DIHEDRAL_DEGREE;
    
      static const double ForceFieldsParameters_equilibrium_torsion_angle[81];

      static unsigned ForceFieldsParameters_get_torsion_index(char i, char j, char k, char l)
      {
	return ForceFieldsParameters_get_index_from_particle_name(i) + ForceFieldsParameters_get_index_from_particle_name(j)*3 + ForceFieldsParameters_get_index_from_particle_name(k)*9 + ForceFieldsParameters_get_index_from_particle_name(l)*27;
      }

          
      static const double ForceFieldsParameters_torsion_angle_force_constant;

      //ljrepnn = 0
      //ljrepll = 2/3
      //ljrepbb = -1
      static const double ForceFieldsParameters_Lennard_Jones_attractive_constants[9];
    
      //ljrepnn = 1
      //ljrepll = 2/3
      //ljrepbb = 1
      static const double ForceFieldsParameters_Lennard_Jones_repulsive_constants[9];
     

      static unsigned ForceFieldsParameters_get_Lennard_Jones_index(char i, char j)
      {
	return ForceFieldsParameters_get_index_from_particle_name(i) + ForceFieldsParameters_get_index_from_particle_name(j)*3;
      }



      /******************** Molecular_internal_coordinates.c */

      
      static int InternalCoordinates_pair_are_bonded(const Conformation_type* C, const Bond_type* u, const Bond_type* v)
      {
	return Conformation_are_equal(C, Conformation_get_second_particle(C, u),
				      Conformation_get_first_particle(C, v)) &&
	  !Conformation_are_equal(C, Conformation_get_first_particle(C, u),
				  Conformation_get_second_particle(C, v)) &&
	  Conformation_are_bonded(C, Conformation_get_first_particle(C, u),
				  Conformation_get_second_particle(C, u)) &&
	  Conformation_are_bonded(C, Conformation_get_first_particle(C, v),
				  Conformation_get_second_particle(C, v));
      }

      static int InternalCoordinates_quadruple_are_bonded(const Conformation_type* C, const Particle_type* p, const Particle_type* q, const Particle_type* r, const Particle_type* s)
      {
	return !Conformation_are_equal(C, p, r) && !Conformation_are_equal(C, p, s) && !Conformation_are_equal(C, q, s) &&
	  Conformation_are_bonded(C, p, q) &&
	  Conformation_are_bonded(C, q, r) &&
	  Conformation_are_bonded(C, r, s);
      }

      static double InternalCoordinates_get_dx(const Conformation_type* C, const Particle_type* p, const Particle_type* q)
      {
	return Conformation_get_x(C, q) - Conformation_get_x(C, p);
      }

      static double InternalCoordinates_get_dy(const Conformation_type* C, const Particle_type* p, const Particle_type* q)
      {
	return Conformation_get_y(C, q) - Conformation_get_y(C, p);
      }

      static double InternalCoordinates_get_dz(const Conformation_type* C, const Particle_type* p, const Particle_type* q)
      {
	return Conformation_get_z(C, q) - Conformation_get_z(C, p);
      }
      
      static double InternalCoordinates_get_squared_distance(const Conformation_type* C, const Particle_type* p, const Particle_type* q)
      {
	double dx = InternalCoordinates_get_dx(C, p, q);
	double dy = InternalCoordinates_get_dy(C, p, q);
	double dz = InternalCoordinates_get_dz(C, p, q);
	return dx*dx + dy*dy + dz*dz;
      }
     
      static double InternalCoordinates_get_distance(const Conformation_type* C, const Particle_type* p, const Particle_type* q)
      {
	return sqrt(InternalCoordinates_get_squared_distance(C, p, q));
      }
      
      static double InternalCoordinates_get_dot_product(const Conformation_type* C, const Bond_type* u, const Bond_type* v)
      {
	double dxi = InternalCoordinates_get_dx(C, Conformation_get_first_particle(C, u), Conformation_get_second_particle(C, u));
	double dyi = InternalCoordinates_get_dy(C, Conformation_get_first_particle(C, u), Conformation_get_second_particle(C, u));
	double dzi = InternalCoordinates_get_dz(C, Conformation_get_first_particle(C, u), Conformation_get_second_particle(C, u));
	double dxj = InternalCoordinates_get_dx(C, Conformation_get_first_particle(C, v), Conformation_get_second_particle(C, v));
	double dyj = InternalCoordinates_get_dy(C, Conformation_get_first_particle(C, v), Conformation_get_second_particle(C, v));
	double dzj = InternalCoordinates_get_dz(C, Conformation_get_first_particle(C, v), Conformation_get_second_particle(C, v));
	return dxi*dxj + dyi*dyj + dzi*dzj;
      }
      
      static double InternalCoordinates_get_x_cross_product(const Conformation_type* C, const Bond_type* u, const Bond_type* v)
      {
	double dyi = InternalCoordinates_get_dy(C, Conformation_get_first_particle(C, u), Conformation_get_second_particle(C, u));
	double dzi = InternalCoordinates_get_dz(C, Conformation_get_first_particle(C, u), Conformation_get_second_particle(C, u));
	double dyj = InternalCoordinates_get_dy(C, Conformation_get_first_particle(C, v), Conformation_get_second_particle(C, v));
	double dzj = InternalCoordinates_get_dz(C, Conformation_get_first_particle(C, v), Conformation_get_second_particle(C, v));
	return dyi*dzj - dyj*dzi;  
      }
      
      static double InternalCoordinates_get_y_cross_product(const Conformation_type* C, const Bond_type* u, const Bond_type* v)
      {
	double dxi = InternalCoordinates_get_dx(C, Conformation_get_first_particle(C, u), Conformation_get_second_particle(C, u));
	double dzi = InternalCoordinates_get_dz(C, Conformation_get_first_particle(C, u), Conformation_get_second_particle(C, u));
	double dxj = InternalCoordinates_get_dx(C, Conformation_get_first_particle(C, v), Conformation_get_second_particle(C, v));
	double dzj = InternalCoordinates_get_dz(C, Conformation_get_first_particle(C, v), Conformation_get_second_particle(C, v));
	return dxj*dzi - dxi*dzj;  
      }
      
      static double InternalCoordinates_get_z_cross_product(const Conformation_type* C, const Bond_type* u, const Bond_type* v)
      {
	double dxi = InternalCoordinates_get_dx(C, Conformation_get_first_particle(C, u), Conformation_get_second_particle(C, u));
	double dyi = InternalCoordinates_get_dy(C, Conformation_get_first_particle(C, u), Conformation_get_second_particle(C, u));
	double dxj = InternalCoordinates_get_dx(C, Conformation_get_first_particle(C, v), Conformation_get_second_particle(C, v));
	double dyj = InternalCoordinates_get_dy(C, Conformation_get_first_particle(C, v), Conformation_get_second_particle(C, v));
	return dxi*dyj - dxj*dyi;  
      }
      
      static double InternalCoordinates_get_squared_norm_of_cross_product(const Conformation_type* C, const Bond_type* u, const Bond_type* v)
      {
	double dot_product_uu = InternalCoordinates_get_dot_product(C, u, u);
	double dot_product_vv = InternalCoordinates_get_dot_product(C, v, v);
	double dot_product_uv = InternalCoordinates_get_dot_product(C, u, v);
	return dot_product_uu*dot_product_vv - dot_product_uv*dot_product_uv;
      }
      
      static double InternalCoordinates_get_angle_from_signed_squared_cosine(double squared_cosine)
      {
	int sign = squared_cosine > 0 ? 1 : -1;
	if(squared_cosine == 0)
	  sign = 0;
	double double_angle_cosine = 2*sign*squared_cosine - 1;
	double angle = acos(double_angle_cosine)/2;
	if(sign < 0)
	  angle = M_PI - angle;
	return angle;
      }
      
      static double InternalCoordinates_get_signed_squared_cosine_of_bond_angle(const Conformation_type* C, const Bond_type* u, const Bond_type* v)
      {
	assert(InternalCoordinates_pair_are_bonded(C, u, v));
	double dot_product_uu = InternalCoordinates_get_dot_product(C, u, u);
	double dot_product_vv = InternalCoordinates_get_dot_product(C, v, v);
	double dot_product_uv = InternalCoordinates_get_dot_product(C, u, v);

	//Note that the cosine of the bond angle should be negative, but its
	//squared from remove the sign. We add the sign here to remember it  
	return -dot_product_uv*dot_product_uv/(dot_product_uu*dot_product_vv);
      }
      
      static double InternalCoordinates_get_bond_angle(const Conformation_type* C, const Bond_type* u, const Bond_type* v)
      {
	return InternalCoordinates_get_angle_from_signed_squared_cosine(InternalCoordinates_get_signed_squared_cosine_of_bond_angle(C, u, v));
      }
      
      static double InternalCoordinates_get_signed_squared_cosine_of_torsion_angle(const Conformation_type* C, const Bond_type* u, const Bond_type* v, const Bond_type* w)
      {  
	//I denote u(i, i+1), v(i+1, i+2) and w(i+2, i+3).

	double x_normal_uv = InternalCoordinates_get_x_cross_product(C, u, v);
	double y_normal_uv = InternalCoordinates_get_y_cross_product(C, u, v);
	double z_normal_uv = InternalCoordinates_get_z_cross_product(C, u, v);

	double x_normal_vw = InternalCoordinates_get_x_cross_product(C, v, w);
	double y_normal_vw = InternalCoordinates_get_y_cross_product(C, v, w);
	double z_normal_vw = InternalCoordinates_get_z_cross_product(C, v, w);

	double dot_product_uv_vw = x_normal_uv*x_normal_vw + y_normal_uv*y_normal_vw + z_normal_uv*z_normal_vw;
	double dot_product_uv_uv = x_normal_uv*x_normal_uv + y_normal_uv*y_normal_uv + z_normal_uv*z_normal_uv;
	double dot_product_vw_vw = x_normal_vw*x_normal_vw + y_normal_vw*y_normal_vw + z_normal_vw*z_normal_vw;

	int sign = dot_product_uv_vw > 0 ? 1 : -1;
	if(dot_product_uv_vw == 0)
	  sign = 0;
	return sign*dot_product_uv_vw*dot_product_uv_vw/(dot_product_uv_uv*dot_product_vw_vw);
      }
      
      static int InternalCoordinates_get_sign_of_torsion_angle(const Conformation_type* C, const Bond_type* u, const Bond_type* v, const Bond_type* w)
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

	double dummy =
	  InternalCoordinates_get_dx(C, Conformation_get_first_particle(C, w), Conformation_get_second_particle(C, w))*(-InternalCoordinates_get_dy(C, Conformation_get_first_particle(C, u), Conformation_get_second_particle(C, u))*InternalCoordinates_get_dz(C, Conformation_get_first_particle(C, v), Conformation_get_second_particle(C, v)) + InternalCoordinates_get_dy(C, Conformation_get_first_particle(C, v), Conformation_get_second_particle(C, v))*InternalCoordinates_get_dz(C, Conformation_get_first_particle(C, u), Conformation_get_second_particle(C, u))) +  
	  InternalCoordinates_get_dy(C, Conformation_get_first_particle(C, w), Conformation_get_second_particle(C, w))*(-InternalCoordinates_get_dx(C, Conformation_get_first_particle(C, v), Conformation_get_second_particle(C, v))*InternalCoordinates_get_dz(C, Conformation_get_first_particle(C, u), Conformation_get_second_particle(C, u)) + InternalCoordinates_get_dx(C, Conformation_get_first_particle(C, u), Conformation_get_second_particle(C, u))*InternalCoordinates_get_dz(C, Conformation_get_first_particle(C, v), Conformation_get_second_particle(C, v))) +   
	  InternalCoordinates_get_dz(C, Conformation_get_first_particle(C, w), Conformation_get_second_particle(C, w))*(-InternalCoordinates_get_dx(C, Conformation_get_first_particle(C, u), Conformation_get_second_particle(C, u))*InternalCoordinates_get_dy(C, Conformation_get_first_particle(C, v), Conformation_get_second_particle(C, v)) + InternalCoordinates_get_dx(C, Conformation_get_first_particle(C, v), Conformation_get_second_particle(C, v))*InternalCoordinates_get_dy(C, Conformation_get_first_particle(C, u), Conformation_get_second_particle(C, u)));

	int sign = dummy > 0 ? 1 : -1;
	if(dummy == 0)
	  sign = 0;
	return -sign;
      }
      
      static double InternalCoordinates_get_torsion_angle(const Conformation_type* C, const Bond_type* u, const Bond_type* v, const Bond_type* w)
      {
	double angle = InternalCoordinates_get_angle_from_signed_squared_cosine(InternalCoordinates_get_signed_squared_cosine_of_torsion_angle(C, u, v, w));

	return InternalCoordinates_get_sign_of_torsion_angle(C, u, v, w) * angle;
      }



      
      /******************** Molecular_potential_energy.c */


      
      

      static int PotentialEnergy_pair_are_bonded(const Conformation_type* C, const Bond_type* u, const Bond_type* v)
      {
	return Conformation_are_equal(C, Conformation_get_second_particle(C, u),
				      Conformation_get_first_particle(C, v)) &&
	  !Conformation_are_equal(C, Conformation_get_first_particle(C, u),
				  Conformation_get_second_particle(C, v)) &&
	  Conformation_are_bonded(C, Conformation_get_first_particle(C, u),
				  Conformation_get_second_particle(C, u)) &&
	  Conformation_are_bonded(C, Conformation_get_first_particle(C, v),
				  Conformation_get_second_particle(C, v));
      }

      static int PotentialEnergy_triple_are_bonded(const Conformation_type* C, const Bond_type* u, const Bond_type* v, const Bond_type* w)
      {
	return !Conformation_are_equal(C, Conformation_get_first_particle(C, u),
				       Conformation_get_second_particle(C, w)) &&
	  PotentialEnergy_pair_are_bonded(C, u, v) && PotentialEnergy_pair_are_bonded(C, v, w);
      }

      static double PotentialEnergy_get_bond_length_potential_energy_contribution(const Conformation_type* C)
      {      
	double e = 0;
	Bonds_iterator it_end = Conformation_bonds_end(C);
	Bonds_iterator it;
	for(it = Conformation_bonds_begin(C);
	    !Conformation_bonds_are_equal(&it, &it_end); Conformation_bonds_increment(&it))
	  {
	    double d = InternalCoordinates_get_distance(C,
							Conformation_get_first_particle(C, Conformation_bonds_value(&it)),
							Conformation_get_second_particle(C, Conformation_bonds_value(&it))) -
	      ForceFieldsParameters_equilibrium_bond_length
	      [ ForceFieldsParameters_get_bond_length_index
		(Conformation_get_particle_name(C, Conformation_get_first_particle(C, Conformation_bonds_value(&it))),
		 Conformation_get_particle_name(C, Conformation_get_second_particle(C, Conformation_bonds_value(&it))))];
	    e += d*d;
	  }
	return e*ForceFieldsParameters_bond_length_force_constant;
      }

      static double PotentialEnergy_get_bond_angle_potential_energy_contribution(const Conformation_type* C)
      {    
	double e = 0;
	Bonds_iterator it_end = Conformation_bonds_end(C);
	Bonds_iterator it;
	for(it = Conformation_bonds_begin(C); !Conformation_bonds_are_equal(&it, &it_end); Conformation_bonds_increment(&it))
	  {
	    Bonds_from_particle_iterator jt_end = Conformation_bonds_from_particle_end(C, Conformation_get_second_particle(C, Conformation_bonds_value(&it)));
	    Bonds_from_particle_iterator jt;
	    for(jt = Conformation_bonds_from_particle_begin(C, Conformation_get_second_particle(C, Conformation_bonds_value(&it)));
		!Conformation_bonds_from_particle_are_equal(&jt, &jt_end); Conformation_bonds_from_particle_increment(&jt))
	      if(PotentialEnergy_pair_are_bonded(C, Conformation_bonds_value(&it), Conformation_bonds_from_particle_value(&jt)))
		{
		  double d = InternalCoordinates_get_bond_angle(C, Conformation_bonds_value(&it), Conformation_bonds_from_particle_value(&jt)) -
		    ForceFieldsParameters_equilibrium_bond_angle
		    [ForceFieldsParameters_get_bond_angle_index
		     (Conformation_get_particle_name(C, Conformation_get_first_particle(C, Conformation_bonds_value(&it))),
		      Conformation_get_particle_name(C, Conformation_get_second_particle(C, Conformation_bonds_value(&it))),
		      Conformation_get_particle_name(C, Conformation_get_second_particle(C, Conformation_bonds_from_particle_value(&jt))))];
		  e += d*d;
		}
	  }
	return e*ForceFieldsParameters_bond_angle_force_constant;
      }

      static double PotentialEnergy_get_torsion_angle_potential_energy_contribution(const Conformation_type* C)
      {
	double energy = 0;
	Bonds_iterator it_end = Conformation_bonds_end(C);
	Bonds_iterator it;
	for(it = Conformation_bonds_begin(C); !Conformation_bonds_are_equal(&it, &it_end); Conformation_bonds_increment(&it))
	  {
	    Bonds_from_particle_iterator jt_end = Conformation_bonds_from_particle_end(C, Conformation_get_second_particle(C, Conformation_bonds_value(&it)));
	    Bonds_from_particle_iterator jt;
	    for(jt = Conformation_bonds_from_particle_begin(C, Conformation_get_second_particle(C, Conformation_bonds_value(&it)));
		!Conformation_bonds_from_particle_are_equal(&jt, &jt_end); Conformation_bonds_from_particle_increment(&jt))
	      {
		Bonds_from_particle_iterator kt_end = Conformation_bonds_from_particle_end(C, Conformation_get_second_particle(C, Conformation_bonds_from_particle_value(&jt)));
		Bonds_from_particle_iterator kt;
		for(kt = Conformation_bonds_from_particle_begin(C, Conformation_get_second_particle(C, Conformation_bonds_from_particle_value(&jt)));
		    !Conformation_bonds_from_particle_are_equal(&kt, &kt_end); Conformation_bonds_from_particle_increment(&kt))
		  if(PotentialEnergy_triple_are_bonded(C, Conformation_bonds_value(&it), Conformation_bonds_from_particle_value(&jt), Conformation_bonds_from_particle_value(&kt)))
		    {
		      double a = ForceFieldsParameters_dihedral_coefficients[ForceFieldsParameters_get_dihedral_index(Conformation_get_secondary_structure(C, Conformation_get_first_particle(C, Conformation_bonds_value(&it))),0)];
		      double b = ForceFieldsParameters_dihedral_coefficients[ForceFieldsParameters_get_dihedral_index(Conformation_get_secondary_structure(C, Conformation_get_first_particle(C, Conformation_bonds_value(&it))),1)];
		      double c = ForceFieldsParameters_dihedral_coefficients[ForceFieldsParameters_get_dihedral_index(Conformation_get_secondary_structure(C, Conformation_get_first_particle(C, Conformation_bonds_value(&it))),2)];
		      double d = ForceFieldsParameters_dihedral_coefficients[ForceFieldsParameters_get_dihedral_index(Conformation_get_secondary_structure(C, Conformation_get_first_particle(C, Conformation_bonds_value(&it))),3)];
		      double cosine2 = InternalCoordinates_get_signed_squared_cosine_of_torsion_angle(C, Conformation_bonds_value(&it), Conformation_bonds_from_particle_value(&jt), Conformation_bonds_from_particle_value(&kt));
		      int sign_cosine = 0;
		      if(cosine2 > 0)
			sign_cosine = 1;
		      else if(cosine2 < 0)
			sign_cosine = -1;
		      double cosine  = sqrt(cosine2*sign_cosine)*sign_cosine;
		      double sine    = sqrt(1 - cosine2*sign_cosine)*sign_cosine;
		      energy += a*(1 + cosine) + b*(1 - cosine) + c*(1 + cosine*(4*cosine2*sign_cosine - 3) + d/sqrt(2.)*(cosine + sine));
		    }
	      }
	  }
	      
	return energy;
      }

      static double PotentialEnergy_get_bonded_potential_energy_contribution(const Conformation_type* C)
      {
	return
	  PotentialEnergy_get_bond_length_potential_energy_contribution(C)   +
	  PotentialEnergy_get_bond_angle_potential_energy_contribution(C)    +
	  PotentialEnergy_get_torsion_angle_potential_energy_contribution(C);
      }
    
      static double PotentialEnergy_get_electrostatic_potential_energy_contribution(const Conformation_type* C)
      {
	//Electrostatic is ignored here
	return 0;
      }

      static double PotentialEnergy_get_van_der_Waals_potential_energy_contribution(const Conformation_type* C)
      {
	double e = 0;
	Particles_iterator it_end = Conformation_particles_end(C);
	Particles_iterator it;
	Particles_iterator jt;
	for(it = Conformation_particles_begin(C); !Conformation_particles_are_equal(&it, &it_end); Conformation_particles_increment(&it))
	  for(jt = it; !Conformation_particles_are_equal(&jt, &it_end); Conformation_particles_increment(&jt))
	    if(!Conformation_particles_are_equal(&it, &jt) && !Conformation_are_bonded(C, Conformation_particles_value(&it), Conformation_particles_value(&jt)))
	      {
		double distance6 = InternalCoordinates_get_squared_distance(C, Conformation_particles_value(&it), Conformation_particles_value(&jt));
		distance6 *= distance6*distance6;
		e +=
		  (ForceFieldsParameters_Lennard_Jones_repulsive_constants
		   [ForceFieldsParameters_get_Lennard_Jones_index
		    (Conformation_get_particle_name(C, Conformation_particles_value(&it)),
		     Conformation_get_particle_name(C, Conformation_particles_value(&jt)))]/distance6 +
		   ForceFieldsParameters_Lennard_Jones_attractive_constants
		   [ForceFieldsParameters_get_Lennard_Jones_index
		    (Conformation_get_particle_name(C, Conformation_particles_value(&it)),
		     Conformation_get_particle_name(C, Conformation_particles_value(&jt)))])/distance6;
	      }
	return 4*e;
      }

      static double PotentialEnergy_get_non_bonded_potential_energy_contribution(const Conformation_type* C)
      {
	return 
	  PotentialEnergy_get_van_der_Waals_potential_energy_contribution(C)  +
	  PotentialEnergy_get_electrostatic_potential_energy_contribution(C);
      }
      
      static double PotentialEnergy_get_potential_energy(const Conformation_type* C)
      {
	return
	  PotentialEnergy_get_bonded_potential_energy_contribution(C)    +
	  PotentialEnergy_get_non_bonded_potential_energy_contribution(C);
      }
      /* const unsigned int Conformation_number_of_particle_types = 3; */
      /* const unsigned int Conformation_number_of_sse_types = 3; */
      /* const unsigned int Conformation_number_of_particles = 69; */
      /* const char Conformation_particle_name[69] = {'B', 'B', 'B', 'B', 'B', 'B', 'B' */
      /*     , 'B', 'B', 'N', 'N', 'N', 'L', 'B', 'L', 'B', 'L', 'B', 'L', 'B', 'N',  */
      /*     'N', 'N', 'B', 'B', 'B', 'B', 'B', 'B', 'B', 'B', 'B', 'N', 'N', 'N', 'L' */
      /*     , 'B', 'L', 'B', 'L', 'B', 'L', 'B', 'N', 'N', 'N', 'B', 'B', 'B', 'B',  */
      /*     'B', 'B', 'B', 'B', 'B', 'N', 'N', 'N', 'L', 'B', 'L', 'B', 'L', 'B', 'L' */
      /*     , 'B', 'L', 'B', 'L'}; */
      /* const char Conformation_secondary_structure[69] = {'E', 'E', 'E', 'E', 'E',  */
      /*     'E', 'E', 'T', 'T', 'T', 'T', 'E', 'E', 'E', 'E', 'E', 'E', 'E', 'T', 'T' */
      /*     , 'T', 'T', 'E', 'E', 'E', 'E', 'E', 'E', 'E', 'E', 'T', 'T', 'T', 'T',  */
      /*     'E', 'E', 'E', 'E', 'E', 'E', 'E', 'T', 'T', 'T', 'T', 'E', 'E', 'E', 'E' */
      /*     , 'E', 'E', 'E', 'E', 'T', 'T', 'T', 'T', 'E', 'E', 'E', 'E', 'E', 'E',  */
      /*     'E', 'E', 'E', 'E', 'E', 'E'}; */
      /* const double ForceFieldsParameters_equilibrium_bond_length[9] = {1, 1, 1, 1, 1 */
      /*     , 1, 1, 1, 1}; */
      /* const double ForceFieldsParameters_bond_length_force_constant = 231.2/2; */
      /* const double ForceFieldsParameters_equilibrium_bond_angle[27] = {1.8326,  */
      /*     1.8326, 1.8326, 1.8326, 1.8326, 1.8326, 1.8326, 1.8326, 1.8326, 1.8326,  */
      /*     1.8326, 1.8326, 1.8326, 1.8326, 1.8326, 1.8326, 1.8326, 1.8326, 1.8326,  */
      /*     1.8326, 1.8326, 1.8326, 1.8326, 1.8326, 1.8326, 1.8326, 1.8326}; */
      /* const double ForceFieldsParameters_bond_angle_force_constant = 20/2; */
      /* const double ForceFieldsParameters_dihedral_coefficients[12] = {1.2, 0, 1.2, 0 */
      /*     , 1.2, 0, 1.2, 0, 0, 0, 0.2, 0}; */
      /* const unsigned int ForceFieldsParameters_DIHEDRAL_DEGREE = 3; */
      /* const double ForceFieldsParameters_equilibrium_torsion_angle[81] = {1.8326,  */
      /*     1.8326, 1.8326, 1.8326, 1.8326, 1.8326, 1.8326, 1.8326, 1.8326, 1.8326,  */
      /*     1.8326, 1.8326, 1.8326, 1.8326, 1.8326, 1.8326, 1.8326, 1.8326, 1.8326,  */
      /*     1.8326, 1.8326, 1.8326, 1.8326, 1.8326, 1.8326, 1.8326, 1.8326, 1.8326,  */
      /*     1.8326, 1.8326, 1.8326, 1.8326, 1.8326, 1.8326, 1.8326, 1.8326, 1.8326,  */
      /*     1.8326, 1.8326, 1.8326, 1.8326, 1.8326, 1.8326, 1.8326, 1.8326, 1.8326,  */
      /*     1.8326, 1.8326, 1.8326, 1.8326, 1.8326, 1.8326, 1.8326, 1.8326, 1.8326,  */
      /*     1.8326, 1.8326, 1.8326, 1.8326, 1.8326, 1.8326, 1.8326, 1.8326, 1.8326,  */
      /*     1.8326, 1.8326, 1.8326, 1.8326, 1.8326, 1.8326, 1.8326, 1.8326, 1.8326,  */
      /*     1.8326, 1.8326, 1.8326, 1.8326, 1.8326, 1.8326, 1.8326, 1.8326}; */
      /* const double ForceFieldsParameters_torsion_angle_force_constant = 0; */
      /* const double ForceFieldsParameters_Lennard_Jones_attractive_constants[9] = {- */
      /*     1., 2./3., 0., 2./3., 2./3., 0., 0., 0., 0.}; */
      /* const double ForceFieldsParameters_Lennard_Jones_repulsive_constants[9] = {1. */
      /*     , 2./3., 1., 2./3., 2./3., 1., 1., 1., 1.}; */

      /*
	Differentiation of Conformation_get_x in forward (tangent) mode (with options no!SpareInits p8):
	variations   of useful results: Conformation_get_x
	with respect to varying inputs: *p.coordinates[0:3-1]
	Plus diff mem management of: p:in *p.coordinates:in
      */
      static double Conformation_get_x_d(const Conformation_type *C, const Particle_type *p
				  , Particle_type_d *pd, double *Conformation_get_x) {
	*Conformation_get_x = p->coordinates[0];
	return pd->coordinates[0];
      }

      /*
	Differentiation of Conformation_get_y in forward (tangent) mode (with options no!SpareInits p8):
	variations   of useful results: Conformation_get_y
	with respect to varying inputs: *p.coordinates[0:3-1]
	Plus diff mem management of: p:in *p.coordinates:in
      */
      static double Conformation_get_y_d(const Conformation_type *C, const Particle_type *p
				  , Particle_type_d *pd, double *Conformation_get_y) {
	*Conformation_get_y = p->coordinates[1];
	return pd->coordinates[1];
      }

      /*
	Differentiation of Conformation_get_z in forward (tangent) mode (with options no!SpareInits p8):
	variations   of useful results: Conformation_get_z
	with respect to varying inputs: *p.coordinates[0:3-1]
	Plus diff mem management of: p:in *p.coordinates:in
      */
      static double Conformation_get_z_d(const Conformation_type *C, const Particle_type *p
				  , Particle_type_d *pd, double *Conformation_get_z) {
	*Conformation_get_z = p->coordinates[2];
	return pd->coordinates[2];
      }

      /*
	Differentiation of Conformation_particles_begin in forward (tangent) mode (with options no!SpareInits p8):
	Plus diff mem management of: Conformation_particles_begin.x:in-out
	C:in
      */
      static Particles_iterator_d Conformation_particles_begin_d(const Conformation_type *C
							  , Conformation_type_d *Cd, Particles_iterator *
							  Conformation_particles_begin) {
	Particles_iterator it;
	Particles_iterator_d itd;
	itd.x = &Cd->particles[0];
	it.x = &C->particles[0];
	*Conformation_particles_begin = it;
	return itd;
      }

      /*
	Differentiation of Conformation_particles_end in forward (tangent) mode (with options no!SpareInits p8):
	Plus diff mem management of: C:in Conformation_particles_end.x:in-out
      */
      static Particles_iterator_d Conformation_particles_end_d(const Conformation_type *C, 
							Conformation_type_d *Cd, Particles_iterator *
							Conformation_particles_end) {
	Particles_iterator it;
	Particles_iterator_d itd;
	itd.x = &Cd->particles[69];
	it.x = &C->particles[69];
	*Conformation_particles_end = it;
	return itd;
      }

      /*
	Differentiation of Conformation_particles_increment in forward (tangent) mode (with options no!SpareInits p8):
	Plus diff mem management of: *it.x:in-out
      */
      static void Conformation_particles_increment_d(Particles_iterator *it, 
					      Particles_iterator_d *itd, Particles_iterator **
					      Conformation_particles_increment) {
	itd->x++;
	it->x++;
	*Conformation_particles_increment = it;
	return itd;
      }

      /*
	Differentiation of Conformation_particles_value in forward (tangent) mode (with options no!SpareInits p8):
	Plus diff mem management of: Conformation_particles_value:in-out
	it:in *it.x:in
      */
      static Particle_type_d * Conformation_particles_value_d(Particles_iterator *it, 
						       Particles_iterator_d *itd, Particle_type **
						       Conformation_particles_value) {
	*Conformation_particles_value = it->x;
	return itd->x;
      }

      /*
	Differentiation of Conformation_get_first_particle in forward (tangent) mode (with options no!SpareInits p8):
	Plus diff mem management of: Conformation_get_first_particle:in-out
	C:in
      */
      static Particle_type_d * Conformation_get_first_particle_d(const Conformation_type *C
							  , Conformation_type_d *Cd, const Bond_type *u, Particle_type **
							  Conformation_get_first_particle) {
	*Conformation_get_first_particle = &C->particles[u->first];
	return &Cd->particles[u->first];
      }

      /*
	Differentiation of Conformation_get_second_particle in forward (tangent) mode (with options no!SpareInits p8):
	Plus diff mem management of: C:in Conformation_get_second_particle:in-out
      */
      static Particle_type_d * Conformation_get_second_particle_d(const Conformation_type *
							   C, Conformation_type_d *Cd, const Bond_type *u, Particle_type **
							   Conformation_get_second_particle) {
	*Conformation_get_second_particle = &C->particles[u->second];
	return &Cd->particles[u->second];
      }

      /*
	Differentiation of InternalCoordinates_get_dx in forward (tangent) mode (with options no!SpareInits p8):
	variations   of useful results: InternalCoordinates_get_dx
	with respect to varying inputs: *p.coordinates[0:3-1] *q.coordinates[0:3-1]
	Plus diff mem management of: p:in *p.coordinates:in q:in *q.coordinates:in
      */
      static double InternalCoordinates_get_dx_d(const Conformation_type *C, const 
					  Particle_type *p, Particle_type_d *pd, const Particle_type *q, 
					  Particle_type_d *qd, double *InternalCoordinates_get_dx) {
	double result1;
	double result1d;
	double result2;
	double result2d;
	result1d = Conformation_get_x_d(C, q, qd, &result1);
	result2d = Conformation_get_x_d(C, p, pd, &result2);
	*InternalCoordinates_get_dx = result1 - result2;
	return result1d - result2d;
      }

      /*
	Differentiation of InternalCoordinates_get_dy in forward (tangent) mode (with options no!SpareInits p8):
	variations   of useful results: InternalCoordinates_get_dy
	with respect to varying inputs: *p.coordinates[0:3-1] *q.coordinates[0:3-1]
	Plus diff mem management of: p:in *p.coordinates:in q:in *q.coordinates:in
      */
      static double InternalCoordinates_get_dy_d(const Conformation_type *C, const 
					  Particle_type *p, Particle_type_d *pd, const Particle_type *q, 
					  Particle_type_d *qd, double *InternalCoordinates_get_dy) {
	double result1;
	double result1d;
	double result2;
	double result2d;
	result1d = Conformation_get_y_d(C, q, qd, &result1);
	result2d = Conformation_get_y_d(C, p, pd, &result2);
	*InternalCoordinates_get_dy = result1 - result2;
	return result1d - result2d;
      }

      /*
	Differentiation of InternalCoordinates_get_dz in forward (tangent) mode (with options no!SpareInits p8):
	variations   of useful results: InternalCoordinates_get_dz
	with respect to varying inputs: *p.coordinates[0:3-1] *q.coordinates[0:3-1]
	Plus diff mem management of: p:in *p.coordinates:in q:in *q.coordinates:in
      */
      static double InternalCoordinates_get_dz_d(const Conformation_type *C, const 
					  Particle_type *p, Particle_type_d *pd, const Particle_type *q, 
					  Particle_type_d *qd, double *InternalCoordinates_get_dz) {
	double result1;
	double result1d;
	double result2;
	double result2d;
	result1d = Conformation_get_z_d(C, q, qd, &result1);
	result2d = Conformation_get_z_d(C, p, pd, &result2);
	*InternalCoordinates_get_dz = result1 - result2;
	return result1d - result2d;
      }

      /*
	Differentiation of InternalCoordinates_get_squared_distance in forward (tangent) mode (with options no!SpareInits p8):
	variations   of useful results: InternalCoordinates_get_squared_distance
	with respect to varying inputs: *p.coordinates[0:3-1] *q.coordinates[0:3-1]
	Plus diff mem management of: p:in *p.coordinates:in q:in *q.coordinates:in
      */
      static double InternalCoordinates_get_squared_distance_d(const Conformation_type *C, 
							const Particle_type *p, Particle_type_d *pd, const Particle_type *q, 
							Particle_type_d *qd, double *InternalCoordinates_get_squared_distance)
      {
	double dx;
	double dxd;
	dxd = InternalCoordinates_get_dx_d(C, p, pd, q, qd, &dx);
	double dy;
	double dyd;
	dyd = InternalCoordinates_get_dy_d(C, p, pd, q, qd, &dy);
	double dz;
	double dzd;
	dzd = InternalCoordinates_get_dz_d(C, p, pd, q, qd, &dz);
	*InternalCoordinates_get_squared_distance = dx*dx + dy*dy + dz*dz;
	return dxd*dx + dx*dxd + dyd*dy + dy*dyd + dzd*dz + dz*dzd;
      }

      /*
	Differentiation of InternalCoordinates_get_distance in forward (tangent) mode (with options no!SpareInits p8):
	variations   of useful results: InternalCoordinates_get_distance
	with respect to varying inputs: *p.coordinates[0:3-1] *q.coordinates[0:3-1]
	Plus diff mem management of: p:in *p.coordinates:in q:in *q.coordinates:in
      */
      static double InternalCoordinates_get_distance_d(const Conformation_type *C, const 
						Particle_type *p, Particle_type_d *pd, const Particle_type *q, 
						Particle_type_d *qd, double *InternalCoordinates_get_distance) {
	double result1;
	double result1d;
	double result2;
	double result2d;
	result1d = InternalCoordinates_get_squared_distance_d(C, p, pd, q, qd, &
							      result1);
	result2d = (result1 == 0.0 ? 0.0 : result1d/(2.0*sqrt(result1)));
	result2 = sqrt(result1);
	*InternalCoordinates_get_distance = result2;
	return result2d;
      }

      /*
	Differentiation of InternalCoordinates_get_dot_product in forward (tangent) mode (with options no!SpareInits p8):
	variations   of useful results: InternalCoordinates_get_dot_product
	with respect to varying inputs: *C.particles[0:69-1].coordinates[0:3-1]
	Plus diff mem management of: *C.particles[0:69-1].coordinates:in
      */
      static double InternalCoordinates_get_dot_product_d(const Conformation_type *C, 
						   Conformation_type_d *Cd, const Bond_type *u, const Bond_type *v, 
						   double *InternalCoordinates_get_dot_product) {
	double dxi;
	double dxid;
	Particle_type *result1;
	Particle_type_d *result1d;
	Particle_type *result2;
	Particle_type_d *result2d;
	result1d = Conformation_get_first_particle_d(C, Cd, u, &result1);
	result2d = Conformation_get_second_particle_d(C, Cd, u, &result2);
	dxid = InternalCoordinates_get_dx_d(C, result1, result1d, result2, 
					    result2d, &dxi);
	double dyi;
	double dyid;
	result1d = Conformation_get_first_particle_d(C, Cd, u, &result1);
	result2d = Conformation_get_second_particle_d(C, Cd, u, &result2);
	dyid = InternalCoordinates_get_dy_d(C, result1, result1d, result2, 
					    result2d, &dyi);
	double dzi;
	double dzid;
	result1d = Conformation_get_first_particle_d(C, Cd, u, &result1);
	result2d = Conformation_get_second_particle_d(C, Cd, u, &result2);
	dzid = InternalCoordinates_get_dz_d(C, result1, result1d, result2, 
					    result2d, &dzi);
	double dxj;
	double dxjd;
	result1d = Conformation_get_first_particle_d(C, Cd, v, &result1);
	result2d = Conformation_get_second_particle_d(C, Cd, v, &result2);
	dxjd = InternalCoordinates_get_dx_d(C, result1, result1d, result2, 
					    result2d, &dxj);
	double dyj;
	double dyjd;
	result1d = Conformation_get_first_particle_d(C, Cd, v, &result1);
	result2d = Conformation_get_second_particle_d(C, Cd, v, &result2);
	dyjd = InternalCoordinates_get_dy_d(C, result1, result1d, result2, 
					    result2d, &dyj);
	double dzj;
	double dzjd;
	result1d = Conformation_get_first_particle_d(C, Cd, v, &result1);
	result2d = Conformation_get_second_particle_d(C, Cd, v, &result2);
	dzjd = InternalCoordinates_get_dz_d(C, result1, result1d, result2, 
					    result2d, &dzj);
	*InternalCoordinates_get_dot_product = dxi*dxj + dyi*dyj + dzi*dzj;
	return dxid*dxj + dxi*dxjd + dyid*dyj + dyi*dyjd + dzid*dzj + dzi*dzjd;
      }

      /*
	Differentiation of InternalCoordinates_get_x_cross_product in forward (tangent) mode (with options no!SpareInits p8):
	variations   of useful results: InternalCoordinates_get_x_cross_product
	with respect to varying inputs: *C.particles[0:69-1].coordinates[0:3-1]
	Plus diff mem management of: *C.particles[0:69-1].coordinates:in
      */
      static double InternalCoordinates_get_x_cross_product_d(const Conformation_type *C, 
						       Conformation_type_d *Cd, const Bond_type *u, const Bond_type *v, 
						       double *InternalCoordinates_get_x_cross_product) {
	double dyi;
	double dyid;
	Particle_type *result1;
	Particle_type_d *result1d;
	Particle_type *result2;
	Particle_type_d *result2d;
	result1d = Conformation_get_first_particle_d(C, Cd, u, &result1);
	result2d = Conformation_get_second_particle_d(C, Cd, u, &result2);
	dyid = InternalCoordinates_get_dy_d(C, result1, result1d, result2, 
					    result2d, &dyi);
	double dzi;
	double dzid;
	result1d = Conformation_get_first_particle_d(C, Cd, u, &result1);
	result2d = Conformation_get_second_particle_d(C, Cd, u, &result2);
	dzid = InternalCoordinates_get_dz_d(C, result1, result1d, result2, 
					    result2d, &dzi);
	double dyj;
	double dyjd;
	result1d = Conformation_get_first_particle_d(C, Cd, v, &result1);
	result2d = Conformation_get_second_particle_d(C, Cd, v, &result2);
	dyjd = InternalCoordinates_get_dy_d(C, result1, result1d, result2, 
					    result2d, &dyj);
	double dzj;
	double dzjd;
	result1d = Conformation_get_first_particle_d(C, Cd, v, &result1);
	result2d = Conformation_get_second_particle_d(C, Cd, v, &result2);
	dzjd = InternalCoordinates_get_dz_d(C, result1, result1d, result2, 
					    result2d, &dzj);
	*InternalCoordinates_get_x_cross_product = dyi*dzj - dyj*dzi;
	return dyid*dzj + dyi*dzjd - dyjd*dzi - dyj*dzid;
      }

      /*
	Differentiation of InternalCoordinates_get_y_cross_product in forward (tangent) mode (with options no!SpareInits p8):
	variations   of useful results: InternalCoordinates_get_y_cross_product
	with respect to varying inputs: *C.particles[0:69-1].coordinates[0:3-1]
	Plus diff mem management of: *C.particles[0:69-1].coordinates:in
      */
      static double InternalCoordinates_get_y_cross_product_d(const Conformation_type *C, 
						       Conformation_type_d *Cd, const Bond_type *u, const Bond_type *v, 
						       double *InternalCoordinates_get_y_cross_product) {
	double dxi;
	double dxid;
	Particle_type *result1;
	Particle_type_d *result1d;
	Particle_type *result2;
	Particle_type_d *result2d;
	result1d = Conformation_get_first_particle_d(C, Cd, u, &result1);
	result2d = Conformation_get_second_particle_d(C, Cd, u, &result2);
	dxid = InternalCoordinates_get_dx_d(C, result1, result1d, result2, 
					    result2d, &dxi);
	double dzi;
	double dzid;
	result1d = Conformation_get_first_particle_d(C, Cd, u, &result1);
	result2d = Conformation_get_second_particle_d(C, Cd, u, &result2);
	dzid = InternalCoordinates_get_dz_d(C, result1, result1d, result2, 
					    result2d, &dzi);
	double dxj;
	double dxjd;
	result1d = Conformation_get_first_particle_d(C, Cd, v, &result1);
	result2d = Conformation_get_second_particle_d(C, Cd, v, &result2);
	dxjd = InternalCoordinates_get_dx_d(C, result1, result1d, result2, 
					    result2d, &dxj);
	double dzj;
	double dzjd;
	result1d = Conformation_get_first_particle_d(C, Cd, v, &result1);
	result2d = Conformation_get_second_particle_d(C, Cd, v, &result2);
	dzjd = InternalCoordinates_get_dz_d(C, result1, result1d, result2, 
					    result2d, &dzj);
	*InternalCoordinates_get_y_cross_product = dxj*dzi - dxi*dzj;
	return dxjd*dzi + dxj*dzid - dxid*dzj - dxi*dzjd;
      }

      /*
	Differentiation of InternalCoordinates_get_z_cross_product in forward (tangent) mode (with options no!SpareInits p8):
	variations   of useful results: InternalCoordinates_get_z_cross_product
	with respect to varying inputs: *C.particles[0:69-1].coordinates[0:3-1]
	Plus diff mem management of: *C.particles[0:69-1].coordinates:in
      */
      static double InternalCoordinates_get_z_cross_product_d(const Conformation_type *C, 
						       Conformation_type_d *Cd, const Bond_type *u, const Bond_type *v, 
						       double *InternalCoordinates_get_z_cross_product) {
	double dxi;
	double dxid;
	Particle_type *result1;
	Particle_type_d *result1d;
	Particle_type *result2;
	Particle_type_d *result2d;
	result1d = Conformation_get_first_particle_d(C, Cd, u, &result1);
	result2d = Conformation_get_second_particle_d(C, Cd, u, &result2);
	dxid = InternalCoordinates_get_dx_d(C, result1, result1d, result2, 
					    result2d, &dxi);
	double dyi;
	double dyid;
	result1d = Conformation_get_first_particle_d(C, Cd, u, &result1);
	result2d = Conformation_get_second_particle_d(C, Cd, u, &result2);
	dyid = InternalCoordinates_get_dy_d(C, result1, result1d, result2, 
					    result2d, &dyi);
	double dxj;
	double dxjd;
	result1d = Conformation_get_first_particle_d(C, Cd, v, &result1);
	result2d = Conformation_get_second_particle_d(C, Cd, v, &result2);
	dxjd = InternalCoordinates_get_dx_d(C, result1, result1d, result2, 
					    result2d, &dxj);
	double dyj;
	double dyjd;
	result1d = Conformation_get_first_particle_d(C, Cd, v, &result1);
	result2d = Conformation_get_second_particle_d(C, Cd, v, &result2);
	dyjd = InternalCoordinates_get_dy_d(C, result1, result1d, result2, 
					    result2d, &dyj);
	*InternalCoordinates_get_z_cross_product = dxi*dyj - dxj*dyi;
	return dxid*dyj + dxi*dyjd - dxjd*dyi - dxj*dyid;
      }

      /*
	Differentiation of InternalCoordinates_get_angle_from_signed_squared_cosine in forward (tangent) mode (with options no!SpareInits p8):
	variations   of useful results: InternalCoordinates_get_angle_from_signed_squared_cosine
	with respect to varying inputs: squared_cosine
      */
      static double InternalCoordinates_get_angle_from_signed_squared_cosine_d(double 
									squared_cosine, double squared_cosined, double *
									InternalCoordinates_get_angle_from_signed_squared_cosine) {
	int sign = (squared_cosine > 0 ? 1 : -1);
	double result1;
	double result1d;
	if (squared_cosine == 0)
	  sign = 0;
	double double_angle_cosine = 2*sign*squared_cosine - 1;
	double double_angle_cosined = 2*sign*squared_cosined;
	double angle;
	double angled;
	result1d = (double_angle_cosine == 1.0 || double_angle_cosine == -1.0 ? 
		    0.0 : -(double_angle_cosined/sqrt(1.0-double_angle_cosine*
						      double_angle_cosine)));
	result1 = acos(double_angle_cosine);
	angled = result1d/2;
	angle = result1/2;
	if (sign < 0) {
	  angled = -angled;
	  angle = 3.14159265358979323846 - angle;
	}
	*InternalCoordinates_get_angle_from_signed_squared_cosine = angle;
	return angled;
      }

      /*
	Differentiation of InternalCoordinates_get_signed_squared_cosine_of_bond_angle in forward (tangent) mode (with options no!SpareInits p8):
	variations   of useful results: InternalCoordinates_get_signed_squared_cosine_of_bond_angle
	with respect to varying inputs: *C.particles[0:69-1].coordinates[0:3-1]
	Plus diff mem management of: *C.particles[0:69-1].coordinates:in
      */
      static double InternalCoordinates_get_signed_squared_cosine_of_bond_angle_d(const 
									   Conformation_type *C, Conformation_type_d *Cd, const Bond_type *u, 
									   const Bond_type *v, double *
									   InternalCoordinates_get_signed_squared_cosine_of_bond_angle) {
	/*  ((InternalCoordinates_pair_are_bonded(C, u, v)) ? (void) (0) : __assert_fail ("InternalCoordinates_pair_are_bonded(C, u, v)", "tmp0.c", 500, __PRETTY_FUNCTION__));
	 */
	double dot_product_uu;
	double dot_product_uud;
	dot_product_uud = InternalCoordinates_get_dot_product_d(C, Cd, u, u, &
								dot_product_uu);
	double dot_product_vv;
	double dot_product_vvd;
	dot_product_vvd = InternalCoordinates_get_dot_product_d(C, Cd, v, v, &
								dot_product_vv);
	double dot_product_uv;
	double dot_product_uvd;
	dot_product_uvd = InternalCoordinates_get_dot_product_d(C, Cd, u, v, &
								dot_product_uv);
	*InternalCoordinates_get_signed_squared_cosine_of_bond_angle = -
	  dot_product_uv*dot_product_uv/(dot_product_uu*dot_product_vv);
	return ((-(dot_product_uvd*dot_product_uv)-dot_product_uv*dot_product_uvd)
		*dot_product_uu*dot_product_vv+dot_product_uv*dot_product_uv*(
									      dot_product_uud*dot_product_vv+dot_product_uu*dot_product_vvd))/(
																	       dot_product_uu*dot_product_vv*(dot_product_uu*dot_product_vv));
      }

      /*
	Differentiation of InternalCoordinates_get_bond_angle in forward (tangent) mode (with options no!SpareInits p8):
	variations   of useful results: InternalCoordinates_get_bond_angle
	with respect to varying inputs: *C.particles[0:69-1].coordinates[0:3-1]
	Plus diff mem management of: *C.particles[0:69-1].coordinates:in
      */
      static double InternalCoordinates_get_bond_angle_d(const Conformation_type *C, 
						  Conformation_type_d *Cd, const Bond_type *u, const Bond_type *v, 
						  double *InternalCoordinates_get_bond_angle) {
	double result1;
	double result1d;
	double result2;
	double result2d;
	result1d = InternalCoordinates_get_signed_squared_cosine_of_bond_angle_d(C
										 , 
										 Cd
										 , 
										 u
										 , 
										 v
										 , 
										 &
										 result1
										 );
	result2d = InternalCoordinates_get_angle_from_signed_squared_cosine_d(
									      result1
									      , 
									      result1d
									      , &
									      result2
									      );
	*InternalCoordinates_get_bond_angle = result2;
	return result2d;
      }

      /*
	Differentiation of InternalCoordinates_get_signed_squared_cosine_of_torsion_angle in forward (tangent) mode (with options no!SpareInits p8):
	variations   of useful results: InternalCoordinates_get_signed_squared_cosine_of_torsion_angle
	with respect to varying inputs: *C.particles[0:69-1].coordinates[0:3-1]
	Plus diff mem management of: *C.particles[0:69-1].coordinates:in
      */
      static double InternalCoordinates_get_signed_squared_cosine_of_torsion_angle_d(const 
									      Conformation_type *C, Conformation_type_d *Cd, const Bond_type *u, 
									      const Bond_type *v, const Bond_type *w, double *
									      InternalCoordinates_get_signed_squared_cosine_of_torsion_angle) {
	double x_normal_uv;
	double x_normal_uvd;
	x_normal_uvd = InternalCoordinates_get_x_cross_product_d(C, Cd, u, v, &
								 x_normal_uv);
	double y_normal_uv;
	double y_normal_uvd;
	y_normal_uvd = InternalCoordinates_get_y_cross_product_d(C, Cd, u, v, &
								 y_normal_uv);
	double z_normal_uv;
	double z_normal_uvd;
	z_normal_uvd = InternalCoordinates_get_z_cross_product_d(C, Cd, u, v, &
								 z_normal_uv);
	double x_normal_vw;
	double x_normal_vwd;
	x_normal_vwd = InternalCoordinates_get_x_cross_product_d(C, Cd, v, w, &
								 x_normal_vw);
	double y_normal_vw;
	double y_normal_vwd;
	y_normal_vwd = InternalCoordinates_get_y_cross_product_d(C, Cd, v, w, &
								 y_normal_vw);
	double z_normal_vw;
	double z_normal_vwd;
	z_normal_vwd = InternalCoordinates_get_z_cross_product_d(C, Cd, v, w, &
								 z_normal_vw);
	double dot_product_uv_vw = x_normal_uv*x_normal_vw + y_normal_uv*
	  y_normal_vw + z_normal_uv*z_normal_vw;
	double dot_product_uv_vwd = x_normal_uvd*x_normal_vw + x_normal_uv*
	  x_normal_vwd + y_normal_uvd*y_normal_vw + y_normal_uv*y_normal_vwd + 
	  z_normal_uvd*z_normal_vw + z_normal_uv*z_normal_vwd;
	double dot_product_uv_uv = x_normal_uv*x_normal_uv + y_normal_uv*
	  y_normal_uv + z_normal_uv*z_normal_uv;
	double dot_product_uv_uvd = x_normal_uvd*x_normal_uv + x_normal_uv*
	  x_normal_uvd + y_normal_uvd*y_normal_uv + y_normal_uv*y_normal_uvd + 
	  z_normal_uvd*z_normal_uv + z_normal_uv*z_normal_uvd;
	double dot_product_vw_vw = x_normal_vw*x_normal_vw + y_normal_vw*
	  y_normal_vw + z_normal_vw*z_normal_vw;
	double dot_product_vw_vwd = x_normal_vwd*x_normal_vw + x_normal_vw*
	  x_normal_vwd + y_normal_vwd*y_normal_vw + y_normal_vw*y_normal_vwd + 
	  z_normal_vwd*z_normal_vw + z_normal_vw*z_normal_vwd;
	int sign = (dot_product_uv_vw > 0 ? 1 : -1);
	if (dot_product_uv_vw == 0)
	  sign = 0;
	*InternalCoordinates_get_signed_squared_cosine_of_torsion_angle = sign*
	  dot_product_uv_vw*dot_product_uv_vw/(dot_product_uv_uv*
					       dot_product_vw_vw);
	return (sign*(dot_product_uv_vwd*dot_product_uv_vw+dot_product_uv_vw*
		      dot_product_uv_vwd)*dot_product_uv_uv*dot_product_vw_vw-sign*(
										    dot_product_uv_vw*dot_product_uv_vw)*(dot_product_uv_uvd*dot_product_vw_vw
															  +dot_product_uv_uv*dot_product_vw_vwd))/(dot_product_uv_uv*
																				   dot_product_vw_vw*(dot_product_uv_uv*dot_product_vw_vw));
      }

      /*
	Differentiation of PotentialEnergy_get_bond_length_potential_energy_contribution in forward (tangent) mode (with options no!SpareInits p8):
	variations   of useful results: PotentialEnergy_get_bond_length_potential_energy_contribution
	with respect to varying inputs: *C.particles[0:69-1].coordinates[0:3-1]
	Plus diff mem management of: *C.particles[0:69-1].coordinates:in
      */
      static double PotentialEnergy_get_bond_length_potential_energy_contribution_d(const 
									     Conformation_type *C, Conformation_type_d *Cd, double *
									     PotentialEnergy_get_bond_length_potential_energy_contribution) {
	double e = 0;
	double ed = 0.0;
	Bonds_iterator it_end;
	it_end = Conformation_bonds_end(C);
	Bonds_iterator it;
	for (it = Conformation_bonds_begin(C); !Conformation_bonds_are_equal(&it, 
									     &it_end); Conformation_bonds_increment(&it)) {
	  double d;
	  double dd;
	  Bond_type *result1;
	  Particle_type *result2;
	  Particle_type_d *result2d;
	  Bond_type *result3;
	  Particle_type *result4;
	  Particle_type_d *result4d;
	  double result5;
	  double result5d;
	  Bond_type *result6;
	  Particle_type *result7;
	  char result8;
	  Bond_type *result9;
	  Particle_type *result10;
	  char result11;
	  result1 = Conformation_bonds_value(&it);
	  result2d = Conformation_get_first_particle_d(C, Cd, result1, &result2)
	    ;
	  result3 = Conformation_bonds_value(&it);
	  result4d = Conformation_get_second_particle_d(C, Cd, result3, &result4
							);
	  result5d = InternalCoordinates_get_distance_d(C, result2, result2d, 
							result4, result4d, &
							result5);
	  /* printf("get_distance_d.  result5:%16.10f result5d:%16.10f\n",result5,result5d) ; */
	  result6 = Conformation_bonds_value(&it);
	  result7 = Conformation_get_first_particle(C, result6);
	  result8 = Conformation_get_particle_name(C, result7);
	  result9 = Conformation_bonds_value(&it);
	  result10 = Conformation_get_second_particle(C, result9);
	  result11 = Conformation_get_particle_name(C, result10);
	  dd = result5d;
	  d = result5 - ForceFieldsParameters_equilibrium_bond_length[
								      ForceFieldsParameters_get_bond_length_index(result8, result11)];
	  ed = ed + dd*d + d*dd;
	  e += d*d;
	}
	*PotentialEnergy_get_bond_length_potential_energy_contribution = e*
	  ForceFieldsParameters_bond_length_force_constant;
	return ForceFieldsParameters_bond_length_force_constant*ed;
      }

      /*
	Differentiation of PotentialEnergy_get_bond_angle_potential_energy_contribution in forward (tangent) mode (with options no!SpareInits p8):
	variations   of useful results: PotentialEnergy_get_bond_angle_potential_energy_contribution
	with respect to varying inputs: *C.particles[0:69-1].coordinates[0:3-1]
	Plus diff mem management of: *C.particles[0:69-1].coordinates:in
      */
      static double PotentialEnergy_get_bond_angle_potential_energy_contribution_d(const 
									    Conformation_type *C, Conformation_type_d *Cd, double *
									    PotentialEnergy_get_bond_angle_potential_energy_contribution) {
	double e = 0;
	double ed = 0.0;
	Bonds_iterator it_end;
	it_end = Conformation_bonds_end(C);
	Bonds_iterator it;
	for (it = Conformation_bonds_begin(C); !Conformation_bonds_are_equal(&it, 
									     &it_end); Conformation_bonds_increment(&it)) {
	  Bonds_from_particle_iterator jt_end;
	  Bond_type *result1;
	  Particle_type *result2;
	  Bond_type *result20;
	  result1 = Conformation_bonds_value(&it);
	  result2 = Conformation_get_second_particle(C, result1);
	  jt_end = Conformation_bonds_from_particle_end(C, result2);
	  Bonds_from_particle_iterator jt;
	  for (jt = Conformation_bonds_from_particle_begin(C, 
							   Conformation_get_second_particle
							   (C, 
							    Conformation_bonds_value
							    (&it))); !
		 Conformation_bonds_from_particle_are_equal(&jt, &jt_end); 
	       Conformation_bonds_from_particle_increment(&jt)) {
	    result1 = Conformation_bonds_value(&it);
	    result20 = Conformation_bonds_from_particle_value(&jt);
	    if (PotentialEnergy_pair_are_bonded(C, result1, result20)) {
	      double d;
	      double dd;
	      Bond_type *result1;
	      Bond_type *result2;
	      double result3;
	      double result3d;
	      Bond_type *result4;
	      Particle_type *result5;
	      char result6;
	      Bond_type *result7;
	      Particle_type *result8;
	      char result9;
	      Bond_type *result10;
	      Particle_type *result11;
	      char result12;
	      result1 = Conformation_bonds_value(&it);
	      result2 = Conformation_bonds_from_particle_value(&jt);
	      result3d = InternalCoordinates_get_bond_angle_d(C, Cd, result1
							      , result2, &
							      result3);
	      result4 = Conformation_bonds_value(&it);
	      result5 = Conformation_get_first_particle(C, result4);
	      result6 = Conformation_get_particle_name(C, result5);
	      result7 = Conformation_bonds_value(&it);
	      result8 = Conformation_get_second_particle(C, result7);
	      result9 = Conformation_get_particle_name(C, result8);
	      result10 = Conformation_bonds_from_particle_value(&jt);
	      result11 = Conformation_get_second_particle(C, result10);
	      result12 = Conformation_get_particle_name(C, result11);
	      dd = result3d;
	      d = result3 - ForceFieldsParameters_equilibrium_bond_angle[
									 ForceFieldsParameters_get_bond_angle_index(result6, 
														    result9, result12)];
	      ed = ed + dd*d + d*dd;
	      e += d*d;
	    }
	  }
	}
	*PotentialEnergy_get_bond_angle_potential_energy_contribution = e*
	  ForceFieldsParameters_bond_angle_force_constant;
	return ForceFieldsParameters_bond_angle_force_constant*ed;
      }

      /*
	Differentiation of PotentialEnergy_get_torsion_angle_potential_energy_contribution in forward (tangent) mode (with options no!SpareInits p8):
	variations   of useful results: PotentialEnergy_get_torsion_angle_potential_energy_contribution
	with respect to varying inputs: *C.particles[0:69-1].coordinates[0:3-1]
	Plus diff mem management of: *C.particles[0:69-1].coordinates:in
      */
      static double PotentialEnergy_get_torsion_angle_potential_energy_contribution_d(const
									       Conformation_type *C, Conformation_type_d *Cd, double *
									       PotentialEnergy_get_torsion_angle_potential_energy_contribution) {
	double energy = 0;
	double energyd = 0.0;
	Bonds_iterator it_end;
	it_end = Conformation_bonds_end(C);
	Bonds_iterator it;
	for (it = Conformation_bonds_begin(C); !Conformation_bonds_are_equal(&it, 
									     &it_end); Conformation_bonds_increment(&it)) {
	  Bonds_from_particle_iterator jt_end;
	  Bond_type *result1;
	  Particle_type *result2;
	  result1 = Conformation_bonds_value(&it);
	  result2 = Conformation_get_second_particle(C, result1);
	  jt_end = Conformation_bonds_from_particle_end(C, result2);
	  Bonds_from_particle_iterator jt;
	  for (jt = Conformation_bonds_from_particle_begin(C, 
							   Conformation_get_second_particle
							   (C, 
							    Conformation_bonds_value
							    (&it))); !
		 Conformation_bonds_from_particle_are_equal(&jt, &jt_end); 
	       Conformation_bonds_from_particle_increment(&jt)) {
	    Bonds_from_particle_iterator kt_end;
	    Bond_type *result1;
	    Particle_type *result2;
	    Bond_type *result20;
	    Bond_type *result3;
	    result1 = Conformation_bonds_from_particle_value(&jt);
	    result2 = Conformation_get_second_particle(C, result1);
	    kt_end = Conformation_bonds_from_particle_end(C, result2);
	    Bonds_from_particle_iterator kt;
	    for (kt = Conformation_bonds_from_particle_begin(C, 
							     Conformation_get_second_particle
							     (C, 
							      Conformation_bonds_from_particle_value
							      (&jt))); !
		   Conformation_bonds_from_particle_are_equal(&kt, &kt_end); 
		 Conformation_bonds_from_particle_increment(&kt)) {
	      result1 = Conformation_bonds_value(&it);
	      result20 = Conformation_bonds_from_particle_value(&jt);
	      result3 = Conformation_bonds_from_particle_value(&kt);
	      if (PotentialEnergy_triple_are_bonded(C, result1, result20, 
						    result3)) {
		double a;
		Bond_type *result1;
		Particle_type *result2;
		Particle_type_d *result2d;
		char result3;
		Bond_type *result20;
		Bond_type *result30;
		result1 = Conformation_bonds_value(&it);
		result2 = Conformation_get_first_particle(C, result1);
		result3 = Conformation_get_secondary_structure(C, result2)
		  ;
		a = ForceFieldsParameters_dihedral_coefficients[
								ForceFieldsParameters_get_dihedral_index(result3, 0)];
		double b;
		result1 = Conformation_bonds_value(&it);
		result2 = Conformation_get_first_particle(C, result1);
		result3 = Conformation_get_secondary_structure(C, result2)
		  ;
		b = ForceFieldsParameters_dihedral_coefficients[
								ForceFieldsParameters_get_dihedral_index(result3, 1)];
		double c;
		result1 = Conformation_bonds_value(&it);
		result2 = Conformation_get_first_particle(C, result1);
		result3 = Conformation_get_secondary_structure(C, result2)
		  ;
		c = ForceFieldsParameters_dihedral_coefficients[
								ForceFieldsParameters_get_dihedral_index(result3, 2)];
		double d;
		result1 = Conformation_bonds_value(&it);
		result2 = Conformation_get_first_particle(C, result1);
		result3 = Conformation_get_secondary_structure(C, result2)
		  ;
		d = ForceFieldsParameters_dihedral_coefficients[
								ForceFieldsParameters_get_dihedral_index(result3, 3)];
		double cosine2;
		double cosine2d;
		result1 = Conformation_bonds_value(&it);
		result20 = Conformation_bonds_from_particle_value(&jt);
		result30 = Conformation_bonds_from_particle_value(&kt);
		cosine2d = 
		  InternalCoordinates_get_signed_squared_cosine_of_torsion_angle_d
		  (
		   C
		   , 
		   Cd
		   , 
		   result1
		   , 
		   result20
		   , 
		   result30
		   , 
		   &
		   cosine2
		   )
		  ;
		int sign_cosine = 0;
		double arg1;
		double arg1d;
		double result10;
		double result10d;
		if (cosine2 > 0)
		  sign_cosine = 1;
		else if (cosine2 < 0)
		  sign_cosine = -1;
		double cosine;
		double cosined;
		arg1d = sign_cosine*cosine2d;
		arg1 = cosine2*sign_cosine;
		result10d = (arg1 == 0.0 ? 0.0 : arg1d/(2.0*sqrt(arg1)));
		result10 = sqrt(arg1);
		cosined = sign_cosine*result10d;
		cosine = result10*sign_cosine;
		double sine;
		double sined;
		arg1d = -(sign_cosine*cosine2d);
		arg1 = 1 - cosine2*sign_cosine;
		result10d = (arg1 == 0.0 ? 0.0 : arg1d/(2.0*sqrt(arg1)));
		result10 = sqrt(arg1);
		sined = sign_cosine*result10d;
		sine = result10*sign_cosine;
		result10d = 0.0;
		result10 = sqrt(2.);
		energyd = energyd + a*cosined - b*cosined + c*(cosined*(4*
									cosine2*sign_cosine-3)+cosine*4*sign_cosine*cosine2d+d
							       *(cosined+sined)/result10);
		energy += a*(1+cosine) + b*(1-cosine) + c*(1+cosine*(4*
								     cosine2*sign_cosine-3)+d/sqrt(2.)*(cosine+sine));
	      }
	    }
	  }
	}
	*PotentialEnergy_get_torsion_angle_potential_energy_contribution = energy;
	return energyd;
      }

      /*
	Differentiation of PotentialEnergy_get_bonded_potential_energy_contribution in forward (tangent) mode (with options no!SpareInits p8):
	variations   of useful results: PotentialEnergy_get_bonded_potential_energy_contribution
	with respect to varying inputs: *C.particles[0:69-1].coordinates[0:3-1]
	Plus diff mem management of: *C.particles[0:69-1].coordinates:in
      */
      static double PotentialEnergy_get_bonded_potential_energy_contribution_d(const 
									Conformation_type *C, Conformation_type_d *Cd, double *
									PotentialEnergy_get_bonded_potential_energy_contribution) {
	double result1;
	double result1d;
	double result2;
	double result2d;
	double result3;
	double result3d;
	result1d = PotentialEnergy_get_bond_length_potential_energy_contribution_d
	  (
	   C
	   , 
	   Cd
	   , 
	   &
	   result1
	   )
	  ;
	result2d = PotentialEnergy_get_bond_angle_potential_energy_contribution_d(
										  C
										  , 
										  Cd
										  , 
										  &
										  result2
										  )
	  ;
	result3d = 
	  PotentialEnergy_get_torsion_angle_potential_energy_contribution_d(C, 
									    Cd, 
									    &
									    result3
									    );
	*PotentialEnergy_get_bonded_potential_energy_contribution = result1 + 
	  result2 + result3;
	return result1d + result2d + result3d;
      }

      /*
	Differentiation of PotentialEnergy_get_van_der_Waals_potential_energy_contribution in forward (tangent) mode (with options no!SpareInits p8):
	variations   of useful results: PotentialEnergy_get_van_der_Waals_potential_energy_contribution
	with respect to varying inputs: *C.particles[0:69-1].coordinates[0:3-1]
	Plus diff mem management of: *C.particles[0:69-1].coordinates:in
      */
      static double PotentialEnergy_get_van_der_Waals_potential_energy_contribution_d(const
									       Conformation_type *C, Conformation_type_d *Cd, double *
									       PotentialEnergy_get_van_der_Waals_potential_energy_contribution) {
	double e = 0;
	double ed = 0.0;
	Particles_iterator it_end;
	Particles_iterator_d it_endd;
	int result1;
	Particle_type *result2;
	Particle_type_d *result2d;
	Particle_type *result3;
	Particle_type_d *result3d;
	int result4;
	Particles_iterator *resultd;
	Particles_iterator *resultd0;
	it_endd = Conformation_particles_end_d(C, Cd, &it_end);
	Particles_iterator it;
	Particles_iterator_d itd;
	Particles_iterator jt;
	Particles_iterator_d jtd;
	for (itd = Conformation_particles_begin_d(C, Cd, &it); 
	     !Conformation_particles_are_equal(&it, &it_end); 
	     resultd0 = NULL, Conformation_particles_increment_d(&it, &itd, &
								 resultd0))
	  for (jtd = itd, jt = it; 
	       !Conformation_particles_are_equal(&jt, &it_end); 
	       resultd = NULL, Conformation_particles_increment_d(&jt, &jtd, &
								  resultd)) {
	    result1 = Conformation_particles_are_equal(&it, &jt);
	    result2 = Conformation_particles_value(&it);
	    result3 = Conformation_particles_value(&jt);
	    result4 = Conformation_are_bonded(C, result2, result3);
	    if (!result1 && !result4) {
	      double distance6;
	      double distance6d;
	      Particle_type *result1;
	      Particle_type_d *result1d;
	      Particle_type *result2;
	      Particle_type_d *result2d;
	      char result20;
	      Particle_type *result3;
	      char result4;
	      unsigned int result5;
	      Particle_type *result6;
	      char result7;
	      Particle_type *result8;
	      char result9;
	      unsigned int result10;
	      result1d = Conformation_particles_value_d(&it, &itd, &result1)
		;
	      result2d = Conformation_particles_value_d(&jt, &jtd, &result2)
		;
	      distance6d = InternalCoordinates_get_squared_distance_d(C, 
								      result1
								      , 
								      result1d
								      , 
								      result2
								      , 
								      result2d
								      , &
								      distance6
								      );
	      distance6d = (distance6d*distance6+distance6*distance6d)*
		distance6 + distance6*distance6*distance6d;
	      distance6 *= distance6*distance6;
	      result1 = Conformation_particles_value(&it);
	      result20 = Conformation_get_particle_name(C, result1);
	      result3 = Conformation_particles_value(&jt);
	      result4 = Conformation_get_particle_name(C, result3);
	      result5 = ForceFieldsParameters_get_Lennard_Jones_index(
								      result20
								      , 
								      result4
								      );
	      result6 = Conformation_particles_value(&it);
	      result7 = Conformation_get_particle_name(C, result6);
	      result8 = Conformation_particles_value(&jt);
	      result9 = Conformation_get_particle_name(C, result8);
	      result10 = ForceFieldsParameters_get_Lennard_Jones_index(
								       result7
								       , 
								       result9
								       );
	      ed = ed + (-(
			   ForceFieldsParameters_Lennard_Jones_repulsive_constants[
										   result5]*distance6d/distance6)-(
														   ForceFieldsParameters_Lennard_Jones_repulsive_constants[
																					   result5]/distance6+
														   ForceFieldsParameters_Lennard_Jones_attractive_constants[
																					    result10])*distance6d)/(distance6*distance6);
	      e += (ForceFieldsParameters_Lennard_Jones_repulsive_constants[
									    ForceFieldsParameters_get_Lennard_Jones_index(
															  Conformation_get_particle_name(C, Conformation_particles_value
																			 (&it)), Conformation_get_particle_name(C, 
																								Conformation_particles_value(&jt)))]/distance6+
		    ForceFieldsParameters_Lennard_Jones_attractive_constants[
									     ForceFieldsParameters_get_Lennard_Jones_index(
															   Conformation_get_particle_name(C, Conformation_particles_value
																			  (&it)), Conformation_get_particle_name(C, 
																								 Conformation_particles_value(&jt)))])/distance6;
	    }
	  }
	*PotentialEnergy_get_van_der_Waals_potential_energy_contribution = 4*e;
	return 4*ed;
      }

      /*
	Differentiation of PotentialEnergy_get_non_bonded_potential_energy_contribution in forward (tangent) mode (with options no!SpareInits p8):
	variations   of useful results: PotentialEnergy_get_non_bonded_potential_energy_contribution
	with respect to varying inputs: *C.particles[0:69-1].coordinates[0:3-1]
	Plus diff mem management of: *C.particles[0:69-1].coordinates:in
      */
      static double PotentialEnergy_get_non_bonded_potential_energy_contribution_d(const 
									    Conformation_type *C, Conformation_type_d *Cd, double *
									    PotentialEnergy_get_non_bonded_potential_energy_contribution) {
	double result1;
	double result1d;
	double result2;
	result1d = 
	  PotentialEnergy_get_van_der_Waals_potential_energy_contribution_d(C, 
									    Cd, 
									    &
									    result1
									    );
	result2 = PotentialEnergy_get_electrostatic_potential_energy_contribution(
										  C
										  )
	  ;
	*PotentialEnergy_get_non_bonded_potential_energy_contribution = result1 + 
	  result2;
	return result1d;
      }

      /*
	Differentiation of PotentialEnergy_get_potential_energy in forward (tangent) mode (with options no!SpareInits p8):
	variations   of useful results: PotentialEnergy_get_potential_energy
	with respect to varying inputs: *C.particles[0:69-1].coordinates[0:3-1]
	RW status of diff variables: PotentialEnergy_get_potential_energy:out
	*C.particles[0:69-1].coordinates[0:3-1]:in
	Plus diff mem management of: *C.particles[0:69-1].coordinates:in
      */
      static double PotentialEnergy_get_potential_energy_d(const Conformation_type *C, 
						    Conformation_type_d *Cd, double *PotentialEnergy_get_potential_energy)
      {
	double result1;
	double result1d;
	double result2;
	double result2d;
	result1d = PotentialEnergy_get_bonded_potential_energy_contribution_d(C, 
									      Cd, 
									      &
									      result1
									      );
	result2d = PotentialEnergy_get_non_bonded_potential_energy_contribution_d(
										  C
										  , 
										  Cd
										  , 
										  &
										  result2
										  )
	  ;
	*PotentialEnergy_get_potential_energy = result1 + result2;
	return result1d + result2d;
      }

      /*
	Differentiation of Conformation_get_x in reverse (adjoint) mode (with options no!SpareInits p8):
	gradient     of useful results: *p.coordinates[0:3-1] Conformation_get_x
	with respect to varying inputs: *p.coordinates[0:3-1]
	Plus diff mem management of: p:in *p.coordinates:in
      */
      static void Conformation_get_x_b(const Conformation_type *C, const Particle_type *p, 
				Particle_type_b *pb, double Conformation_get_xb) {
	double Conformation_get_x;
	pb->coordinates[0] = pb->coordinates[0] + Conformation_get_xb;
	Conformation_get_xb = 0.0;
      }

      /*
	Differentiation of Conformation_get_y in reverse (adjoint) mode (with options no!SpareInits p8):
	gradient     of useful results: *p.coordinates[0:3-1] Conformation_get_y
	with respect to varying inputs: *p.coordinates[0:3-1]
	Plus diff mem management of: p:in *p.coordinates:in
      */
      static void Conformation_get_y_b(const Conformation_type *C, const Particle_type *p, 
				Particle_type_b *pb, double Conformation_get_yb) {
	double Conformation_get_y;
	pb->coordinates[1] = pb->coordinates[1] + Conformation_get_yb;
	Conformation_get_yb = 0.0;
      }

      /*
	Differentiation of Conformation_get_z in reverse (adjoint) mode (with options no!SpareInits p8):
	gradient     of useful results: *p.coordinates[0:3-1] Conformation_get_z
	with respect to varying inputs: *p.coordinates[0:3-1]
	Plus diff mem management of: p:in *p.coordinates:in
      */
      static void Conformation_get_z_b(const Conformation_type *C, const Particle_type *p, 
				Particle_type_b *pb, double Conformation_get_zb) {
	double Conformation_get_z;
	pb->coordinates[2] = pb->coordinates[2] + Conformation_get_zb;
	Conformation_get_zb = 0.0;
      }

      /*
	Differentiation of Conformation_particles_begin in reverse (adjoint) mode, forward sweep (with options no!SpareInits p8):
	Plus diff mem management of: Conformation_particles_begin.x:in-out
	C:in
      */
      static Particles_iterator Conformation_particles_begin_fwd(const Conformation_type *C
							  , Conformation_type_b *Cb, Particles_iterator_b *
							  Conformation_particles_beginb) {
	Particles_iterator it;
	Particles_iterator_b itb;
	Particles_iterator Conformation_particles_begin;
	itb.x = &Cb->particles[0];
	it.x = &C->particles[0];
	*Conformation_particles_beginb = itb;
	Conformation_particles_begin = it;
	return Conformation_particles_begin;
      }

      /*
	Differentiation of Conformation_particles_begin in reverse (adjoint) mode, backward sweep (with options no!SpareInits p8):
	Plus diff mem management of: Conformation_particles_begin.x:in-out
	C:in
      */
      static void Conformation_particles_begin_bwd(const Conformation_type *C, 
					    Conformation_type_b *Cb, Particles_iterator_b 
					    Conformation_particles_beginb) {
	Particles_iterator it;
	Particles_iterator_b itb;
	Particles_iterator Conformation_particles_begin;
      }

      /*
	Differentiation of Conformation_particles_end in reverse (adjoint) mode, forward sweep (with options no!SpareInits p8):
	Plus diff mem management of: C:in Conformation_particles_end.x:in-out
      */
      static Particles_iterator Conformation_particles_end_fwd(const Conformation_type *C, 
							Conformation_type_b *Cb, Particles_iterator_b *
							Conformation_particles_endb) {
	Particles_iterator it;
	Particles_iterator_b itb;
	Particles_iterator Conformation_particles_end;
	itb.x = &Cb->particles[69];
	it.x = &C->particles[69];
	*Conformation_particles_endb = itb;
	Conformation_particles_end = it;
	return Conformation_particles_end;
      }

      /*
	Differentiation of Conformation_particles_end in reverse (adjoint) mode, backward sweep (with options no!SpareInits p8):
	Plus diff mem management of: C:in Conformation_particles_end.x:in-out
      */
      static void Conformation_particles_end_bwd(const Conformation_type *C, 
					  Conformation_type_b *Cb, Particles_iterator_b 
					  Conformation_particles_endb) {
	Particles_iterator it;
	Particles_iterator_b itb;
	Particles_iterator Conformation_particles_end;
      }

      /*
	Differentiation of Conformation_particles_increment in reverse (adjoint) mode, forward sweep (with options no!SpareInits p8):
	Plus diff mem management of: *it.x:in-out
      */
      static Particles_iterator * Conformation_particles_increment_fwd(Particles_iterator *
								it, Particles_iterator_b *itb) {
	Particles_iterator *Conformation_particles_increment;
	itb->x++;
	it->x++;
	Conformation_particles_increment = it;
	return Conformation_particles_increment;
      }

      /*
	Differentiation of Conformation_particles_increment in reverse (adjoint) mode, backward sweep (with options no!SpareInits p8):
	Plus diff mem management of: *it.x:in-out
      */
      static void Conformation_particles_increment_bwd(Particles_iterator *it, 
						Particles_iterator_b *itb) {
	Particles_iterator *Conformation_particles_increment;
	--it->x;
	--itb->x;
      }

      /*
	Differentiation of Conformation_particles_value in reverse (adjoint) mode, forward sweep (with options no!SpareInits p8):
	Plus diff mem management of: Conformation_particles_value:in-out
	it:in *it.x:in
      */
      static Particle_type * Conformation_particles_value_fwd(Particles_iterator *it, 
						       Particles_iterator_b *itb, Particle_type_b **
						       Conformation_particles_valueb) {
	Particle_type *Conformation_particles_value;
	*Conformation_particles_valueb = itb->x;
	Conformation_particles_value = const_cast<Particle_type*>(it->x);
	return Conformation_particles_value;
      }

      /*
	Differentiation of Conformation_particles_value in reverse (adjoint) mode, backward sweep (with options no!SpareInits p8):
	Plus diff mem management of: Conformation_particles_value:in-out
	it:in *it.x:in
      */
      static void Conformation_particles_value_bwd(Particles_iterator *it, 
					    Particles_iterator_b *itb, Particle_type_b *
					    Conformation_particles_valueb) {
	Particle_type *Conformation_particles_value;
      }

      /*
	Differentiation of Conformation_get_first_particle in reverse (adjoint) mode, forward sweep (with options no!SpareInits p8):
	Plus diff mem management of: Conformation_get_first_particle:in-out
	C:in
      */
      static Particle_type * Conformation_get_first_particle_fwd(const Conformation_type *C
							  , Conformation_type_b *Cb, const Bond_type *u, Particle_type_b **
							  Conformation_get_first_particleb) {
	Particle_type *Conformation_get_first_particle;
	*Conformation_get_first_particleb = &Cb->particles[u->first];
	Conformation_get_first_particle = const_cast<Particle_type*>(&C->particles[u->first]);
	return Conformation_get_first_particle;
      }

      /*
	Differentiation of Conformation_get_first_particle in reverse (adjoint) mode, backward sweep (with options no!SpareInits p8):
	Plus diff mem management of: Conformation_get_first_particle:in-out
	C:in
      */
      static void Conformation_get_first_particle_bwd(const Conformation_type *C, 
					       Conformation_type_b *Cb, const Bond_type *u, Particle_type_b *
					       Conformation_get_first_particleb) {
	Particle_type *Conformation_get_first_particle;
      }

      /*
	Differentiation of Conformation_get_second_particle in reverse (adjoint) mode, forward sweep (with options no!SpareInits p8):
	Plus diff mem management of: C:in Conformation_get_second_particle:in-out
      */
      static Particle_type * Conformation_get_second_particle_fwd(const Conformation_type *
							   C, Conformation_type_b *Cb, const Bond_type *u, Particle_type_b **
							   Conformation_get_second_particleb) {
	Particle_type *Conformation_get_second_particle;
	*Conformation_get_second_particleb = &Cb->particles[u->second];
	Conformation_get_second_particle = const_cast<Particle_type*>(&C->particles[u->second]);
	return Conformation_get_second_particle;
      }

      /*
	Differentiation of Conformation_get_second_particle in reverse (adjoint) mode, backward sweep (with options no!SpareInits p8):
	Plus diff mem management of: C:in Conformation_get_second_particle:in-out
      */
      static void Conformation_get_second_particle_bwd(const Conformation_type *C, 
						Conformation_type_b *Cb, const Bond_type *u, Particle_type_b *
						Conformation_get_second_particleb) {
	Particle_type *Conformation_get_second_particle;
      }

      /*
	Differentiation of InternalCoordinates_get_dx in reverse (adjoint) mode (with options no!SpareInits p8):
	gradient     of useful results: *p.coordinates[0:3-1] *q.coordinates[0:3-1]
	InternalCoordinates_get_dx
	with respect to varying inputs: *p.coordinates[0:3-1] *q.coordinates[0:3-1]
	Plus diff mem management of: p:in *p.coordinates:in q:in *q.coordinates:in
      */
      static void InternalCoordinates_get_dx_b(const Conformation_type *C, const 
					Particle_type *p, Particle_type_b *pb, const Particle_type *q, 
					Particle_type_b *qb, double InternalCoordinates_get_dxb) {
	double result1;
	double result1b;
	double result2;
	double result2b;
	double InternalCoordinates_get_dx;
	result1b = 0.0;
	result2b = 0.0;
	result1b = result1b + InternalCoordinates_get_dxb;
	result2b = result2b - InternalCoordinates_get_dxb;
	InternalCoordinates_get_dxb = 0.0;
	Conformation_get_x_b(C, p, pb, result2b);
	Conformation_get_x_b(C, q, qb, result1b);
      }

      /*
	Differentiation of InternalCoordinates_get_dy in reverse (adjoint) mode (with options no!SpareInits p8):
	gradient     of useful results: *p.coordinates[0:3-1] *q.coordinates[0:3-1]
	InternalCoordinates_get_dy
	with respect to varying inputs: *p.coordinates[0:3-1] *q.coordinates[0:3-1]
	Plus diff mem management of: p:in *p.coordinates:in q:in *q.coordinates:in
      */
      static void InternalCoordinates_get_dy_b(const Conformation_type *C, const 
					Particle_type *p, Particle_type_b *pb, const Particle_type *q, 
					Particle_type_b *qb, double InternalCoordinates_get_dyb) {
	double result1;
	double result1b;
	double result2;
	double result2b;
	double InternalCoordinates_get_dy;
	result1b = 0.0;
	result2b = 0.0;
	result1b = result1b + InternalCoordinates_get_dyb;
	result2b = result2b - InternalCoordinates_get_dyb;
	InternalCoordinates_get_dyb = 0.0;
	Conformation_get_y_b(C, p, pb, result2b);
	Conformation_get_y_b(C, q, qb, result1b);
      }

      /*
	Differentiation of InternalCoordinates_get_dz in reverse (adjoint) mode (with options no!SpareInits p8):
	gradient     of useful results: *p.coordinates[0:3-1] *q.coordinates[0:3-1]
	InternalCoordinates_get_dz
	with respect to varying inputs: *p.coordinates[0:3-1] *q.coordinates[0:3-1]
	Plus diff mem management of: p:in *p.coordinates:in q:in *q.coordinates:in
      */
      static void InternalCoordinates_get_dz_b(const Conformation_type *C, const 
					Particle_type *p, Particle_type_b *pb, const Particle_type *q, 
					Particle_type_b *qb, double InternalCoordinates_get_dzb) {
	double result1;
	double result1b;
	double result2;
	double result2b;
	double InternalCoordinates_get_dz;
	result1b = 0.0;
	result2b = 0.0;
	result1b = result1b + InternalCoordinates_get_dzb;
	result2b = result2b - InternalCoordinates_get_dzb;
	InternalCoordinates_get_dzb = 0.0;
	Conformation_get_z_b(C, p, pb, result2b);
	Conformation_get_z_b(C, q, qb, result1b);
      }

      /*
	Differentiation of InternalCoordinates_get_squared_distance in reverse (adjoint) mode (with options no!SpareInits p8):
	gradient     of useful results: *p.coordinates[0:3-1] *q.coordinates[0:3-1]
	InternalCoordinates_get_squared_distance
	with respect to varying inputs: *p.coordinates[0:3-1] *q.coordinates[0:3-1]
	Plus diff mem management of: p:in *p.coordinates:in q:in *q.coordinates:in
      */
      static void InternalCoordinates_get_squared_distance_b(const Conformation_type *C, 
						      const Particle_type *p, Particle_type_b *pb, const Particle_type *q, 
						      Particle_type_b *qb, double InternalCoordinates_get_squared_distanceb)
      {
	double dx;
	double dxb;
	double InternalCoordinates_get_squared_distance;
	dx = InternalCoordinates_get_dx(C, p, q);
	double dy;
	double dyb;
	dy = InternalCoordinates_get_dy(C, p, q);
	double dz;
	double dzb;
	dz = InternalCoordinates_get_dz(C, p, q);
	dxb = 0.0;
	dyb = 0.0;
	dzb = 0.0;
	dxb = dxb + 2*dx*InternalCoordinates_get_squared_distanceb;
	dyb = dyb + 2*dy*InternalCoordinates_get_squared_distanceb;
	dzb = dzb + 2*dz*InternalCoordinates_get_squared_distanceb;
	InternalCoordinates_get_squared_distanceb = 0.0;
	InternalCoordinates_get_dz_b(C, p, pb, q, qb, dzb);
	InternalCoordinates_get_dy_b(C, p, pb, q, qb, dyb);
	InternalCoordinates_get_dx_b(C, p, pb, q, qb, dxb);
      }

      /*
	Differentiation of InternalCoordinates_get_distance in reverse (adjoint) mode (with options no!SpareInits p8):
	gradient     of useful results: *p.coordinates[0:3-1] *q.coordinates[0:3-1]
	InternalCoordinates_get_distance
	with respect to varying inputs: *p.coordinates[0:3-1] *q.coordinates[0:3-1]
	Plus diff mem management of: p:in *p.coordinates:in q:in *q.coordinates:in
      */
      static void InternalCoordinates_get_distance_b(const Conformation_type *C, const 
					      Particle_type *p, Particle_type_b *pb, const Particle_type *q, 
					      Particle_type_b *qb, double InternalCoordinates_get_distanceb) {
	double result1;
	double result1b;
	double InternalCoordinates_get_distance;
	result1 = InternalCoordinates_get_squared_distance(C, p, q);
	result1b = 0.0;
	if (!(result1==0.0))
	  result1b = result1b + InternalCoordinates_get_distanceb/(2.0*sqrt(
									    result1));
	InternalCoordinates_get_distanceb = 0.0;
	InternalCoordinates_get_squared_distance_b(C, p, pb, q, qb, result1b);
      }

      /*
	Differentiation of InternalCoordinates_get_dot_product in reverse (adjoint) mode (with options no!SpareInits p8):
	gradient     of useful results: InternalCoordinates_get_dot_product
	*C.particles[0:69-1].coordinates[0:3-1]
	with respect to varying inputs: *C.particles[0:69-1].coordinates[0:3-1]
	Plus diff mem management of: *C.particles[0:69-1].coordinates:in
      */
      static void InternalCoordinates_get_dot_product_b(const Conformation_type *C, 
						 Conformation_type_b *Cb, const Bond_type *u, const Bond_type *v, 
						 double InternalCoordinates_get_dot_productb) {
	double dxi;
	double dxib;
	Particle_type *result1;
	Particle_type_b *result1b;
	Particle_type *result2;
	Particle_type_b *result2b;
	double InternalCoordinates_get_dot_product;
	result1 = Conformation_get_first_particle_fwd(C, Cb, u, &result1b);
	result2 = Conformation_get_second_particle_fwd(C, Cb, u, &result2b);
	dxi = InternalCoordinates_get_dx(C, result1, result2);
	double dyi;
	double dyib;
	AD_buffer::pushpointer8(result1b);
	AD_buffer::pushpointer8(result1);
	result1 = Conformation_get_first_particle_fwd(C, Cb, u, &result1b);
	AD_buffer::pushpointer8(result2b);
	AD_buffer::pushpointer8(result2);
	result2 = Conformation_get_second_particle_fwd(C, Cb, u, &result2b);
	dyi = InternalCoordinates_get_dy(C, result1, result2);
	double dzi;
	double dzib;
	AD_buffer::pushpointer8(result1b);
	AD_buffer::pushpointer8(result1);
	result1 = Conformation_get_first_particle_fwd(C, Cb, u, &result1b);
	AD_buffer::pushpointer8(result2b);
	AD_buffer::pushpointer8(result2);
	result2 = Conformation_get_second_particle_fwd(C, Cb, u, &result2b);
	dzi = InternalCoordinates_get_dz(C, result1, result2);
	double dxj;
	double dxjb;
	AD_buffer::pushpointer8(result1b);
	AD_buffer::pushpointer8(result1);
	result1 = Conformation_get_first_particle_fwd(C, Cb, v, &result1b);
	AD_buffer::pushpointer8(result2b);
	AD_buffer::pushpointer8(result2);
	result2 = Conformation_get_second_particle_fwd(C, Cb, v, &result2b);
	dxj = InternalCoordinates_get_dx(C, result1, result2);
	double dyj;
	double dyjb;
	AD_buffer::pushpointer8(result1b);
	AD_buffer::pushpointer8(result1);
	result1 = Conformation_get_first_particle_fwd(C, Cb, v, &result1b);
	AD_buffer::pushpointer8(result2b);
	AD_buffer::pushpointer8(result2);
	result2 = Conformation_get_second_particle_fwd(C, Cb, v, &result2b);
	dyj = InternalCoordinates_get_dy(C, result1, result2);
	double dzj;
	double dzjb;
	AD_buffer::pushpointer8(result1b);
	AD_buffer::pushpointer8(result1);
	result1 = Conformation_get_first_particle_fwd(C, Cb, v, &result1b);
	AD_buffer::pushpointer8(result2b);
	AD_buffer::pushpointer8(result2);
	result2 = Conformation_get_second_particle_fwd(C, Cb, v, &result2b);
	dzj = InternalCoordinates_get_dz(C, result1, result2);
	dxib = 0.0;
	dxjb = 0.0;
	dyib = 0.0;
	dyjb = 0.0;
	dzib = 0.0;
	dzjb = 0.0;
	dxib = dxib + dxj*InternalCoordinates_get_dot_productb;
	dxjb = dxjb + dxi*InternalCoordinates_get_dot_productb;
	dyib = dyib + dyj*InternalCoordinates_get_dot_productb;
	dyjb = dyjb + dyi*InternalCoordinates_get_dot_productb;
	dzib = dzib + dzj*InternalCoordinates_get_dot_productb;
	dzjb = dzjb + dzi*InternalCoordinates_get_dot_productb;
	InternalCoordinates_get_dot_productb = 0.0;
	InternalCoordinates_get_dz_b(C, result1, result1b, result2, result2b, dzjb
				     );
	Conformation_get_second_particle_bwd(C, Cb, v, result2b);
	Conformation_get_first_particle_bwd(C, Cb, v, result1b);
	AD_buffer::poppointer8(&result2);
	AD_buffer::poppointer8(&result2b);
	AD_buffer::poppointer8(&result1);
	AD_buffer::poppointer8(&result1b);
	InternalCoordinates_get_dy_b(C, result1, result1b, result2, result2b, dyjb
				     );
	Conformation_get_second_particle_bwd(C, Cb, v, result2b);
	Conformation_get_first_particle_bwd(C, Cb, v, result1b);
	AD_buffer::poppointer8(&result2);
	AD_buffer::poppointer8(&result2b);
	AD_buffer::poppointer8(&result1);
	AD_buffer::poppointer8(&result1b);
	InternalCoordinates_get_dx_b(C, result1, result1b, result2, result2b, dxjb
				     );
	Conformation_get_second_particle_bwd(C, Cb, v, result2b);
	Conformation_get_first_particle_bwd(C, Cb, v, result1b);
	AD_buffer::poppointer8(&result2);
	AD_buffer::poppointer8(&result2b);
	AD_buffer::poppointer8(&result1);
	AD_buffer::poppointer8(&result1b);
	InternalCoordinates_get_dz_b(C, result1, result1b, result2, result2b, dzib
				     );
	Conformation_get_second_particle_bwd(C, Cb, u, result2b);
	Conformation_get_first_particle_bwd(C, Cb, u, result1b);
	AD_buffer::poppointer8(&result2);
	AD_buffer::poppointer8(&result2b);
	AD_buffer::poppointer8(&result1);
	AD_buffer::poppointer8(&result1b);
	InternalCoordinates_get_dy_b(C, result1, result1b, result2, result2b, dyib
				     );
	Conformation_get_second_particle_bwd(C, Cb, u, result2b);
	Conformation_get_first_particle_bwd(C, Cb, u, result1b);
	AD_buffer::poppointer8(&result2);
	AD_buffer::poppointer8(&result2b);
	AD_buffer::poppointer8(&result1);
	AD_buffer::poppointer8(&result1b);
	InternalCoordinates_get_dx_b(C, result1, result1b, result2, result2b, dxib
				     );
	Conformation_get_second_particle_bwd(C, Cb, u, result2b);
	Conformation_get_first_particle_bwd(C, Cb, u, result1b);
      }

      /*
	Differentiation of InternalCoordinates_get_x_cross_product in reverse (adjoint) mode (with options no!SpareInits p8):
	gradient     of useful results: *C.particles[0:69-1].coordinates[0:3-1]
	InternalCoordinates_get_x_cross_product
	with respect to varying inputs: *C.particles[0:69-1].coordinates[0:3-1]
	Plus diff mem management of: *C.particles[0:69-1].coordinates:in
      */
      static void InternalCoordinates_get_x_cross_product_b(const Conformation_type *C, 
						     Conformation_type_b *Cb, const Bond_type *u, const Bond_type *v, 
						     double InternalCoordinates_get_x_cross_productb) {
	double dyi;
	double dyib;
	Particle_type *result1;
	Particle_type_b *result1b;
	Particle_type *result2;
	Particle_type_b *result2b;
	double InternalCoordinates_get_x_cross_product;
	result1 = Conformation_get_first_particle_fwd(C, Cb, u, &result1b);
	result2 = Conformation_get_second_particle_fwd(C, Cb, u, &result2b);
	dyi = InternalCoordinates_get_dy(C, result1, result2);
	double dzi;
	double dzib;
	AD_buffer::pushpointer8(result1b) ;
	AD_buffer::pushpointer8(result1) ;
	result1 = Conformation_get_first_particle_fwd(C, Cb, u, &result1b);
	AD_buffer::pushpointer8(result2b) ;
	AD_buffer::pushpointer8(result2) ;
	result2 = Conformation_get_second_particle_fwd(C, Cb, u, &result2b);
	dzi = InternalCoordinates_get_dz(C, result1, result2);
	double dyj;
	double dyjb;
	AD_buffer::pushpointer8(result1b) ;
	AD_buffer::pushpointer8(result1) ;
	result1 = Conformation_get_first_particle_fwd(C, Cb, v, &result1b);
	AD_buffer::pushpointer8(result2b) ;
	AD_buffer::pushpointer8(result2) ;
	result2 = Conformation_get_second_particle_fwd(C, Cb, v, &result2b);
	dyj = InternalCoordinates_get_dy(C, result1, result2);
	double dzj;
	double dzjb;
	AD_buffer::pushpointer8(result1b) ;
	AD_buffer::pushpointer8(result1) ;
	result1 = Conformation_get_first_particle_fwd(C, Cb, v, &result1b);
	AD_buffer::pushpointer8(result2b) ;
	AD_buffer::pushpointer8(result2) ;
	result2 = Conformation_get_second_particle_fwd(C, Cb, v, &result2b);
	dzj = InternalCoordinates_get_dz(C, result1, result2);
	dyib = 0.0;
	dyjb = 0.0;
	dzib = 0.0;
	dzjb = 0.0;
	dyib = dyib + dzj*InternalCoordinates_get_x_cross_productb;
	dzjb = dzjb + dyi*InternalCoordinates_get_x_cross_productb;
	dyjb = dyjb - dzi*InternalCoordinates_get_x_cross_productb;
	dzib = dzib - dyj*InternalCoordinates_get_x_cross_productb;
	InternalCoordinates_get_x_cross_productb = 0.0;
	InternalCoordinates_get_dz_b(C, result1, result1b, result2, result2b, dzjb
				     );
	Conformation_get_second_particle_bwd(C, Cb, v, result2b);
	Conformation_get_first_particle_bwd(C, Cb, v, result1b);
	AD_buffer::poppointer8(&result2) ;
	AD_buffer::poppointer8(&result2b) ;
	AD_buffer::poppointer8(&result1) ;
	AD_buffer::poppointer8(&result1b) ;
	InternalCoordinates_get_dy_b(C, result1, result1b, result2, result2b, dyjb
				     );
	Conformation_get_second_particle_bwd(C, Cb, v, result2b);
	Conformation_get_first_particle_bwd(C, Cb, v, result1b);
	AD_buffer::poppointer8(&result2) ;
	AD_buffer::poppointer8(&result2b) ;
	AD_buffer::poppointer8(&result1) ;
	AD_buffer::poppointer8(&result1b) ;
	InternalCoordinates_get_dz_b(C, result1, result1b, result2, result2b, dzib
				     );
	Conformation_get_second_particle_bwd(C, Cb, u, result2b);
	Conformation_get_first_particle_bwd(C, Cb, u, result1b);
	AD_buffer::poppointer8(&result2) ;
	AD_buffer::poppointer8(&result2b) ;
	AD_buffer::poppointer8(&result1) ;
	AD_buffer::poppointer8(&result1b) ;
	InternalCoordinates_get_dy_b(C, result1, result1b, result2, result2b, dyib
				     );
	Conformation_get_second_particle_bwd(C, Cb, u, result2b);
	Conformation_get_first_particle_bwd(C, Cb, u, result1b);
      }

      /*
	Differentiation of InternalCoordinates_get_y_cross_product in reverse (adjoint) mode (with options no!SpareInits p8):
	gradient     of useful results: *C.particles[0:69-1].coordinates[0:3-1]
	InternalCoordinates_get_y_cross_product
	with respect to varying inputs: *C.particles[0:69-1].coordinates[0:3-1]
	Plus diff mem management of: *C.particles[0:69-1].coordinates:in
      */
      static void InternalCoordinates_get_y_cross_product_b(const Conformation_type *C, 
						     Conformation_type_b *Cb, const Bond_type *u, const Bond_type *v, 
						     double InternalCoordinates_get_y_cross_productb) {
	double dxi;
	double dxib;
	Particle_type *result1;
	Particle_type_b *result1b;
	Particle_type *result2;
	Particle_type_b *result2b;
	double InternalCoordinates_get_y_cross_product;
	result1 = Conformation_get_first_particle_fwd(C, Cb, u, &result1b);
	result2 = Conformation_get_second_particle_fwd(C, Cb, u, &result2b);
	dxi = InternalCoordinates_get_dx(C, result1, result2);
	double dzi;
	double dzib;
	AD_buffer::pushpointer8(result1b) ;
	AD_buffer::pushpointer8(result1) ;
	result1 = Conformation_get_first_particle_fwd(C, Cb, u, &result1b);
	AD_buffer::pushpointer8(result2b) ;
	AD_buffer::pushpointer8(result2) ;
	result2 = Conformation_get_second_particle_fwd(C, Cb, u, &result2b);
	dzi = InternalCoordinates_get_dz(C, result1, result2);
	double dxj;
	double dxjb;
	AD_buffer::pushpointer8(result1b) ;
	AD_buffer::pushpointer8(result1) ;
	result1 = Conformation_get_first_particle_fwd(C, Cb, v, &result1b);
	AD_buffer::pushpointer8(result2b) ;
	AD_buffer::pushpointer8(result2) ;
	result2 = Conformation_get_second_particle_fwd(C, Cb, v, &result2b);
	dxj = InternalCoordinates_get_dx(C, result1, result2);
	double dzj;
	double dzjb;
	AD_buffer::pushpointer8(result1b) ;
	AD_buffer::pushpointer8(result1) ;
	result1 = Conformation_get_first_particle_fwd(C, Cb, v, &result1b);
	AD_buffer::pushpointer8(result2b) ;
	AD_buffer::pushpointer8(result2) ;
	result2 = Conformation_get_second_particle_fwd(C, Cb, v, &result2b);
	dzj = InternalCoordinates_get_dz(C, result1, result2);
	dxib = 0.0;
	dxjb = 0.0;
	dzib = 0.0;
	dzjb = 0.0;
	dxjb = dxjb + dzi*InternalCoordinates_get_y_cross_productb;
	dzib = dzib + dxj*InternalCoordinates_get_y_cross_productb;
	dxib = dxib - dzj*InternalCoordinates_get_y_cross_productb;
	dzjb = dzjb - dxi*InternalCoordinates_get_y_cross_productb;
	InternalCoordinates_get_y_cross_productb = 0.0;
	InternalCoordinates_get_dz_b(C, result1, result1b, result2, result2b, dzjb
				     );
	Conformation_get_second_particle_bwd(C, Cb, v, result2b);
	Conformation_get_first_particle_bwd(C, Cb, v, result1b);
	AD_buffer::poppointer8(&result2) ;
	AD_buffer::poppointer8(&result2b) ;
	AD_buffer::poppointer8(&result1) ;
	AD_buffer::poppointer8(&result1b) ;
	InternalCoordinates_get_dx_b(C, result1, result1b, result2, result2b, dxjb
				     );
	Conformation_get_second_particle_bwd(C, Cb, v, result2b);
	Conformation_get_first_particle_bwd(C, Cb, v, result1b);
	AD_buffer::poppointer8(&result2) ;
	AD_buffer::poppointer8(&result2b) ;
	AD_buffer::poppointer8(&result1) ;
	AD_buffer::poppointer8(&result1b) ;
	InternalCoordinates_get_dz_b(C, result1, result1b, result2, result2b, dzib
				     );
	Conformation_get_second_particle_bwd(C, Cb, u, result2b);
	Conformation_get_first_particle_bwd(C, Cb, u, result1b);
	AD_buffer::poppointer8(&result2) ;
	AD_buffer::poppointer8(&result2b) ;
	AD_buffer::poppointer8(&result1) ;
	AD_buffer::poppointer8(&result1b) ;
	InternalCoordinates_get_dx_b(C, result1, result1b, result2, result2b, dxib
				     );
	Conformation_get_second_particle_bwd(C, Cb, u, result2b);
	Conformation_get_first_particle_bwd(C, Cb, u, result1b);
      }

      /*
	Differentiation of InternalCoordinates_get_z_cross_product in reverse (adjoint) mode (with options no!SpareInits p8):
	gradient     of useful results: InternalCoordinates_get_z_cross_product
	*C.particles[0:69-1].coordinates[0:3-1]
	with respect to varying inputs: *C.particles[0:69-1].coordinates[0:3-1]
	Plus diff mem management of: *C.particles[0:69-1].coordinates:in
      */
      static void InternalCoordinates_get_z_cross_product_b(const Conformation_type *C, 
						     Conformation_type_b *Cb, const Bond_type *u, const Bond_type *v, 
						     double InternalCoordinates_get_z_cross_productb) {
	double dxi;
	double dxib;
	Particle_type *result1;
	Particle_type_b *result1b;
	Particle_type *result2;
	Particle_type_b *result2b;
	double InternalCoordinates_get_z_cross_product;
	result1 = Conformation_get_first_particle_fwd(C, Cb, u, &result1b);
	result2 = Conformation_get_second_particle_fwd(C, Cb, u, &result2b);
	dxi = InternalCoordinates_get_dx(C, result1, result2);
	double dyi;
	double dyib;
	AD_buffer::pushpointer8(result1b) ;
	AD_buffer::pushpointer8(result1) ;
	result1 = Conformation_get_first_particle_fwd(C, Cb, u, &result1b);
	AD_buffer::pushpointer8(result2b) ;
	AD_buffer::pushpointer8(result2) ;
	result2 = Conformation_get_second_particle_fwd(C, Cb, u, &result2b);
	dyi = InternalCoordinates_get_dy(C, result1, result2);
	double dxj;
	double dxjb;
	AD_buffer::pushpointer8(result1b) ;
	AD_buffer::pushpointer8(result1) ;
	result1 = Conformation_get_first_particle_fwd(C, Cb, v, &result1b);
	AD_buffer::pushpointer8(result2b) ;
	AD_buffer::pushpointer8(result2) ;
	result2 = Conformation_get_second_particle_fwd(C, Cb, v, &result2b);
	dxj = InternalCoordinates_get_dx(C, result1, result2);
	double dyj;
	double dyjb;
	AD_buffer::pushpointer8(result1b) ;
	AD_buffer::pushpointer8(result1) ;
	result1 = Conformation_get_first_particle_fwd(C, Cb, v, &result1b);
	AD_buffer::pushpointer8(result2b) ;
	AD_buffer::pushpointer8(result2) ;
	result2 = Conformation_get_second_particle_fwd(C, Cb, v, &result2b);
	dyj = InternalCoordinates_get_dy(C, result1, result2);
	dxib = 0.0;
	dxjb = 0.0;
	dyib = 0.0;
	dyjb = 0.0;
	dxib = dxib + dyj*InternalCoordinates_get_z_cross_productb;
	dyjb = dyjb + dxi*InternalCoordinates_get_z_cross_productb;
	dxjb = dxjb - dyi*InternalCoordinates_get_z_cross_productb;
	dyib = dyib - dxj*InternalCoordinates_get_z_cross_productb;
	InternalCoordinates_get_z_cross_productb = 0.0;
	InternalCoordinates_get_dy_b(C, result1, result1b, result2, result2b, dyjb
				     );
	Conformation_get_second_particle_bwd(C, Cb, v, result2b);
	Conformation_get_first_particle_bwd(C, Cb, v, result1b);
	AD_buffer::poppointer8(&result2) ;
	AD_buffer::poppointer8(&result2b) ;
	AD_buffer::poppointer8(&result1) ;
	AD_buffer::poppointer8(&result1b) ;
	InternalCoordinates_get_dx_b(C, result1, result1b, result2, result2b, dxjb
				     );
	Conformation_get_second_particle_bwd(C, Cb, v, result2b);
	Conformation_get_first_particle_bwd(C, Cb, v, result1b);
	AD_buffer::poppointer8(&result2) ;
	AD_buffer::poppointer8(&result2b) ;
	AD_buffer::poppointer8(&result1) ;
	AD_buffer::poppointer8(&result1b) ;
	InternalCoordinates_get_dy_b(C, result1, result1b, result2, result2b, dyib
				     );
	Conformation_get_second_particle_bwd(C, Cb, u, result2b);
	Conformation_get_first_particle_bwd(C, Cb, u, result1b);
	AD_buffer::poppointer8(&result2) ;
	AD_buffer::poppointer8(&result2b) ;
	AD_buffer::poppointer8(&result1) ;
	AD_buffer::poppointer8(&result1b) ;
	InternalCoordinates_get_dx_b(C, result1, result1b, result2, result2b, dxib
				     );
	Conformation_get_second_particle_bwd(C, Cb, u, result2b);
	Conformation_get_first_particle_bwd(C, Cb, u, result1b);
      }

      /*
	Differentiation of InternalCoordinates_get_angle_from_signed_squared_cosine in reverse (adjoint) mode (with options no!SpareInits p8):
	gradient     of useful results: InternalCoordinates_get_angle_from_signed_squared_cosine
	with respect to varying inputs: squared_cosine
      */
      static void InternalCoordinates_get_angle_from_signed_squared_cosine_b(double 
								      squared_cosine, double *squared_cosineb, double 
								      InternalCoordinates_get_angle_from_signed_squared_cosineb) {
	int sign = (squared_cosine > 0 ? 1 : -1);
	int branch;
	double InternalCoordinates_get_angle_from_signed_squared_cosine;
	if (squared_cosine == 0)
	  sign = 0;
	double double_angle_cosine = 2*sign*squared_cosine - 1;
	double double_angle_cosineb;
	double angle;
	double angleb;
	if (sign < 0)
	  AD_buffer::pushcontrol1b(0);
	else
	  AD_buffer::pushcontrol1b(1);
	angleb = 0.0;
	double_angle_cosineb = 0.0;
	angleb = angleb + 
	  InternalCoordinates_get_angle_from_signed_squared_cosineb;
	InternalCoordinates_get_angle_from_signed_squared_cosineb = 0.0;
	AD_buffer::popcontrol1b(&branch);
	if (branch == 0)
	  angleb = -angleb;
	if (!(double_angle_cosine==1.0||double_angle_cosine==-1.0))
	  double_angle_cosineb = double_angle_cosineb - angleb/(2*sqrt(1.0-
								       double_angle_cosine*double_angle_cosine));
	angleb = 0.0;
	*squared_cosineb = *squared_cosineb + sign*2*double_angle_cosineb;
	double_angle_cosineb = 0.0;
      }

      /*
	Differentiation of InternalCoordinates_get_signed_squared_cosine_of_bond_angle in reverse (adjoint) mode (with options no!SpareInits p8):
	gradient     of useful results: *C.particles[0:69-1].coordinates[0:3-1]
	InternalCoordinates_get_signed_squared_cosine_of_bond_angle
	with respect to varying inputs: *C.particles[0:69-1].coordinates[0:3-1]
	Plus diff mem management of: *C.particles[0:69-1].coordinates:in
      */
      static void InternalCoordinates_get_signed_squared_cosine_of_bond_angle_b(const 
									 Conformation_type *C, Conformation_type_b *Cb, const Bond_type *u, 
									 const Bond_type *v, double 
									 InternalCoordinates_get_signed_squared_cosine_of_bond_angleb) {
	/*  ((InternalCoordinates_pair_are_bonded(C, u, v)) ? (void) (0) : __assert_fail ("InternalCoordinates_pair_are_bonded(C, u, v)", "tmp0.c", 500, __PRETTY_FUNCTION__));
	 */
	double dot_product_uu;
	double dot_product_uub;
	double tempb;
	double tempb0;
	double InternalCoordinates_get_signed_squared_cosine_of_bond_angle;
	dot_product_uu = InternalCoordinates_get_dot_product(C, u, u);
	double dot_product_vv;
	double dot_product_vvb;
	dot_product_vv = InternalCoordinates_get_dot_product(C, v, v);
	double dot_product_uv;
	double dot_product_uvb;
	dot_product_uv = InternalCoordinates_get_dot_product(C, u, v);
	dot_product_uub = 0.0;
	dot_product_uvb = 0.0;
	dot_product_vvb = 0.0;
	tempb = -(InternalCoordinates_get_signed_squared_cosine_of_bond_angleb/(
										dot_product_uu*dot_product_vv));
	tempb0 = -(dot_product_uv*dot_product_uv*tempb/(dot_product_uu*
							dot_product_vv));
	dot_product_uvb = dot_product_uvb + 2*dot_product_uv*tempb;
	dot_product_uub = dot_product_uub + dot_product_vv*tempb0;
	dot_product_vvb = dot_product_vvb + dot_product_uu*tempb0;
	InternalCoordinates_get_signed_squared_cosine_of_bond_angleb = 0.0;
	InternalCoordinates_get_dot_product_b(C, Cb, u, v, dot_product_uvb);
	InternalCoordinates_get_dot_product_b(C, Cb, v, v, dot_product_vvb);
	InternalCoordinates_get_dot_product_b(C, Cb, u, u, dot_product_uub);
      }

      /*
	Differentiation of InternalCoordinates_get_bond_angle in reverse (adjoint) mode (with options no!SpareInits p8):
	gradient     of useful results: InternalCoordinates_get_bond_angle
	*C.particles[0:69-1].coordinates[0:3-1]
	with respect to varying inputs: *C.particles[0:69-1].coordinates[0:3-1]
	Plus diff mem management of: *C.particles[0:69-1].coordinates:in
      */
      static void InternalCoordinates_get_bond_angle_b(const Conformation_type *C, 
						Conformation_type_b *Cb, const Bond_type *u, const Bond_type *v, 
						double InternalCoordinates_get_bond_angleb) {
	double result1;
	double result1b;
	double result2;
	double result2b;
	double InternalCoordinates_get_bond_angle;
	result1 = InternalCoordinates_get_signed_squared_cosine_of_bond_angle(C, u
									      , v)
	  ;
	result1b = 0.0;
	result2b = 0.0;
	result2b = result2b + InternalCoordinates_get_bond_angleb;
	InternalCoordinates_get_bond_angleb = 0.0;
	InternalCoordinates_get_angle_from_signed_squared_cosine_b(result1, &
								   result1b, 
								   result2b);
	InternalCoordinates_get_signed_squared_cosine_of_bond_angle_b(C, Cb, u, v
								      , result1b);
      }

      /*
	Differentiation of InternalCoordinates_get_signed_squared_cosine_of_torsion_angle in reverse (adjoint) mode (with options no!SpareInits p8):
	gradient     of useful results: InternalCoordinates_get_signed_squared_cosine_of_torsion_angle
	*C.particles[0:69-1].coordinates[0:3-1]
	with respect to varying inputs: *C.particles[0:69-1].coordinates[0:3-1]
	Plus diff mem management of: *C.particles[0:69-1].coordinates:in
      */
      static void InternalCoordinates_get_signed_squared_cosine_of_torsion_angle_b(const 
									    Conformation_type *C, Conformation_type_b *Cb, const Bond_type *u, 
									    const Bond_type *v, const Bond_type *w, double 
									    InternalCoordinates_get_signed_squared_cosine_of_torsion_angleb) {
	double x_normal_uv;
	double x_normal_uvb;
	double tempb;
	double tempb0;
	double InternalCoordinates_get_signed_squared_cosine_of_torsion_angle;
	x_normal_uv = InternalCoordinates_get_x_cross_product(C, u, v);
	double y_normal_uv;
	double y_normal_uvb;
	y_normal_uv = InternalCoordinates_get_y_cross_product(C, u, v);
	double z_normal_uv;
	double z_normal_uvb;
	z_normal_uv = InternalCoordinates_get_z_cross_product(C, u, v);
	double x_normal_vw;
	double x_normal_vwb;
	x_normal_vw = InternalCoordinates_get_x_cross_product(C, v, w);
	double y_normal_vw;
	double y_normal_vwb;
	y_normal_vw = InternalCoordinates_get_y_cross_product(C, v, w);
	double z_normal_vw;
	double z_normal_vwb;
	z_normal_vw = InternalCoordinates_get_z_cross_product(C, v, w);
	double dot_product_uv_vw = x_normal_uv*x_normal_vw + y_normal_uv*
	  y_normal_vw + z_normal_uv*z_normal_vw;
	double dot_product_uv_vwb;
	double dot_product_uv_uv = x_normal_uv*x_normal_uv + y_normal_uv*
	  y_normal_uv + z_normal_uv*z_normal_uv;
	double dot_product_uv_uvb;
	double dot_product_vw_vw = x_normal_vw*x_normal_vw + y_normal_vw*
	  y_normal_vw + z_normal_vw*z_normal_vw;
	double dot_product_vw_vwb;
	int sign = (dot_product_uv_vw > 0 ? 1 : -1);
	if (dot_product_uv_vw == 0)
	  sign = 0;
	dot_product_vw_vwb = 0.0;
	x_normal_vwb = 0.0;
	y_normal_uvb = 0.0;
	y_normal_vwb = 0.0;
	z_normal_uvb = 0.0;
	dot_product_uv_uvb = 0.0;
	x_normal_uvb = 0.0;
	z_normal_vwb = 0.0;
	dot_product_uv_vwb = 0.0;
	tempb = sign*
	  InternalCoordinates_get_signed_squared_cosine_of_torsion_angleb/(
									   dot_product_uv_uv*dot_product_vw_vw);
	tempb0 = -(dot_product_uv_vw*dot_product_uv_vw*tempb/(dot_product_uv_uv*
							      dot_product_vw_vw));
	dot_product_uv_vwb = dot_product_uv_vwb + 2*dot_product_uv_vw*tempb;
	dot_product_uv_uvb = dot_product_uv_uvb + dot_product_vw_vw*tempb0;
	dot_product_vw_vwb = dot_product_vw_vwb + dot_product_uv_uv*tempb0;
	InternalCoordinates_get_signed_squared_cosine_of_torsion_angleb = 0.0;
	x_normal_vwb = x_normal_vwb + x_normal_uv*dot_product_uv_vwb + 2*
	  x_normal_vw*dot_product_vw_vwb;
	y_normal_vwb = y_normal_vwb + y_normal_uv*dot_product_uv_vwb + 2*
	  y_normal_vw*dot_product_vw_vwb;
	z_normal_vwb = z_normal_vwb + z_normal_uv*dot_product_uv_vwb + 2*
	  z_normal_vw*dot_product_vw_vwb;
	dot_product_vw_vwb = 0.0;
	x_normal_uvb = x_normal_uvb + x_normal_vw*dot_product_uv_vwb + 2*
	  x_normal_uv*dot_product_uv_uvb;
	y_normal_uvb = y_normal_uvb + y_normal_vw*dot_product_uv_vwb + 2*
	  y_normal_uv*dot_product_uv_uvb;
	z_normal_uvb = z_normal_uvb + z_normal_vw*dot_product_uv_vwb + 2*
	  z_normal_uv*dot_product_uv_uvb;
	dot_product_uv_uvb = 0.0;
	dot_product_uv_vwb = 0.0;
	InternalCoordinates_get_z_cross_product_b(C, Cb, v, w, z_normal_vwb);
	InternalCoordinates_get_y_cross_product_b(C, Cb, v, w, y_normal_vwb);
	InternalCoordinates_get_x_cross_product_b(C, Cb, v, w, x_normal_vwb);
	InternalCoordinates_get_z_cross_product_b(C, Cb, u, v, z_normal_uvb);
	InternalCoordinates_get_y_cross_product_b(C, Cb, u, v, y_normal_uvb);
	InternalCoordinates_get_x_cross_product_b(C, Cb, u, v, x_normal_uvb);
      }

      /*
	Differentiation of PotentialEnergy_get_bond_length_potential_energy_contribution in reverse (adjoint) mode (with options no!SpareInits p8):
	gradient     of useful results: *C.particles[0:69-1].coordinates[0:3-1]
	PotentialEnergy_get_bond_length_potential_energy_contribution
	with respect to varying inputs: *C.particles[0:69-1].coordinates[0:3-1]
	Plus diff mem management of: *C.particles[0:69-1].coordinates:in
      */
      static void PotentialEnergy_get_bond_length_potential_energy_contribution_b(const 
									   Conformation_type *C, Conformation_type_b *Cb, double 
									   PotentialEnergy_get_bond_length_potential_energy_contributionb) {
	double e;
	double eb;
	Bonds_iterator it_end;
	int res;
	int adCount;
	int i;
	double PotentialEnergy_get_bond_length_potential_energy_contribution;
	it_end = Conformation_bonds_end(C);
	Bonds_iterator it;
	adCount = 1;
	for (it = Conformation_bonds_begin(C); 
	     res = Conformation_bonds_are_equal(&it, &it_end), !res; 
	     Conformation_bonds_increment(&it)) {
	  {
	    double d;
	    Bond_type *result1;
	    Particle_type *result2;
	    Bond_type *result3;
	    Particle_type *result4;
	    double result5;
	    Bond_type *result6;
	    Particle_type *result7;
	    char result8;
	    Bond_type *result9;
	    Particle_type *result10;
	    char result11;
	    unsigned int res;
	    Particle_type_b *result2b;
	    Particle_type_b *result4b;
	    result1 = const_cast<Bond_type*>(Conformation_bonds_value(&it));
	    result2 = Conformation_get_first_particle_fwd(C, Cb, result1, &
							  result2b);
	    result3 = const_cast<Bond_type*>(Conformation_bonds_value(&it));
	    result4 = Conformation_get_second_particle_fwd(C, Cb, result3, &
							   result4b);
	    result5 = InternalCoordinates_get_distance(C, result2, result4);
	    result6 = const_cast<Bond_type*>(Conformation_bonds_value(&it));
	    result7 = const_cast<Particle_type*>(Conformation_get_first_particle(C, result6));
	    result8 = Conformation_get_particle_name(C, result7);
	    result9 = const_cast<Bond_type*>(Conformation_bonds_value(&it));
	    result10 = const_cast<Particle_type*>(Conformation_get_second_particle(C, result9));
	    result11 = Conformation_get_particle_name(C, result10);
	    res = ForceFieldsParameters_get_bond_length_index(result8, result11)
	      ;
	    d = result5 - ForceFieldsParameters_equilibrium_bond_length[res];
	    AD_buffer::pushreal8(d);
	    AD_buffer::pushpointer8(result2);
	    AD_buffer::pushpointer8(result4);
	    AD_buffer::pushcharacter(result11);
	    AD_buffer::pushcharacter(result8);
	    AD_buffer::pushpointer8(result1);
	    AD_buffer::pushpointer8(result2b);
	    AD_buffer::pushpointer8(result3);
	    AD_buffer::pushpointer8(result4b);
	  }
	  adCount = adCount + 1;
	}
	AD_buffer::pushinteger4(adCount);
	eb = 0.0;
	eb = eb + ForceFieldsParameters_bond_length_force_constant*
	  PotentialEnergy_get_bond_length_potential_energy_contributionb;
	PotentialEnergy_get_bond_length_potential_energy_contributionb = 0.0;
	AD_buffer::popinteger4(&adCount);
	for (i = 1; i < adCount+1; ++i)
	  if (i != 1) {
	    double d;
	    double db;
	    Bond_type *result1;
	    Particle_type *result2;
	    Particle_type_b *result2b;
	    Bond_type *result3;
	    Particle_type *result4;
	    Particle_type_b *result4b;
	    double result5;
	    double result5b;
	    Bond_type *result6;
	    Particle_type *result7;
	    char result8;
	    Bond_type *result9;
	    Particle_type *result10;
	    char result11;
	    AD_buffer::poppointer8(&result4b);
	    AD_buffer::poppointer8(&result3);
	    AD_buffer::poppointer8(&result2b);
	    AD_buffer::poppointer8(&result1);
	    AD_buffer::popcharacter(&result8);
	    AD_buffer::popcharacter(&result11);
	    AD_buffer::poppointer8(&result4);
	    AD_buffer::poppointer8(&result2);
	    AD_buffer::popreal8(&d);
	    db = 0.0;
	    result5b = 0.0;
	    db = db + 2*d*eb;
	    result5b = result5b + db;
	    db = 0.0;
	    InternalCoordinates_get_distance_b(C, result2, result2b, result4, 
					       result4b, result5b);
	    Conformation_get_second_particle_bwd(C, Cb, result3, result4b);
	    Conformation_get_first_particle_bwd(C, Cb, result1, result2b);
	  }
	eb = 0.0;
      }

      /*
	Differentiation of PotentialEnergy_get_bond_angle_potential_energy_contribution in reverse (adjoint) mode (with options no!SpareInits p8):
	gradient     of useful results: *C.particles[0:69-1].coordinates[0:3-1]
	PotentialEnergy_get_bond_angle_potential_energy_contribution
	with respect to varying inputs: *C.particles[0:69-1].coordinates[0:3-1]
	Plus diff mem management of: *C.particles[0:69-1].coordinates:in
      */
      static void PotentialEnergy_get_bond_angle_potential_energy_contribution_b(const 
									  Conformation_type *C, Conformation_type_b *Cb, double 
									  PotentialEnergy_get_bond_angle_potential_energy_contributionb) {
	double e;
	double eb;
	Bonds_iterator it_end;
	int branch;
	int adCount;
	int res;
	int adCount0;
	int i;
	double PotentialEnergy_get_bond_angle_potential_energy_contribution;
	it_end = Conformation_bonds_end(C);
	Bonds_iterator it;
	adCount0 = 1;
	for (it = Conformation_bonds_begin(C); 
	     res = Conformation_bonds_are_equal(&it, &it_end), !res; 
	     Conformation_bonds_increment(&it)) {
	  {
	    Bonds_from_particle_iterator jt_end;
	    Bond_type *result1;
	    Particle_type *result2;
	    Bond_type *result20;
	    int res;
	    Bond_type *res0;
	    int res1;
	    Particle_type *res2;
	    result1 = const_cast<Bond_type*>(Conformation_bonds_value(&it));
	    result2 = const_cast<Particle_type*>(Conformation_get_second_particle(C, result1));
	    jt_end = Conformation_bonds_from_particle_end(C, result2);
	    Bonds_from_particle_iterator jt;
	    adCount = 1;
	    for (res0 = const_cast<Bond_type*>(Conformation_bonds_value(&it)), res2 = 
		   const_cast<Particle_type*>(Conformation_get_second_particle(C, res0)), jt = 
		   Conformation_bonds_from_particle_begin(C, res2); 
		 res1 = Conformation_bonds_from_particle_are_equal(&jt, &jt_end)
		   , !res1; 
		 Conformation_bonds_from_particle_increment(&jt)) {
	      result1 = const_cast<Bond_type*>(Conformation_bonds_value(&it));
	      result20 = const_cast<Bond_type*>(Conformation_bonds_from_particle_value(&jt));
	      res = PotentialEnergy_pair_are_bonded(C, result1, result20);
	      if (res) {
		double d;
		Bond_type *result1;
		Bond_type *result2;
		double result3;
		Bond_type *result4;
		Particle_type *result5;
		char result6;
		Bond_type *result7;
		Particle_type *result8;
		char result9;
		Bond_type *result10;
		Particle_type *result11;
		char result12;
		unsigned int res;
		result1 = const_cast<Bond_type*>(Conformation_bonds_value(&it));
		result2 = const_cast<Bond_type*>(Conformation_bonds_from_particle_value(&jt));
		result3 = InternalCoordinates_get_bond_angle(C, result1, 
							     result2);
		result4 = const_cast<Bond_type*>(Conformation_bonds_value(&it));
		result5 = const_cast<Particle_type*>(Conformation_get_first_particle(C, result4));
		result6 = Conformation_get_particle_name(C, result5);
		result7 = const_cast<Bond_type*>(Conformation_bonds_value(&it));
		result8 = const_cast<Particle_type*>(Conformation_get_second_particle(C, result7));
		result9 = Conformation_get_particle_name(C, result8);
		result10 = const_cast<Bond_type*>(Conformation_bonds_from_particle_value(&jt));
		result11 = const_cast<Particle_type*>(Conformation_get_second_particle(C, result10));
		result12 = Conformation_get_particle_name(C, result11);
		res = ForceFieldsParameters_get_bond_angle_index(result6, 
								 result9, 
								 result12);
		d = result3 - ForceFieldsParameters_equilibrium_bond_angle[
									   res];
		AD_buffer::pushreal8(d);
		AD_buffer::pushpointer8(result1);
		AD_buffer::pushpointer8(result2);
		AD_buffer::pushcharacter(result12);
		AD_buffer::pushcharacter(result6);
		AD_buffer::pushcharacter(result9);
		AD_buffer::pushinteger4(res) ;
		AD_buffer::pushcontrol1b(1);
	      } else
		AD_buffer::pushcontrol1b(0);
	      adCount = adCount + 1;
	    }
	    AD_buffer::pushinteger4(adCount);
	  }
	  adCount0 = adCount0 + 1;
	}
	AD_buffer::pushinteger4(adCount0);
	eb = 0.0;
	eb = eb + ForceFieldsParameters_bond_angle_force_constant*
	  PotentialEnergy_get_bond_angle_potential_energy_contributionb;
	PotentialEnergy_get_bond_angle_potential_energy_contributionb = 0.0;
	AD_buffer::popinteger4(&adCount0);
	for (i = 1; i < adCount0+1; ++i)
	  if (i != 1) {
	    Bonds_from_particle_iterator jt_end;
	    Bond_type *result1;
	    Particle_type *result2;
	    Bond_type *result20;
	    Bonds_from_particle_iterator jt;
	    Particle_type_b *resb;
	    int i;
	    AD_buffer::popinteger4(&adCount);
	    for (i = 1; i < adCount+1; ++i)
	      if (i != 1) {
		AD_buffer::popcontrol1b(&branch);
		if (branch != 0) {
		  double d;
		  double db;
		  Bond_type *result1;
		  Bond_type *result2;
		  double result3;
		  double result3b;
		  Bond_type *result4;
		  Particle_type *result5;
		  char result6;
		  Bond_type *result7;
		  Particle_type *result8;
		  char result9;
		  Bond_type *result10;
		  Particle_type *result11;
		  char result12;
		  AD_buffer::popinteger4(&res) ;
		  AD_buffer::popcharacter(&result9);
		  AD_buffer::popcharacter(&result6);
		  AD_buffer::popcharacter(&result12);
		  AD_buffer::poppointer8(&result2);
		  AD_buffer::poppointer8(&result1);
		  AD_buffer::popreal8(&d);
		  db = 0.0;
		  result3b = 0.0;
		  db = db + 2*d*eb;
		  result3b = result3b + db;
		  db = 0.0;
		  InternalCoordinates_get_bond_angle_b(C, Cb, result1, 
						       result2, result3b
						       );
		}
	      }
	    resb = (Particle_type_b *)0;
	  }
	eb = 0.0;
      }

      /*
	Differentiation of PotentialEnergy_get_torsion_angle_potential_energy_contribution in reverse (adjoint) mode (with options no!SpareInits p8):
	gradient     of useful results: PotentialEnergy_get_torsion_angle_potential_energy_contribution
	*C.particles[0:69-1].coordinates[0:3-1]
	with respect to varying inputs: *C.particles[0:69-1].coordinates[0:3-1]
	Plus diff mem management of: *C.particles[0:69-1].coordinates:in
      */
      static void PotentialEnergy_get_torsion_angle_potential_energy_contribution_b(const 
									     Conformation_type *C, Conformation_type_b *Cb, double 
									     PotentialEnergy_get_torsion_angle_potential_energy_contributionb) {
	double energy;
	double energyb;
	Bonds_iterator it_end;
	int branch;
	int adCount;
	int adCount0;
	int res;
	int adCount1;
	int i;
	double PotentialEnergy_get_torsion_angle_potential_energy_contribution;
	it_end = Conformation_bonds_end(C);
	Bonds_iterator it;
	adCount1 = 1;
	for (it = Conformation_bonds_begin(C); 
	     res = Conformation_bonds_are_equal(&it, &it_end), !res; 
	     Conformation_bonds_increment(&it)) {
	  {
	    Bonds_from_particle_iterator jt_end;
	    Bond_type *result1;
	    Particle_type *result2;
	    Bond_type *res;
	    int res0;
	    Particle_type *res1;
	    result1 = const_cast<Bond_type*>(Conformation_bonds_value(&it));
	    result2 = const_cast<Particle_type*>(Conformation_get_second_particle(C, result1));
	    jt_end = Conformation_bonds_from_particle_end(C, result2);
	    Bonds_from_particle_iterator jt;
	    adCount0 = 1;
	    for (res = const_cast<Bond_type*>(Conformation_bonds_value(&it)), res1 = 
		   const_cast<Particle_type*>(Conformation_get_second_particle(C, res)), jt = 
		   Conformation_bonds_from_particle_begin(C, res1); 
		 res0 = Conformation_bonds_from_particle_are_equal(&jt, &jt_end)
		   , !res0; 
		 Conformation_bonds_from_particle_increment(&jt)) {
	      {
		Bonds_from_particle_iterator kt_end;
		Bond_type *result1;
		Particle_type *result2;
		Bond_type *result20;
		Bond_type *result3;
		int res;
		Bond_type *res0;
		int res1;
		Particle_type *res2;
		result1 = const_cast<Bond_type*>(Conformation_bonds_from_particle_value(&jt));
		result2 = const_cast<Particle_type*>(Conformation_get_second_particle(C, result1));
		kt_end = Conformation_bonds_from_particle_end(C, result2);
		Bonds_from_particle_iterator kt;
		adCount = 1;
		for (res0 = const_cast<Bond_type*>(Conformation_bonds_from_particle_value(&jt)), res2
		       =  const_cast<Particle_type*>(Conformation_get_second_particle(C, res0)), kt = 
		       Conformation_bonds_from_particle_begin(C, res2); 
		     res1 = Conformation_bonds_from_particle_are_equal(&kt, &
								       kt_end)
		       , !res1; 
		     Conformation_bonds_from_particle_increment(&kt)) {
		  result1 = const_cast<Bond_type*>(Conformation_bonds_value(&it));
		  result20 = const_cast<Bond_type*>(Conformation_bonds_from_particle_value(&jt));
		  result3 = const_cast<Bond_type*>(Conformation_bonds_from_particle_value(&kt));
		  res = PotentialEnergy_triple_are_bonded(C, result1, 
							  result20, result3)
		    ;
		  if (res) {
		    double a;
		    Bond_type *result1;
		    Particle_type *result2;
		    char result3;
		    Bond_type *result20;
		    Bond_type *result30;
		    unsigned int res;
		    unsigned int res0;
		    unsigned int res1;
		    unsigned int res2;
		    result1 = const_cast<Bond_type*>(Conformation_bonds_value(&it));
		    result2 = const_cast<Particle_type*>(Conformation_get_first_particle(C, result1));
		    result3 = Conformation_get_secondary_structure(C, 
								   result2
								   );
		    res = ForceFieldsParameters_get_dihedral_index(result3
								   , 0);
		    a = ForceFieldsParameters_dihedral_coefficients[res];
		    double b;
		    result1 = const_cast<Bond_type*>(Conformation_bonds_value(&it));
		    result2 = const_cast<Particle_type*>(Conformation_get_first_particle(C, result1));
		    AD_buffer::pushcharacter(result3);
		    result3 = Conformation_get_secondary_structure(C, 
								   result2
								   );
		    res0 = ForceFieldsParameters_get_dihedral_index(
								    result3
								    , 1);
		    b = ForceFieldsParameters_dihedral_coefficients[res0];
		    double c;
		    result1 = const_cast<Bond_type*>(Conformation_bonds_value(&it));
		    result2 = const_cast<Particle_type*>(Conformation_get_first_particle(C, result1));
		    AD_buffer::pushcharacter(result3);
		    result3 = Conformation_get_secondary_structure(C, 
								   result2
								   );
		    res1 = ForceFieldsParameters_get_dihedral_index(
								    result3
								    , 2);
		    c = ForceFieldsParameters_dihedral_coefficients[res1];
		    double d;
		    result1 = const_cast<Bond_type*>(Conformation_bonds_value(&it));
		    result2 = const_cast<Particle_type*>(Conformation_get_first_particle(C, result1));
		    AD_buffer::pushcharacter(result3);
		    result3 = Conformation_get_secondary_structure(C, 
								   result2
								   );
		    res2 = ForceFieldsParameters_get_dihedral_index(
								    result3
								    , 3);
		    d = ForceFieldsParameters_dihedral_coefficients[res2];
		    double cosine2;
		    result1 = const_cast<Bond_type*>(Conformation_bonds_value(&it));
		    result20 = const_cast<Bond_type*>(Conformation_bonds_from_particle_value(&jt))
		      ;
		    result30 = const_cast<Bond_type*>(Conformation_bonds_from_particle_value(&kt))
		      ;
		    cosine2 = 
		      InternalCoordinates_get_signed_squared_cosine_of_torsion_angle
		      (
		       C
		       , 
		       result1
		       , 
		       result20
		       , 
		       result30
		       )
		      ;
		    int sign_cosine = 0;
		    if (cosine2 > 0) {
		      AD_buffer::pushcontrol1b(0);
		      sign_cosine = 1;
		    } else if (cosine2 < 0) {
		      AD_buffer::pushcontrol1b(1);
		      sign_cosine = -1;
		    } else
		      AD_buffer::pushcontrol1b(1);
		    double cosine = sqrt(cosine2*sign_cosine)*sign_cosine;
		    double sine;
		    AD_buffer::pushreal8(d);
		    AD_buffer::pushreal8(cosine2);
		    AD_buffer::pushreal8(cosine);
		    AD_buffer::pushpointer8(result20);
		    AD_buffer::pushpointer8(result1);
		    AD_buffer::pushcharacter(result3);
		    AD_buffer::pushinteger4(sign_cosine);
		    AD_buffer::pushreal8(a);
		    AD_buffer::pushpointer8(result30);
		    AD_buffer::pushreal8(b);
		    AD_buffer::pushreal8(c);
		    AD_buffer::pushinteger4(res2);
		    AD_buffer::pushinteger4(res1);
		    AD_buffer::pushinteger4(res0);
		    AD_buffer::pushinteger4(res);
		    AD_buffer::pushcontrol1b(1);
		  } else
		    AD_buffer::pushcontrol1b(0);
		  adCount = adCount + 1;
		}
		AD_buffer::pushinteger4(adCount);
	      }
	      adCount0 = adCount0 + 1;
	    }
	    AD_buffer::pushinteger4(adCount0);
	  }
	  adCount1 = adCount1 + 1;
	}
	AD_buffer::pushinteger4(adCount1);
	energyb = 0.0;
	energyb = energyb + 
	  PotentialEnergy_get_torsion_angle_potential_energy_contributionb;
	PotentialEnergy_get_torsion_angle_potential_energy_contributionb = 0.0;
	AD_buffer::popinteger4(&adCount1);
	for (i = 1; i < adCount1+1; ++i)
	  if (i != 1) {
	    Bonds_from_particle_iterator jt_end;
	    Bond_type *result1;
	    Particle_type *result2;
	    Bonds_from_particle_iterator jt;
	    Particle_type_b *resb;
	    int i;
	    AD_buffer::popinteger4(&adCount0);
	    for (i = 1; i < adCount0+1; ++i)
	      if (i != 1) {
		Bonds_from_particle_iterator kt_end;
		Bond_type *result1;
		Particle_type *result2;
		Bond_type *result20;
		Bond_type *result3;
		Bonds_from_particle_iterator kt;
		Particle_type_b *resb;
		int i;
		AD_buffer::popinteger4(&adCount);
		for (i = 1; i < adCount+1; ++i)
		  if (i != 1) {
		    AD_buffer::popcontrol1b(&branch);
		    if (branch != 0) {
		      double a;
		      Bond_type *result1;
		      Particle_type *result2;
		      Particle_type_b *result2b;
		      char result3;
		      Bond_type *result20;
		      Bond_type *result30;
		      double b;
		      double c;
		      double d;
		      double cosine2;
		      double cosine2b;
		      int sign_cosine;
		      double cosine;
		      double cosineb;
		      double sine;
		      double sineb;
		      double tempb;
		      double tempb0;
		      unsigned int res;
		      unsigned int res0;
		      unsigned int res1;
		      unsigned int res2;
		      AD_buffer::popinteger4(&res) ;
		      AD_buffer::popinteger4(&res0) ;
		      AD_buffer::popinteger4(&res1) ;
		      AD_buffer::popinteger4(&res2) ;
		      AD_buffer::popreal8(&c);
		      AD_buffer::popreal8(&b);
		      AD_buffer::poppointer8(&result30);
		      AD_buffer::popreal8(&a);
		      AD_buffer::popinteger4(&sign_cosine);
		      AD_buffer::popcharacter(&result3);
		      AD_buffer::poppointer8(&result1);
		      AD_buffer::poppointer8(&result20);
		      AD_buffer::popreal8(&cosine);
		      AD_buffer::popreal8(&cosine2);
		      AD_buffer::popreal8(&d);
		      cosine2b = 0.0;
		      cosineb = 0.0;
		      sineb = 0.0;
		      tempb = c*energyb;
		      tempb0 = d*tempb/sqrt(2.);
		      cosineb = cosineb + tempb0 + (sign_cosine*4*
						    cosine2-3)*tempb + (a-b)*energyb;
		      sineb = sineb + tempb0;
		      if (1 - sign_cosine*cosine2 == 0.0)
			cosine2b = cosine2b + cosine*sign_cosine*4
			  *tempb;
		      else
			cosine2b = cosine2b + cosine*sign_cosine*4
			  *tempb - sign_cosine*sign_cosine*sineb
			  /(2.0*sqrt(1-sign_cosine*cosine2));
		      sineb = 0.0;
		      if (!(sign_cosine*cosine2==0.0))
			cosine2b = cosine2b + sign_cosine*
			  sign_cosine*cosineb/(2.0*sqrt(
							sign_cosine*cosine2));
		      cosineb = 0.0;
		      AD_buffer::popcontrol1b(&branch);
		      InternalCoordinates_get_signed_squared_cosine_of_torsion_angle_b
			(
			 C
			 , 
			 Cb
			 , 
			 result1
			 , 
			 result20
			 , 
			 result30
			 , 
			 cosine2b
			 )
			;
		      result2b = (Particle_type_b *)0;
		    }
		  }
		resb = (Particle_type_b *)0;
	      }
	    resb = (Particle_type_b *)0;
	  }
	energyb = 0.0;
      }

      /*
	Differentiation of PotentialEnergy_get_bonded_potential_energy_contribution in reverse (adjoint) mode (with options no!SpareInits p8):
	gradient     of useful results: *C.particles[0:69-1].coordinates[0:3-1]
	PotentialEnergy_get_bonded_potential_energy_contribution
	with respect to varying inputs: *C.particles[0:69-1].coordinates[0:3-1]
	Plus diff mem management of: *C.particles[0:69-1].coordinates:in
      */
      static void PotentialEnergy_get_bonded_potential_energy_contribution_b(const 
								      Conformation_type *C, Conformation_type_b *Cb, double 
								      PotentialEnergy_get_bonded_potential_energy_contributionb) {
	double result1;
	double result1b;
	double result2;
	double result2b;
	double result3;
	double result3b;
	double PotentialEnergy_get_bonded_potential_energy_contribution;
	result1b = 0.0;
	result2b = 0.0;
	result3b = 0.0;
	result1b = result1b + 
	  PotentialEnergy_get_bonded_potential_energy_contributionb;
	result2b = result2b + 
	  PotentialEnergy_get_bonded_potential_energy_contributionb;
	result3b = result3b + 
	  PotentialEnergy_get_bonded_potential_energy_contributionb;
	PotentialEnergy_get_bonded_potential_energy_contributionb = 0.0;
	PotentialEnergy_get_torsion_angle_potential_energy_contribution_b(C, Cb, 
									  result3b
									  );
	PotentialEnergy_get_bond_angle_potential_energy_contribution_b(C, Cb, 
								       result2b);
	PotentialEnergy_get_bond_length_potential_energy_contribution_b(C, Cb, 
									result1b);
      }

      /*
	Differentiation of PotentialEnergy_get_van_der_Waals_potential_energy_contribution in reverse (adjoint) mode (with options no!SpareInits p8):
	gradient     of useful results: PotentialEnergy_get_van_der_Waals_potential_energy_contribution
	with respect to varying inputs: *C.particles[0:69-1].coordinates[0:3-1]
	Plus diff mem management of: *C.particles[0:69-1].coordinates:in
      */
      static void PotentialEnergy_get_van_der_Waals_potential_energy_contribution_b(const 
									     Conformation_type *C, Conformation_type_b *Cb, double 
									     PotentialEnergy_get_van_der_Waals_potential_energy_contributionb) {
	double e;
	double eb;
	Particles_iterator it_end;
	Particles_iterator_b it_endb;
	int result1;
	Particle_type *result2;
	Particle_type_b *result2b;
	Particle_type *result3;
	Particle_type_b *result3b;
	int result4;
	int res;
	int adCount;
	int i;
	int branch;
	int res0;
	int adCount0;
	int i0;
	double PotentialEnergy_get_van_der_Waals_potential_energy_contribution;
	it_end = Conformation_particles_end_fwd(C, Cb, &it_endb);
	Particles_iterator it;
	Particles_iterator_b itb;
	Particles_iterator jt;
	Particles_iterator_b jtb;
	adCount0 = 1;
	for (it = Conformation_particles_begin_fwd(C, Cb, &itb); 
	     res0 = Conformation_particles_are_equal(&it, &it_end), !res0; 
	     Conformation_particles_increment_fwd(&it, &itb)) {
	  adCount = 1;
	  for (jtb = itb, jt = it; 
	       res = Conformation_particles_are_equal(&jt, &it_end), !res; 
	       Conformation_particles_increment_fwd(&jt, &jtb)) {
	    result1 = Conformation_particles_are_equal(&it, &jt);
	    result2 = const_cast<Particle_type*>(Conformation_particles_value(&it));
	    result3 = const_cast<Particle_type*>(Conformation_particles_value(&jt));
	    result4 = Conformation_are_bonded(C, result2, result3);
	    if (!result1 && !result4) {
	      double distance6;
	      Particle_type *result1;
	      Particle_type *result2;
	      char result20;
	      Particle_type *result3;
	      char result4;
	      unsigned int result5;
	      Particle_type *result6;
	      char result7;
	      Particle_type *result8;
	      char result9;
	      unsigned int result10;
	      Particle_type_b *result1b;
	      Particle_type_b *result2b0;
	      result1 = Conformation_particles_value_fwd(&it, &itb, &
							 result1b);
	      result2 = Conformation_particles_value_fwd(&jt, &jtb, &
							 result2b0);
	      distance6 = InternalCoordinates_get_squared_distance(C, 
								   result1, 
								   result2);
	      AD_buffer::pushreal8(distance6);
	      distance6 = distance6*(distance6*distance6);
	      result1 = const_cast<Particle_type*>(Conformation_particles_value(&it));
	      result20 = Conformation_get_particle_name(C, result1);
	      result3 = const_cast<Particle_type*>(Conformation_particles_value(&jt));
	      result4 = Conformation_get_particle_name(C, result3);
	      result5 = ForceFieldsParameters_get_Lennard_Jones_index(
								      result20
								      , 
								      result4
								      );
	      result6 = const_cast<Particle_type*>(Conformation_particles_value(&it));
	      result7 = Conformation_get_particle_name(C, result6);
	      result8 = const_cast<Particle_type*>(Conformation_particles_value(&jt));
	      result9 = Conformation_get_particle_name(C, result8);
	      result10 = ForceFieldsParameters_get_Lennard_Jones_index(
								       result7
								       , 
								       result9
								       );
	      AD_buffer::pushinteger4(result10);
	      AD_buffer::pushpointer8(result2);
	      AD_buffer::pushreal8(distance6);
	      AD_buffer::pushinteger4(result5);
	      AD_buffer::pushpointer8(result1);
	      AD_buffer::pushpointer8(result1b);
	      AD_buffer::pushpointer8(result2b0);
	      AD_buffer::pushcontrol1b(1);
	    } else
	      AD_buffer::pushcontrol1b(0);
	    adCount = adCount + 1;
	  }
	  AD_buffer::pushinteger4(adCount);
	  adCount0 = adCount0 + 1;
	}
	AD_buffer::pushinteger4(adCount0);
	eb = 0.0;
	eb = eb + 4*
	  PotentialEnergy_get_van_der_Waals_potential_energy_contributionb;
	PotentialEnergy_get_van_der_Waals_potential_energy_contributionb = 0.0;
	AD_buffer::popinteger4(&adCount0);
	for (i0 = 1; i0 < adCount0+1; ++i0)
	  if (i0 != 1) {
	    Conformation_particles_increment_bwd(&it, &itb);
	    AD_buffer::popinteger4(&adCount);
	    for (i = 1; i < adCount+1; ++i)
	      if (i != 1) {
		Conformation_particles_increment_bwd(&jt, &jtb);
		AD_buffer::popcontrol1b(&branch);
		if (branch != 0) {
		  double distance6;
		  double distance6b;
		  Particle_type *result1;
		  Particle_type_b *result1b;
		  Particle_type *result2;
		  Particle_type_b *result2b0;
		  char result20;
		  Particle_type *result3;
		  char result4;
		  unsigned int result5;
		  Particle_type *result6;
		  char result7;
		  Particle_type *result8;
		  char result9;
		  unsigned int result10;
		  double temp;
		  AD_buffer::poppointer8(&result2b0);
		  AD_buffer::poppointer8(&result1b);
		  AD_buffer::poppointer8(&result1);
		  AD_buffer::popinteger4(&result5);
		  AD_buffer::popreal8(&distance6);
		  AD_buffer::poppointer8(&result2);
		  AD_buffer::popinteger4(&result10);
		  distance6b = 0.0;
		  temp = 
		    ForceFieldsParameters_Lennard_Jones_repulsive_constants
		    [result5]/distance6;
		  distance6b = distance6b + (-((
						ForceFieldsParameters_Lennard_Jones_attractive_constants
						[result10]+temp)/(distance6*distance6))-temp/(
											      distance6*distance6))*eb;
		  AD_buffer::popreal8(&distance6);
		  distance6b = 3*(distance6*distance6)*distance6b;
		  InternalCoordinates_get_squared_distance_b(C, result1
							     , result1b
							     , result2, 
							     result2b0, 
							     distance6b)
		    ;
		  Conformation_particles_value_bwd(&jt, &jtb, result2b0)
		    ;
		  Conformation_particles_value_bwd(&it, &itb, result1b);
		}
		result3b = (Particle_type_b *)0;
		result2b = (Particle_type_b *)0;
	      }
	    itb = jtb;
	  }
	Conformation_particles_begin_bwd(C, Cb, itb);
	Conformation_particles_end_bwd(C, Cb, it_endb);
	eb = 0.0;
      }

      /*
	Differentiation of PotentialEnergy_get_non_bonded_potential_energy_contribution in reverse (adjoint) mode (with options no!SpareInits p8):
	gradient     of useful results: PotentialEnergy_get_non_bonded_potential_energy_contribution
	with respect to varying inputs: *C.particles[0:69-1].coordinates[0:3-1]
	Plus diff mem management of: *C.particles[0:69-1].coordinates:in
      */
      static void PotentialEnergy_get_non_bonded_potential_energy_contribution_b(const 
									  Conformation_type *C, Conformation_type_b *Cb, double 
									  PotentialEnergy_get_non_bonded_potential_energy_contributionb) {
	double result1;
	double result1b;
	double result2;
	double PotentialEnergy_get_non_bonded_potential_energy_contribution;
	result1b = 0.0;
	result1b = result1b + 
	  PotentialEnergy_get_non_bonded_potential_energy_contributionb;
	PotentialEnergy_get_non_bonded_potential_energy_contributionb = 0.0;
	PotentialEnergy_get_van_der_Waals_potential_energy_contribution_b(C, Cb, 
									  result1b
									  );
      }

      /*
	Differentiation of PotentialEnergy_get_potential_energy in reverse (adjoint) mode (with options no!SpareInits p8):
	gradient     of useful results: PotentialEnergy_get_potential_energy
	with respect to varying inputs: *C.particles[0:69-1].coordinates[0:3-1]
	RW status of diff variables: PotentialEnergy_get_potential_energy:in-killed
	*C.particles[0:69-1].coordinates[0:3-1]:out
	Plus diff mem management of: *C.particles[0:69-1].coordinates:in
      */
      static void PotentialEnergy_get_potential_energy_b(const Conformation_type *C, 
						  Conformation_type_b *Cb, double PotentialEnergy_get_potential_energyb)
      {
	double result1;
	double result1b;
	double result2;
	double result2b;
	double PotentialEnergy_get_potential_energy;
	result1b = 0.0;
	result2b = 0.0;
	result1b = result1b + PotentialEnergy_get_potential_energyb;
	result2b = result2b + PotentialEnergy_get_potential_energyb;
	PotentialEnergy_get_potential_energyb = 0.0;
	PotentialEnergy_get_non_bonded_potential_energy_contribution_b(C, Cb, 
								       result2b);
	PotentialEnergy_get_bonded_potential_energy_contribution_b(C, Cb, result1b
								   );
      }

      inline void operator()(double * const C, double * G)const
      {
	Conformation_type Ca;
	Conformation_type_b Cb;
	Conformation_type_b Cd;
	double res, resd, respeps, resmeps, resb, saveval, eps, diffdiv;
	int testi,testj ;
	double ddres[69][3], tgtres[69][3] ;
	double* coords = new double[207];
	for(unsigned j = 0; j < 69; j++)
	  {
	    double x = C[3*j];
	    double y = C[3*j+1];
	    double z = C[3*j+2];
	    Ca.particles[j].index = j;
	    Ca.particles[j].coordinates[0] = x;
	    Ca.particles[j].coordinates[1] = y;
	    Ca.particles[j].coordinates[2] = z;
	    Ca.particles[j].particle_name = Conformation_particle_name[j];
	    Ca.particles[j].secondary_structure_name = Conformation_secondary_structure[j];
	    Cb.particles[j].coordinates[0] = 0.0 ;
	    Cb.particles[j].coordinates[1] = 0.0 ;
	    Cb.particles[j].coordinates[2] = 0.0 ;
	    Cd.particles[j].coordinates[0] = 0.0 ;
	    Cd.particles[j].coordinates[1] = 0.0 ;
	    Cd.particles[j].coordinates[2] = 0.0 ;
	    if(j > 0)
	      {
		Ca.bonds[j-1].first  = j-1;
		Ca.bonds[j-1].second = j;
	      }
	  }
      
	resb = 1.0 ;
	PotentialEnergy_get_potential_energy_b(&Ca, &Cb, resb) ;

	for(unsigned j = 0; j < 69; j++)
	  {
	    G[3*j] = Cb.particles[j].coordinates[0];
	    G[3*j+1] = Cb.particles[j].coordinates[1];
	    G[3*j+2] = Cb.particles[j].coordinates[2];
	  }

      }

    };//end class T_Molecular_potential_energy_gradient

    template <class MolecularCovalentStructure, class MolecularForceFieldsParameters>
    const unsigned T_Molecular_potential_energy_gradient<MolecularCovalentStructure, MolecularForceFieldsParameters>::Conformation_number_of_particle_types = 3;

    template <class MolecularCovalentStructure, class MolecularForceFieldsParameters>
    const unsigned T_Molecular_potential_energy_gradient<MolecularCovalentStructure, MolecularForceFieldsParameters>::Conformation_number_of_sse_types = 3;

    template <class MolecularCovalentStructure, class MolecularForceFieldsParameters>
    const unsigned T_Molecular_potential_energy_gradient<MolecularCovalentStructure, MolecularForceFieldsParameters>::Conformation_number_of_particles = 69;
      
    template <class MolecularCovalentStructure, class MolecularForceFieldsParameters>
    const char T_Molecular_potential_energy_gradient<MolecularCovalentStructure, MolecularForceFieldsParameters>::Conformation_particle_name[69] =
	{'B','B','B','B','B','B','B','B','B','N','N','N','L','B','L','B','L','B','L','B','N','N','N','B','B','B','B','B','B','B','B','B','N','N','N','L','B','L','B','L','B','L','B','N','N','N','B','B','B','B','B','B','B','B','B','N','N','N','L','B','L','B','L','B','L','B','L','B','L'};
    
    template <class MolecularCovalentStructure, class MolecularForceFieldsParameters>
    const char T_Molecular_potential_energy_gradient<MolecularCovalentStructure, MolecularForceFieldsParameters>::Conformation_secondary_structure[69] =
	{'E','E','E','E','E','E','E','T','T','T','T','E','E','E','E','E','E','E','T','T','T','T','E','E','E','E','E','E','E','E','T','T','T','T','E','E','E','E','E','E','E','T','T','T','T','E','E','E','E','E','E','E','E','T','T','T','T','E','E','E','E','E','E','E','E','E','E','E','E'};

    template <class MolecularCovalentStructure, class MolecularForceFieldsParameters>
    const double T_Molecular_potential_energy_gradient<MolecularCovalentStructure, MolecularForceFieldsParameters>::ForceFieldsParameters_equilibrium_bond_length[9] =
      {
	1, 1, 1,
	1, 1, 1,
	1, 1, 1
      };
    template <class MolecularCovalentStructure, class MolecularForceFieldsParameters>
    const double T_Molecular_potential_energy_gradient<MolecularCovalentStructure, MolecularForceFieldsParameters>::ForceFieldsParameters_bond_length_force_constant = 231.2/2;
      
    template <class MolecularCovalentStructure, class MolecularForceFieldsParameters>
    const double T_Molecular_potential_energy_gradient<MolecularCovalentStructure, MolecularForceFieldsParameters>::ForceFieldsParameters_equilibrium_bond_angle[27] =
	{
	  1.8326, 1.8326, 1.8326,
	  1.8326, 1.8326, 1.8326,
	  1.8326, 1.8326, 1.8326,
	  
	  1.8326, 1.8326, 1.8326,
	  1.8326, 1.8326, 1.8326,
	  1.8326, 1.8326, 1.8326,
	  
	  1.8326, 1.8326, 1.8326,
	  1.8326, 1.8326, 1.8326,
	  1.8326, 1.8326, 1.8326	  
	};
    
    template <class MolecularCovalentStructure, class MolecularForceFieldsParameters>
    const double T_Molecular_potential_energy_gradient<MolecularCovalentStructure, MolecularForceFieldsParameters>::ForceFieldsParameters_bond_angle_force_constant = 20 / 2;
    
    template <class MolecularCovalentStructure, class MolecularForceFieldsParameters>
    const double T_Molecular_potential_energy_gradient<MolecularCovalentStructure, MolecularForceFieldsParameters>::ForceFieldsParameters_dihedral_coefficients[12] =
      {
	1.2, 0, 1.2, 0,
	1.2, 0, 1.2, 0,
	0  , 0, 0.2, 0
      };
  
    template <class MolecularCovalentStructure, class MolecularForceFieldsParameters>
    const unsigned T_Molecular_potential_energy_gradient<MolecularCovalentStructure, MolecularForceFieldsParameters>::ForceFieldsParameters_DIHEDRAL_DEGREE = 3;
    
    template <class MolecularCovalentStructure, class MolecularForceFieldsParameters>
    const double T_Molecular_potential_energy_gradient<MolecularCovalentStructure, MolecularForceFieldsParameters>::ForceFieldsParameters_equilibrium_torsion_angle[81] =
      {
      	  
	1.8326, 1.8326, 1.8326,
	1.8326, 1.8326, 1.8326,
	1.8326, 1.8326, 1.8326,
	  
	1.8326, 1.8326, 1.8326,
	1.8326, 1.8326, 1.8326,
	1.8326, 1.8326, 1.8326,
	  
	1.8326, 1.8326, 1.8326,
	1.8326, 1.8326, 1.8326,
	1.8326, 1.8326, 1.8326	  
	,
      	  
	1.8326, 1.8326, 1.8326,
	1.8326, 1.8326, 1.8326,
	1.8326, 1.8326, 1.8326,
	  
	1.8326, 1.8326, 1.8326,
	1.8326, 1.8326, 1.8326,
	1.8326, 1.8326, 1.8326,
	  
	1.8326, 1.8326, 1.8326,
	1.8326, 1.8326, 1.8326,
	1.8326, 1.8326, 1.8326	  
	,
      	  
	1.8326, 1.8326, 1.8326,
	1.8326, 1.8326, 1.8326,
	1.8326, 1.8326, 1.8326,
	  
	1.8326, 1.8326, 1.8326,
	1.8326, 1.8326, 1.8326,
	1.8326, 1.8326, 1.8326,
	  
	1.8326, 1.8326, 1.8326,
	1.8326, 1.8326, 1.8326,
	1.8326, 1.8326, 1.8326
      	  
      };
    
    template <class MolecularCovalentStructure, class MolecularForceFieldsParameters>
    const double T_Molecular_potential_energy_gradient<MolecularCovalentStructure, MolecularForceFieldsParameters>::ForceFieldsParameters_torsion_angle_force_constant = 0;

    template <class MolecularCovalentStructure, class MolecularForceFieldsParameters>
    const double T_Molecular_potential_energy_gradient<MolecularCovalentStructure, MolecularForceFieldsParameters>::ForceFieldsParameters_Lennard_Jones_attractive_constants[9] =
      {
	-1.  , 2./3., 0.,
	2./3., 2./3., 0.,
	0.   , 0.   , 0.
      };
    
    template <class MolecularCovalentStructure, class MolecularForceFieldsParameters>
    const double T_Molecular_potential_energy_gradient<MolecularCovalentStructure, MolecularForceFieldsParameters>::ForceFieldsParameters_Lennard_Jones_repulsive_constants[9] =
      {
	1.   , 2./3., 1.,
	2./3., 2./3., 1.,
	1.   , 1.   , 1.	
      };

  }//end namespace CSB
  
}//end namespace SBL

#endif
