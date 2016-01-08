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
#ifndef _SBL_CSB_MOLECULAR_POTENTIAL_ENERGY_HPP_
#define _SBL_CSB_MOLECULAR_POTENTIAL_ENERGY_HPP_


/**
   \file Molecular_potential_energy.hpp
   \brief Potential energy calculation of a molecular conformation from its covalent structure.
   \author Frederic Cazals and Tom Dreyfus
   \details
   <b>Namespace</b>: CSB\n

  <b>Dependency level</b>: 0\n
 
   <b>Dependency list</b> : None\n

   <b>External Dependency list</b> : 

   \li CGAL
*/

#ifndef _CGAL_CARTESIAN_D_H_
#define _CGAL_CARTESIAN_D_H_
#include <CGAL/Cartesian_d.h>
#endif

#ifndef _SBL_CSB_MOLECULAR_INTERNAL_COORDINATES_HPP_
#include <SBL/CSB/Molecular_internal_coordinates.hpp>
#endif

#ifndef _STL_VECTOR_
#define _STL_VECTOR_
#include <vector>
#endif

#ifndef _CGAL_UTILITY_H_
#define _CGAL_UTILITY_H_
#include <CGAL/utility.h>
#endif

#ifndef _CGAL_NUMBER_UTILS_H_
#define _CGAL_NUMBER_UTILS_H_
#include <CGAL/number_utils.h>
#endif

//TODO: we create a Molecular_covalent_structure class, that contains
//a boost graph representing the covalent structure of a
//conformation. The internal coordinates should be encoded within this
//class.

namespace SBL
{
  namespace CSB
  {

    //List of classes
    template <class ConformationTraits> class T_Get_molecular_conformation_particle_name_default;
    template <class ConformationTraits> class T_Get_molecular_conformation_secondary_structure_default;
    template <class ConformationTraits,
	      class MolecularForceFieldsParameters,
	      class GetMolecularConformationParticleName,
	      class GetMolecularConformationSecondaryStructure>               class T_Molecular_bonded_potential_energy_default;
    template <class ConformationTraits,
	      class MolecularForceFieldsParameters, 
	      class GetMolecularConformationParticleName>                     class T_Molecular_non_bonded_potential_energy_default;
    template <class ConformationTraits, class MolecularForceFieldsParameters,
	      class MolecularBondedPotentialEnergy,
	      class MolecularNonBondedPotentialEnergy>                        class T_Molecular_potential_energy;

    
    /**
       \sbl_add_package_internal_class{Molecular_potential_energy,
       \class T_Get_molecular_conformation_particle_name_default
     
       \brief Default accessor to access the name of a particle within a conformation.

       \details Default accessor to access the name of a particle within a conformation.

       \tparam ConformationTraits Traits class defining the Conformation type.
       }
    */
    template <class ConformationTraits>
    class T_Get_molecular_conformation_particle_name_default
    {
    public:
      inline typename ConformationTraits::Particle_info::Particle_name operator()(const typename ConformationTraits::Conformation_type& C,
										  typename ConformationTraits::Particle_type p)
      {
	return ConformationTraits::get_particle_info(C, p).particle_name;
      }
    };//end T_Get_molecular_conformation_particle_name_default
    
    
    /**
       \sbl_add_package_internal_class{Molecular_potential_energy,
       \class T_Get_molecular_conformation_secondary_structure_default
     
       \brief Default accessor to access the secondary structure element name associated with a particle within a conformation.

       \details Default accessor to access the secondary structure element name associated with a particle within a conformation.

       \tparam ConformationTraits Traits class defining the Conformation type.
       }
    */
    template <class ConformationTraits>
    class T_Get_molecular_conformation_secondary_structure_default
    {
    public:
      inline typename ConformationTraits::Particle_info::Secondary_structure_name operator()(const typename ConformationTraits::Conformation_type& C,
											     typename ConformationTraits::Particle_type p)
      {
	return ConformationTraits::get_particle_info(C, p).secondary_structure_name;
      }
    };//end T_Get_molecular_conformation_particle_name_default

    /**
       \sbl_add_package_main_class{Molecular_potential_energy,T_Molecular_bonded_potential_energy_default,
       
       Default calculation of the bonded part of potential energy., 

       \details It uses equilibrium bond lengths\, bond angles and torsion angles for calculating the potential energy.

       \tparam ConformationTraits Traits class defining the Conformation type.

       \tparam MolecularForceFieldsParameters Model of parameters used for defining the equilibrium bond lengths\, bond angles and torsion angles.

       \tparam GetMolecularConformationParticleName Accessor to the name of a particle (default is SBL::CSB::T_Get_molecular_conformation_particle_name_default)

       \tparam GetMolecularConformationSecondaryStructure Accessor to the secondary structure element name associated to a particle (default is SBL::CSB::T_Get_molecular_conformation_secondary_structure_default)
}
    */    
    template <class ConformationTraits,
	      class MolecularForceFieldsParameters, 
	      class GetMolecularConformationParticleName = T_Get_molecular_conformation_particle_name_default<ConformationTraits>,
	      class GetMolecularConformationSecondaryStructure = T_Get_molecular_conformation_secondary_structure_default<ConformationTraits> >
    class T_Molecular_bonded_potential_energy_default
    {

      typedef T_Molecular_bonded_potential_energy_default<ConformationTraits,
							  MolecularForceFieldsParameters,
							  GetMolecularConformationParticleName,
							  GetMolecularConformationSecondaryStructure>           Self;
  
      typedef SBL::CSB::T_Molecular_internal_coordinates<ConformationTraits>                                    Molecular_internal_coordinates;

      typedef typename ConformationTraits::FT                                                                   FT;

      typedef typename ConformationTraits::Conformation_type                                                   Conformation_type;

      typedef typename ConformationTraits::Particle_type                                                       Particle_type;

      typedef typename ConformationTraits::Bond_type                                                           Bond_type;

    private:
  
      Molecular_internal_coordinates m_get_int_coords;

    public:

      inline bool are_bonded(const Conformation_type& C, Bond_type u, Bond_type v)const;

      inline bool are_bonded(const Conformation_type& C, Bond_type u, Bond_type v, Bond_type w)const;

    public:

      inline FT operator()(const Conformation_type& C)const;

      //Iterate over all pairs of atoms that are connected by chemical
      //bond and add the corresponding energy contribution.
      inline FT get_bond_length_potential_energy_contribution(const Conformation_type& C)const;

      inline FT get_bond_angle_potential_energy_contribution(const Conformation_type& C)const;

      inline FT get_torsion_angle_potential_energy_contribution(const Conformation_type& C)const;

    };//end class T_Molecular_bonded_potential_energy_default

    

    /**
       \sbl_add_package_main_class{Molecular_potential_energy, T_Molecular_non_bonded_potential_energy_default,
       
       Default calculation of the non bonded part of potential energy., 

       \details It includes electrostatic potential and van der Waals potential.

       \tparam ConformationTraits Traits class defining the Conformation type.

       \tparam MolecularForceFieldsParameters Model of parameters used for defining the equilibrium bond lengths\, bond angles and torsion angles.

       \tparam GetMolecularConformationParticleName Accessor to the name of a particle (default is SBL::CSB::T_Get_molecular_conformation_particle_name_default)
}
    */   
    template <class ConformationTraits,
	      class MolecularForceFieldsParameters, 
	      class GetMolecularConformationParticleName = T_Get_molecular_conformation_particle_name_default<ConformationTraits> >
    class T_Molecular_non_bonded_potential_energy_default
    {

      typedef T_Molecular_non_bonded_potential_energy_default<ConformationTraits, MolecularForceFieldsParameters,
							      GetMolecularConformationParticleName>                 Self;
  
      typedef SBL::CSB::T_Molecular_internal_coordinates<ConformationTraits>                                        Molecular_internal_coordinates;

      typedef typename ConformationTraits::FT                                                                       FT;

      typedef typename ConformationTraits::Conformation_type                                                        Conformation_type;

    private:
  
      Molecular_internal_coordinates m_get_int_coords;

    public:

      inline FT operator()(const Conformation_type& C)const;

      inline FT get_electrostatic_potential_energy_contribution(const Conformation_type& C)const;

      inline FT get_van_der_Waals_potential_energy_contribution(const Conformation_type& C)const;


    };//end class T_Molecular_non_bonded_potential_energy_default
    
    /**
       \sbl_add_package_main_class{Molecular_potential_energy, T_Molecular_potential_energy,
       
       Calculation of the potential energy of a given conformation., 

       \details It sums two distinct components\, namely the bonded part of the potential\, and the non bonded part of the potentiel.

       \tparam ConformationTraits Traits class defining the Conformation type.

       \tparam MolecularForceFieldsParameters Model of parameters used for defining the equilibrium bond lengths\, bond angles and torsion angles.

       \tparam MolecularBondedPotentialEnergy Functor returning the bonded part of the potential energy (default is SBL::CSB::T_Molecular_bonded_potential_energy_default)

       \tparam MolecularBondedPotentialEnergy Functor returning the non bonded part of the potential energy (default is SBL::CSB::T_Molecular_non_bonded_potential_energy_default)
}
    */      
    template <class ConformationTraits,
	      class MolecularForceFieldsParameters,
	      class MolecularBondedPotentialEnergy = SBL::CSB::T_Molecular_bonded_potential_energy_default<ConformationTraits, MolecularForceFieldsParameters>,
	      class MolecularNonBondedPotentialEnergy = SBL::CSB::T_Molecular_non_bonded_potential_energy_default<ConformationTraits, MolecularForceFieldsParameters> >
    class T_Molecular_potential_energy
    {

    public:

      typedef T_Molecular_potential_energy<ConformationTraits, MolecularForceFieldsParameters,
					   MolecularBondedPotentialEnergy,
					   MolecularNonBondedPotentialEnergy>                    Self;

      typedef typename ConformationTraits::FT                                                   FT;
  
      typedef typename ConformationTraits::Conformation_type                                    Conformation_type;

    public:

      inline FT operator()(const Conformation_type& C)const;
      
      inline FT get_bonded_potential_energy_contribution(const Conformation_type& C)const;

      inline FT get_non_bonded_potential_energy_contribution(const Conformation_type& C)const;
  
    };//end class T_Molecular_potential_energy

    template <class ConformationTraits, class MolecularForceFieldsParameters,
	      class GetMolecularConformationParticleName, class GetMolecularConformationSecondaryStructure> 
    bool
    T_Molecular_bonded_potential_energy_default<ConformationTraits, MolecularForceFieldsParameters,
						GetMolecularConformationParticleName, GetMolecularConformationSecondaryStructure>::
    are_bonded(const Conformation_type& C, Bond_type u, Bond_type v)const
    {
      return ConformationTraits::get_particles(C, u).second == ConformationTraits::get_particles(C, v).first &&
	ConformationTraits::get_particles(C, u).first != ConformationTraits::get_particles(C, v).second &&
	ConformationTraits::are_bonded(C, ConformationTraits::get_particles(C, u).first,
				       ConformationTraits::get_particles(C, u).second) &&
	ConformationTraits::are_bonded(C, ConformationTraits::get_particles(C, v).first,
				       ConformationTraits::get_particles(C, v).second);
    }

    template <class ConformationTraits, class MolecularForceFieldsParameters,
	      class GetMolecularConformationParticleName, class GetMolecularConformationSecondaryStructure> 
    bool
    T_Molecular_bonded_potential_energy_default<ConformationTraits, MolecularForceFieldsParameters,
						GetMolecularConformationParticleName, GetMolecularConformationSecondaryStructure>::
    are_bonded(const Conformation_type& C, Bond_type u, Bond_type v, Bond_type w)const
    {
      return ConformationTraits::get_particles(C, u).first != ConformationTraits::get_particles(C, w).second &&
	this->are_bonded(C, u, v) && this->are_bonded(C, v, w);
    }

    template <class ConformationTraits, class MolecularForceFieldsParameters,
	      class GetMolecularConformationParticleName, class GetMolecularConformationSecondaryStructure> 
    typename T_Molecular_bonded_potential_energy_default<ConformationTraits, MolecularForceFieldsParameters,
							 GetMolecularConformationParticleName, GetMolecularConformationSecondaryStructure>::FT
    T_Molecular_bonded_potential_energy_default<ConformationTraits, MolecularForceFieldsParameters,
						GetMolecularConformationParticleName, GetMolecularConformationSecondaryStructure>::
    operator()(const Conformation_type& C)const
    {
      return
	this->get_bond_length_potential_energy_contribution(C)   +
	this->get_bond_angle_potential_energy_contribution(C)    +
	this->get_torsion_angle_potential_energy_contribution(C);
    }

    template <class ConformationTraits, class MolecularForceFieldsParameters,
	      class GetMolecularConformationParticleName, class GetMolecularConformationSecondaryStructure> 
    typename T_Molecular_bonded_potential_energy_default<ConformationTraits, MolecularForceFieldsParameters,
							 GetMolecularConformationParticleName, GetMolecularConformationSecondaryStructure>::FT
    T_Molecular_bonded_potential_energy_default<ConformationTraits, MolecularForceFieldsParameters,
						GetMolecularConformationParticleName, GetMolecularConformationSecondaryStructure>::
    get_bond_length_potential_energy_contribution(const Conformation_type& C)const
    {      
      FT e = 0;
      for(typename ConformationTraits::Bonds_iterator it = ConformationTraits::bonds_begin(C); it != ConformationTraits::bonds_end(C); it++)
	{
	  FT d = this->m_get_int_coords.get_distance(C,
						     ConformationTraits::get_particles(C, *it).first,
						     ConformationTraits::get_particles(C, *it).second) -
	    MolecularForceFieldsParameters::equilibrium_bond_length
	    [GetMolecularConformationParticleName()(C, ConformationTraits::get_particles(C, *it).first)]
	    [GetMolecularConformationParticleName()(C, ConformationTraits::get_particles(C, *it).second)];
	  e += d*d;
	}
      return e*MolecularForceFieldsParameters::bond_length_force_constant;
    }

    template <class ConformationTraits, class MolecularForceFieldsParameters,
	      class GetMolecularConformationParticleName, class GetMolecularConformationSecondaryStructure> 
    typename T_Molecular_bonded_potential_energy_default<ConformationTraits, MolecularForceFieldsParameters,
							 GetMolecularConformationParticleName, GetMolecularConformationSecondaryStructure>::FT
    T_Molecular_bonded_potential_energy_default<ConformationTraits, MolecularForceFieldsParameters,
						GetMolecularConformationParticleName, GetMolecularConformationSecondaryStructure>::
    get_bond_angle_potential_energy_contribution(const Conformation_type& C)const
    {    
      FT e = 0;
      for(typename ConformationTraits::Bonds_iterator it = ConformationTraits::bonds_begin(C); it != ConformationTraits::bonds_end(C); it++)
	for(typename ConformationTraits::Bonds_from_particle_iterator jt = ConformationTraits::bonds_begin(C, ConformationTraits::get_particles(C, *it).second);
	    jt != ConformationTraits::bonds_end(C, ConformationTraits::get_particles(C, *it).second); jt++)
	  if(this->are_bonded(C, *it, *jt))
	{
	  FT d = this->m_get_int_coords.get_bond_angle(C, *it, *jt) -
	    MolecularForceFieldsParameters::equilibrium_bond_angle
	    [GetMolecularConformationParticleName()(C, ConformationTraits::get_particles(C, *it).first)]
	    [GetMolecularConformationParticleName()(C, ConformationTraits::get_particles(C, *it).second)]
	    [GetMolecularConformationParticleName()(C, ConformationTraits::get_particles(C, *jt).second)];
	   e += d*d;
	}
      return e*MolecularForceFieldsParameters::bond_angle_force_constant;
    }

    template <class ConformationTraits, class MolecularForceFieldsParameters,
    	      class GetMolecularConformationParticleName, class GetMolecularConformationSecondaryStructure> 
    typename T_Molecular_bonded_potential_energy_default<ConformationTraits, MolecularForceFieldsParameters,
    							 GetMolecularConformationParticleName, GetMolecularConformationSecondaryStructure>::FT
    T_Molecular_bonded_potential_energy_default<ConformationTraits, MolecularForceFieldsParameters,
    						GetMolecularConformationParticleName, GetMolecularConformationSecondaryStructure>::
    get_torsion_angle_potential_energy_contribution(const Conformation_type& C)const
    {
      //This calculation differs from the calculations from wikipedia
      //on protein potential energy calculations.

      //investigations....

      //I found at http://lammps.sandia.gov/doc/dihedral_helix.html a
      //similar formula but with only 3 terms instead of 4 (the first
      //term does not exist).
      
      FT energy = 0;
      for(typename ConformationTraits::Bonds_iterator it = ConformationTraits::bonds_begin(C); it != ConformationTraits::bonds_end(C); it++)
    	for(typename ConformationTraits::Bonds_from_particle_iterator jt = ConformationTraits::bonds_begin(C, ConformationTraits::get_particles(C, *it).second);
    	    jt != ConformationTraits::bonds_end(C, ConformationTraits::get_particles(C, *it).second); jt++)
    	  for(typename ConformationTraits::Bonds_from_particle_iterator kt = ConformationTraits::bonds_begin(C, ConformationTraits::get_particles(C, *jt).second);
    	      kt != ConformationTraits::bonds_end(C, ConformationTraits::get_particles(C, *jt).second); kt++)
    	    if(this->are_bonded(C, *it, *jt, *kt))
    	      {
    		FT a = MolecularForceFieldsParameters::dihedral_coefficients[GetMolecularConformationSecondaryStructure()(C, ConformationTraits::get_particles(C, *it).first)][0];
    		FT b = MolecularForceFieldsParameters::dihedral_coefficients[GetMolecularConformationSecondaryStructure()(C, ConformationTraits::get_particles(C, *it).first)][1];
    		FT c = MolecularForceFieldsParameters::dihedral_coefficients[GetMolecularConformationSecondaryStructure()(C, ConformationTraits::get_particles(C, *it).first)][2];
    		FT d = MolecularForceFieldsParameters::dihedral_coefficients[GetMolecularConformationSecondaryStructure()(C, ConformationTraits::get_particles(C, *it).first)][3];
    		FT cosine2 = this->m_get_int_coords.get_signed_squared_cosine_of_torsion_angle(C, *it, *jt, *kt);
    		FT cosine  = CGAL::sqrt(CGAL::abs(cosine2))*CGAL::sign(cosine2);
    		FT sine    = CGAL::sqrt(CGAL::abs(1 - cosine2))*CGAL::sign(cosine2);
    		energy += a*(1 + cosine) + b*(1 - cosine) + c*(1 + cosine*(4*CGAL::abs(cosine2) - 3) + d/CGAL::sqrt(2.)*(cosine + sine));
    	      }
      return energy;
    }

    // template <class ConformationTraits, class MolecularForceFieldsParameters,
    // 	      class GetMolecularConformationParticleName, class GetMolecularConformationSecondaryStructure> 
    // typename T_Molecular_bonded_potential_energy_default<ConformationTraits, MolecularForceFieldsParameters,
    // 							 GetMolecularConformationParticleName, GetMolecularConformationSecondaryStructure>::FT
    // T_Molecular_bonded_potential_energy_default<ConformationTraits, MolecularForceFieldsParameters,
    // 						GetMolecularConformationParticleName, GetMolecularConformationSecondaryStructure>::
    // get_torsion_angle_potential_energy_contribution(const Conformation_type& C)const
    // {      
    //   FT energy = 0;
    //   SBL::GT::Trigonometric_interval_kernel::Get_cosinus get_cos;
    //   SBL::GT::Trigonometric_interval_kernel::Get_sinus get_sin;
    //   for(typename ConformationTraits::Bonds_iterator it = ConformationTraits::bonds_begin(C); it != ConformationTraits::bonds_end(C); it++)
    // 	for(typename ConformationTraits::Bonds_from_particle_iterator jt = ConformationTraits::bonds_begin(C, ConformationTraits::get_particles(C, *it).second);
    // 	    jt != ConformationTraits::bonds_end(C, ConformationTraits::get_particles(C, *it).second); jt++)
    // 	  for(typename ConformationTraits::Bonds_from_particle_iterator kt = ConformationTraits::bonds_begin(C, ConformationTraits::get_particles(C, *jt).second);
    // 	      kt != ConformationTraits::bonds_end(C, ConformationTraits::get_particles(C, *jt).second); kt++)
    // 	    if(this->are_bonded(C, *it, *jt, *kt))
    // 	      for(unsigned n = 1; n <= MolecularForceFieldsParameters::DIHEDRAL_DEGREE; n++)
    // 	      {
    // 		FT cosine2 = this->m_get_int_coords.get_signed_squared_cosine_of_torsion_angle(C, *it, *jt, *kt);
    // 		FT cosine  = CGAL::sqrt(CGAL::abs(cosine2))*CGAL::sign(cosine2);
    // 		FT sine    = CGAL::sqrt(CGAL::abs(1 - cosine2))*CGAL::sign(cosine2);

    // 		FT cosn = 0;
    // 		FT sinn = 0;
    // 		for(unsigned k = 0; k <= n; k++)
    // 		  {
    // 		    FT cosk = 1;
    // 		      for(unsigned j = 1; j <= k; j++)
    // 			cosk *= cosine;
    // 		      FT sink = 1;
    // 		      for(unsigned j = 1; j <= n-k; j++)
    // 			sink *= sine;
    // 		      FT comb = 1;
    // 		      for(unsigned j = 1; j <= n; j++)
    // 			comb *= j;
    // 		      for(unsigned j = 1; j <= k; j++)
    // 			comb /= j;
    // 		      for(unsigned j = 1; j <= n-k; j++)
    // 			comb /= j;

    // 		      if(k % 2 != n % 2)
    // 			if(k % 2 == 0)
    // 			  {
    // 			    if(k/2 % 2 == (n-1)/2 % 2)
    // 			      cosn += comb*cosk*sink;
    // 			    else
    // 			      cosn -= comb*cosk*sink;
    // 			  }
    // 			else
    // 			  {
    // 			    if((k-1)/2 % 2 == n/2 % 2)
    // 			      cosn += comb*cosk*sink;
    // 			    else
    // 			      cosn -= comb*cosk*sink;
    // 			  }
    // 		      else
    // 			{
    // 			  if(k % 2 == 0)
    // 			    {
    // 			      if(k/2 % 2 == n/2 % 2)
    // 				sinn += comb*cosk*sink;
    // 			      else
    // 				sinn -= comb*cosk*sink;
    // 			    }
    // 			  else
    // 			    {
    // 			      if((k-1)/2 % 2 == (n-1)/2 % 2)
    // 				sinn += comb*cosk*sink;
    // 			      else
    // 				sinn -= comb*cosk*sink;
    // 			    }
    // 			}
    // 		      energy +=
    // 			cosn*get_cos(MolecularForceFieldsParameters::equilibrium_torsion_angle
    // 				     [GetMolecularConformationParticleName()(C, ConformationTraits::get_particles(C, *it).first)]
    // 				     [GetMolecularConformationParticleName()(C, ConformationTraits::get_particles(C, *it).second)]
    // 				     [GetMolecularConformationParticleName()(C, ConformationTraits::get_particles(C, *jt).second)]
    // 				     [GetMolecularConformationParticleName()(C, ConformationTraits::get_particles(C, *kt).second)]) +
    // 			sinn*get_sin(MolecularForceFieldsParameters::equilibrium_torsion_angle
    // 				     [GetMolecularConformationParticleName()(C, ConformationTraits::get_particles(C, *it).first)]
    // 				     [GetMolecularConformationParticleName()(C, ConformationTraits::get_particles(C, *it).second)]
    // 				     [GetMolecularConformationParticleName()(C, ConformationTraits::get_particles(C, *jt).second)]
    // 				     [GetMolecularConformationParticleName()(C, ConformationTraits::get_particles(C, *kt).second)]);
    // 		  }
    // 	      }
    //   return energy*MolecularForceFieldsParameters::torsion_angle_force_constant;
    // }

    template <class ConformationTraits, class MolecularForceFieldsParameters, class GetMolecularConformationParticleName> 
    typename T_Molecular_non_bonded_potential_energy_default<ConformationTraits, MolecularForceFieldsParameters, GetMolecularConformationParticleName>::FT
    T_Molecular_non_bonded_potential_energy_default<ConformationTraits, MolecularForceFieldsParameters, GetMolecularConformationParticleName>::
    operator()(const Conformation_type& C)const
    {
      return 
	this->get_van_der_Waals_potential_energy_contribution(C)  +
	this->get_electrostatic_potential_energy_contribution(C);
    }
    
    template <class ConformationTraits, class MolecularForceFieldsParameters, class GetMolecularConformationParticleName> 
    typename T_Molecular_non_bonded_potential_energy_default<ConformationTraits, MolecularForceFieldsParameters, GetMolecularConformationParticleName>::FT
    T_Molecular_non_bonded_potential_energy_default<ConformationTraits, MolecularForceFieldsParameters, GetMolecularConformationParticleName>::
    get_electrostatic_potential_energy_contribution(const Conformation_type& C)const
    {
      //Electrostatic is ignored here
      return 0;
    }

    template <class ConformationTraits, class MolecularForceFieldsParameters, class GetMolecularConformationParticleName> 
    typename T_Molecular_non_bonded_potential_energy_default<ConformationTraits, MolecularForceFieldsParameters, GetMolecularConformationParticleName>::FT
    T_Molecular_non_bonded_potential_energy_default<ConformationTraits, MolecularForceFieldsParameters, GetMolecularConformationParticleName>::
    get_van_der_Waals_potential_energy_contribution(const Conformation_type& C)const
    {
      FT e = 0;
      for(typename ConformationTraits::Particles_iterator it = ConformationTraits::particles_begin(C); it != ConformationTraits::particles_end(C); it++)
	for(typename ConformationTraits::Particles_iterator jt = it; jt != ConformationTraits::particles_end(C); jt++)
	  if(it != jt && !ConformationTraits::are_bonded(C, *it, *jt))
	    {
	      FT distance6 = this->m_get_int_coords.get_squared_distance(C, *it, *jt);
	      distance6 *= distance6*distance6;
	      e +=
		(MolecularForceFieldsParameters::Lennard_Jones_repulsive_constants
		 [GetMolecularConformationParticleName()(C, *it)][GetMolecularConformationParticleName()(C, *jt)]/distance6 +
		 MolecularForceFieldsParameters::Lennard_Jones_attractive_constants
		 [GetMolecularConformationParticleName()(C, *it)][GetMolecularConformationParticleName()(C, *jt)])/distance6;
	    }
      return 4*e;
    }
    
    template <class ConformationTraits, class MolecularForceFieldsParameters, class MolecularBondedPotentialEnergy, class MolecularNonBondedPotentialEnergy> 
    typename T_Molecular_potential_energy<ConformationTraits, MolecularForceFieldsParameters, MolecularBondedPotentialEnergy, MolecularNonBondedPotentialEnergy>::FT
    T_Molecular_potential_energy<ConformationTraits, MolecularForceFieldsParameters, MolecularBondedPotentialEnergy, MolecularNonBondedPotentialEnergy>::
    operator()(const Conformation_type& C)const
    {
      return
	this->get_bonded_potential_energy_contribution(C)    +
	this->get_non_bonded_potential_energy_contribution(C);
    }

    template <class ConformationTraits, class MolecularForceFieldsParameters, class MolecularBondedPotentialEnergy, class MolecularNonBondedPotentialEnergy> 
    typename T_Molecular_potential_energy<ConformationTraits, MolecularForceFieldsParameters,
					  MolecularBondedPotentialEnergy, MolecularNonBondedPotentialEnergy>::FT
    T_Molecular_potential_energy<ConformationTraits, MolecularForceFieldsParameters,
				 MolecularBondedPotentialEnergy, MolecularNonBondedPotentialEnergy>::
    get_bonded_potential_energy_contribution(const Conformation_type& C)const
    {
      return MolecularBondedPotentialEnergy()(C);
    }

    template <class ConformationTraits, class MolecularForceFieldsParameters, class MolecularBondedPotentialEnergy, class MolecularNonBondedPotentialEnergy> 
    typename T_Molecular_potential_energy<ConformationTraits, MolecularForceFieldsParameters, MolecularBondedPotentialEnergy, MolecularNonBondedPotentialEnergy>::FT
    T_Molecular_potential_energy<ConformationTraits, MolecularForceFieldsParameters, MolecularBondedPotentialEnergy, MolecularNonBondedPotentialEnergy>::
    get_non_bonded_potential_energy_contribution(const Conformation_type& C)const
    {
      return MolecularNonBondedPotentialEnergy()(C);
    }

  }//end namespace CSB

}//end namespace SBL

#endif
