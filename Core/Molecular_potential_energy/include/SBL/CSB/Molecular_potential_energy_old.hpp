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

namespace SBL
{
  namespace CSB
  {

    //List of classes
    template <class MolecularCovalentStructure> class T_Get_molecular_conformation_particle_name_default;
    template <class MolecularCovalentStructure> class T_Get_molecular_conformation_secondary_structure_default;
    template <class MolecularCovalentStructure,
	      class MolecularForceFieldsParameters,
	      class GetMolecularConformationParticleName,
	      class GetMolecularConformationSecondaryStructure>               class T_Molecular_bonded_potential_energy_AMBER;
    template <class MolecularCovalentStructure,
	      class MolecularForceFieldsParameters,
	      class GetMolecularConformationParticleName,
	      class GetMolecularConformationSecondaryStructure>               class T_Molecular_bonded_potential_energy_default;
    template <class MolecularCovalentStructure,
	      class MolecularForceFieldsParameters, 
	      class GetMolecularConformationParticleName>                     class T_Molecular_non_bonded_potential_energy_default;
    template <class MolecularCovalentStructure, class MolecularForceFieldsParameters,
	      class MolecularBondedPotentialEnergy,
	      class MolecularNonBondedPotentialEnergy>                        class T_Molecular_potential_energy;

    
    /**
       \sbl_add_package_internal_class{Molecular_potential_energy,
       \class T_Get_molecular_conformation_particle_name_default
     
       \brief Default accessor to access the name of a particle within a conformation.

       \details Default accessor to access the name of a particle within a conformation.

       \tparam MolecularCovalentStructure Representation of the covalent structure of a molecule.
       }
    */
    template <class MolecularCovalentStructure>
    class T_Get_molecular_conformation_particle_name_default
    {
    public:
      inline typename MolecularCovalentStructure::Particle_type::Particle_name operator()(const MolecularCovalentStructure& C,
											       typename MolecularCovalentStructure::Particle_rep p)
      {
	return C.get_particle(p).particle_name;
      }
    };//end T_Get_molecular_conformation_particle_name_default
    
    
    /**
       \sbl_add_package_internal_class{Molecular_potential_energy,
       \class T_Get_molecular_conformation_secondary_structure_default
     
       \brief Default accessor to access the secondary structure element name associated with a particle within a conformation.

       \details Default accessor to access the secondary structure element name associated with a particle within a conformation.

       \tparam MolecularCovalentStructure Representation of the covalent structure of a molecule.
       }
    */
    template <class MolecularCovalentStructure>
    class T_Get_molecular_conformation_secondary_structure_default
    {
    public:
      inline typename MolecularCovalentStructure::Particle_type::Secondary_structure_name operator()(const MolecularCovalentStructure& C,
												     typename MolecularCovalentStructure::Particle_rep p)
      {
	return C.get_particle(p).secondary_structure_name;
      }
    };//end T_Get_molecular_conformation_particle_name_default

    /**
       \sbl_add_package_main_class{Molecular_potential_energy,T_Molecular_bonded_potential_energy_default,
       
       Default calculation of the bonded part of potential energy., 

       \details It uses equilibrium bond lengths\, bond angles and torsion angles for calculating the potential energy.

       \tparam MolecularCovalentStructure Representation of the covalent structure of a molecule.

       \tparam MolecularForceFieldsParameters Model of parameters used for defining the equilibrium bond lengths\, bond angles and torsion angles.

       \tparam GetMolecularConformationParticleName Accessor to the name of a particle (default is SBL::CSB::T_Get_molecular_conformation_particle_name_default)

       \tparam GetMolecularConformationSecondaryStructure Accessor to the secondary structure element name associated to a particle (default is SBL::CSB::T_Get_molecular_conformation_secondary_structure_default)
}
    */    
    template <class MolecularCovalentStructure,
	      class MolecularForceFieldsParameters, 
	      class GetMolecularConformationParticleName = T_Get_molecular_conformation_particle_name_default<MolecularCovalentStructure>,
	      class GetMolecularConformationSecondaryStructure = T_Get_molecular_conformation_secondary_structure_default<MolecularCovalentStructure> >
    class T_Molecular_bonded_potential_energy_default
    {

      typedef T_Molecular_bonded_potential_energy_default<MolecularCovalentStructure,
							  MolecularForceFieldsParameters,
							  GetMolecularConformationParticleName,
							  GetMolecularConformationSecondaryStructure>           Self;
  
      typedef typename MolecularCovalentStructure::FT                                                                   FT;

      typedef typename MolecularCovalentStructure::Particle_rep                                                         Particle_rep;

      typedef typename MolecularCovalentStructure::Bond_rep                                                             Bond_rep;

      typedef typename MolecularCovalentStructure::Bond_angle_rep                                                       Bond_angle_rep;

      typedef typename MolecularCovalentStructure::Torsion_angle_rep                                                    Torsion_angle_rep;

    public:

      inline FT operator()(const MolecularCovalentStructure& C)const;

      //Iterate over all pairs of atoms that are connected by chemical
      //bond and add the corresponding energy contribution.
      inline FT get_bond_length_potential_energy_contribution(const MolecularCovalentStructure& C)const;

      inline FT get_bond_angle_potential_energy_contribution(const MolecularCovalentStructure& C)const;

      inline FT get_torsion_angle_potential_energy_contribution(const MolecularCovalentStructure& C)const;

    };//end class T_Molecular_bonded_potential_energy_default


    /**
       \sbl_add_package_main_class{Molecular_potential_energy,T_Molecular_bonded_potential_energy_AMBER,
       
       Calculation of the bonded part of potential energy from AMBER Force Field family., 

       \details It uses equilibrium bond lengths\, bond angles and torsion angles for calculating the potential energy.

       \tparam MolecularCovalentStructure Representation of the covalent structure of a molecule.

       \tparam MolecularForceFieldsParameters Model of parameters used for defining the equilibrium bond lengths\, bond angles and torsion angles.

       \tparam GetMolecularConformationParticleName Accessor to the name of a particle (default is SBL::CSB::T_Get_molecular_conformation_particle_name_default)

       \tparam GetMolecularConformationSecondaryStructure Accessor to the secondary structure element name associated to a particle (default is SBL::CSB::T_Get_molecular_conformation_secondary_structure_default)
}
    */    
    template <class MolecularCovalentStructure,
	      class MolecularForceFieldsParameters, 
	      class GetMolecularConformationParticleName = T_Get_molecular_conformation_particle_name_default<MolecularCovalentStructure>,
	      class GetMolecularConformationSecondaryStructure = T_Get_molecular_conformation_secondary_structure_default<MolecularCovalentStructure> >
    class T_Molecular_bonded_potential_energy_AMBER
    {

      typedef T_Molecular_bonded_potential_energy_AMBER<MolecularCovalentStructure,
							  MolecularForceFieldsParameters,
							  GetMolecularConformationParticleName,
							  GetMolecularConformationSecondaryStructure>           Self;
  
      typedef typename MolecularCovalentStructure::FT                                                                   FT;

      typedef typename MolecularCovalentStructure::Particle_rep                                                         Particle_rep;

      typedef typename MolecularCovalentStructure::Bond_rep                                                             Bond_rep;

      typedef typename MolecularCovalentStructure::Bond_angle_rep                                                       Bond_angle_rep;

      typedef typename MolecularCovalentStructure::Torsion_angle_rep                                                    Torsion_angle_rep;

    public:

      inline FT operator()(const MolecularCovalentStructure& C)const;

      //Iterate over all pairs of atoms that are connected by chemical
      //bond and add the corresponding energy contribution.
      inline FT get_bond_length_potential_energy_contribution(const MolecularCovalentStructure& C)const;

      inline FT get_bond_angle_potential_energy_contribution(const MolecularCovalentStructure& C)const;

      inline FT get_torsion_angle_potential_energy_contribution(const MolecularCovalentStructure& C)const;

    };//end class T_Molecular_bonded_potential_energy_AMBER
    

    /**
       \sbl_add_package_main_class{Molecular_potential_energy, T_Molecular_non_bonded_potential_energy_default,
       
       Default calculation of the non bonded part of potential energy., 

       \details It includes electrostatic potential and van der Waals potential.

       \tparam MolecularCovalentStructure Representation of the covalent structure of a molecule.

       \tparam MolecularForceFieldsParameters Model of parameters used for defining the equilibrium bond lengths\, bond angles and torsion angles.

       \tparam GetMolecularConformationParticleName Accessor to the name of a particle (default is SBL::CSB::T_Get_molecular_conformation_particle_name_default)
}
    */   
    template <class MolecularCovalentStructure,
	      class MolecularForceFieldsParameters, 
	      class GetMolecularConformationParticleName = T_Get_molecular_conformation_particle_name_default<MolecularCovalentStructure> >
    class T_Molecular_non_bonded_potential_energy_default
    {

      typedef T_Molecular_non_bonded_potential_energy_default<MolecularCovalentStructure, MolecularForceFieldsParameters,
							      GetMolecularConformationParticleName>                 Self;
  
      typedef typename MolecularCovalentStructure::FT                                                                       FT;

    public:

      inline FT operator()(const MolecularCovalentStructure& C)const;

      inline FT get_electrostatic_potential_energy_contribution(const MolecularCovalentStructure& C)const;

      inline FT get_van_der_Waals_potential_energy_contribution(const MolecularCovalentStructure& C)const;


    };//end class T_Molecular_non_bonded_potential_energy_default
    
    /**
       \sbl_add_package_main_class{Molecular_potential_energy, T_Molecular_potential_energy,
       
       Calculation of the potential energy of a given conformation., 

       \details It sums two distinct components\, namely the bonded part of the potential\, and the non bonded part of the potentiel.

       \tparam MolecularCovalentStructure Representation of the covalent structure of a molecule.

       \tparam MolecularForceFieldsParameters Model of parameters used for defining the equilibrium bond lengths\, bond angles and torsion angles.

       \tparam MolecularBondedPotentialEnergy Functor returning the bonded part of the potential energy (default is SBL::CSB::T_Molecular_bonded_potential_energy_default)

       \tparam MolecularBondedPotentialEnergy Functor returning the non bonded part of the potential energy (default is SBL::CSB::T_Molecular_non_bonded_potential_energy_default)
}
    */      
    template <class MolecularCovalentStructure,
	      class MolecularForceFieldsParameters,
	      class MolecularBondedPotentialEnergy = SBL::CSB::T_Molecular_bonded_potential_energy_default<MolecularCovalentStructure, MolecularForceFieldsParameters>,
	      class MolecularNonBondedPotentialEnergy = SBL::CSB::T_Molecular_non_bonded_potential_energy_default<MolecularCovalentStructure, MolecularForceFieldsParameters> >
    class T_Molecular_potential_energy
    {

    public:

      typedef T_Molecular_potential_energy<MolecularCovalentStructure, MolecularForceFieldsParameters,
					   MolecularBondedPotentialEnergy,
					   MolecularNonBondedPotentialEnergy>                    Self;

      typedef typename MolecularCovalentStructure::FT                                                   FT;
  
    public:

      inline FT operator()(const MolecularCovalentStructure& C)const;
      
      inline FT get_bonded_potential_energy_contribution(const MolecularCovalentStructure& C)const;

      inline FT get_non_bonded_potential_energy_contribution(const MolecularCovalentStructure& C)const;
  
    };//end class T_Molecular_potential_energy

    //Implementation
    
    template <class MolecularCovalentStructure, class MolecularForceFieldsParameters,
	      class GetMolecularConformationParticleName, class GetMolecularConformationSecondaryStructure> 
    typename T_Molecular_bonded_potential_energy_default<MolecularCovalentStructure, MolecularForceFieldsParameters,
							 GetMolecularConformationParticleName, GetMolecularConformationSecondaryStructure>::FT
    T_Molecular_bonded_potential_energy_default<MolecularCovalentStructure, MolecularForceFieldsParameters,
						GetMolecularConformationParticleName, GetMolecularConformationSecondaryStructure>::
    operator()(const MolecularCovalentStructure& C)const
    {
      return
	this->get_bond_length_potential_energy_contribution(C)   +
	this->get_bond_angle_potential_energy_contribution(C)    +
	this->get_torsion_angle_potential_energy_contribution(C);
    }

    template <class MolecularCovalentStructure, class MolecularForceFieldsParameters,
	      class GetMolecularConformationParticleName, class GetMolecularConformationSecondaryStructure> 
    typename T_Molecular_bonded_potential_energy_default<MolecularCovalentStructure, MolecularForceFieldsParameters,
							 GetMolecularConformationParticleName, GetMolecularConformationSecondaryStructure>::FT
    T_Molecular_bonded_potential_energy_default<MolecularCovalentStructure, MolecularForceFieldsParameters,
						GetMolecularConformationParticleName, GetMolecularConformationSecondaryStructure>::
    get_bond_length_potential_energy_contribution(const MolecularCovalentStructure& C)const
    {      
      FT e = 0;
      for(typename MolecularCovalentStructure::Bonds_iterator it = C.bonds_begin(); it != C.bonds_end(); it++)
	{
	  FT d = C.get_distance(C.get_particles(*it).first,
				C.get_particles(*it).second) -
	    MolecularForceFieldsParameters::equilibrium_bond_length
	    [GetMolecularConformationParticleName()(C, C.get_particles(*it).first)]
	    [GetMolecularConformationParticleName()(C, C.get_particles(*it).second)];
	  e += d*d;
	}
      return e*MolecularForceFieldsParameters::bond_length_force_constant;
    }

    /*
    template <class MolecularCovalentStructure, class MolecularForceFieldsParameters,
	      class GetMolecularConformationParticleName, class GetMolecularConformationSecondaryStructure> 
    void
    T_Molecular_bonded_potential_energy_default<MolecularCovalentStructure, MolecularForceFieldsParameters,
						GetMolecularConformationParticleName, GetMolecularConformationSecondaryStructure>::
    get_bond_length_potential_energy_gradient_contribution(const MolecularCovalentStructure& C, std::vector<FT>& gradient)const
    {      
      FT e = 0;
      for(typename MolecularCovalentStructure::Bonds_iterator it = C.bonds_begin(); it != C.bonds_end(); it++)
	{
	  FT df = MolecularForceFieldsParameters::bond_length_force_constant*
	    (1. - 1./ C.get_distance(C,
				     C.get_particles(*it).first,
				     C.get_particles(*it).second));
	     
	  gradient[C.get_particles(*it).first *3 + 0] += df*(C.get_particle(C.get_particles(*it).second).x() -
							     C.get_particle(C.get_particles(*it).first).x()); 
	  gradient[C.get_particles(*it).first *3 + 1] += df*(C.get_particle(C.get_particles(*it).second).y() -
							     C.get_particle(C.get_particles(*it).first).y()); 
	  gradient[C.get_particles(*it).first *3 + 2] += df*(C.get_particle(C.get_particles(*it).second).z() -
							     C.get_particle(C.get_particles(*it).first).z()); 
	  gradient[C.get_particles(*it).second*3 + 0] += df*(C.get_particle(C.get_particles(*it).first).x() -*
							     C.get_particle(C.get_particles(*it).second).x()); 
	  gradient[C.get_particles(*it).second*3 + 1] += df*(C.get_particle(C.get_particles(*it).first).y() -
							     C.get_particle(C.get_particles(*it).second).y());
	  gradient[C.get_particles(*it).second*3 + 2] += df*(C.get_particle(C.get_particles(*it).first).z() -
							     C.get_particle(C.get_particles(*it).second).z()); 
	}
    }
    */
    
    template <class MolecularCovalentStructure, class MolecularForceFieldsParameters,
	      class GetMolecularConformationParticleName, class GetMolecularConformationSecondaryStructure> 
    typename T_Molecular_bonded_potential_energy_default<MolecularCovalentStructure, MolecularForceFieldsParameters,
							 GetMolecularConformationParticleName, GetMolecularConformationSecondaryStructure>::FT
    T_Molecular_bonded_potential_energy_default<MolecularCovalentStructure, MolecularForceFieldsParameters,
						GetMolecularConformationParticleName, GetMolecularConformationSecondaryStructure>::
    get_bond_angle_potential_energy_contribution(const MolecularCovalentStructure& C)const
    {    
      FT e = 0;
      unsigned i = 0;
      for(typename MolecularCovalentStructure::Bonds_iterator it = C.bonds_begin(); it != C.bonds_end(); it++)
	for(typename MolecularCovalentStructure::Incident_bonds_iterator jt = C.incident_bonds_begin(C.get_particles(*it).second);
	    jt != C.incident_bonds_end(C.get_particles(*it).second); jt++)
	  {
	    std::pair<bool, Bond_angle_rep> b = C.get_bond_angle_rep(*it, *jt);
	    if(b.first)
	      {
		i++;
		FT d = C.get_bond_angle(b.second) -
		  MolecularForceFieldsParameters::equilibrium_bond_angle
		  [GetMolecularConformationParticleName()(C, C.get_particles(*it).first)]
		  [GetMolecularConformationParticleName()(C, C.get_particles(*it).second)]
		  [GetMolecularConformationParticleName()(C, C.get_particles(*jt).second)];
		e += d*d;
	      }
	  }
      return e*MolecularForceFieldsParameters::bond_angle_force_constant;
    }

    template <class MolecularCovalentStructure, class MolecularForceFieldsParameters,
    	      class GetMolecularConformationParticleName, class GetMolecularConformationSecondaryStructure> 
    typename T_Molecular_bonded_potential_energy_default<MolecularCovalentStructure, MolecularForceFieldsParameters,
    							 GetMolecularConformationParticleName, GetMolecularConformationSecondaryStructure>::FT
    T_Molecular_bonded_potential_energy_default<MolecularCovalentStructure, MolecularForceFieldsParameters,
    						GetMolecularConformationParticleName, GetMolecularConformationSecondaryStructure>::
    get_torsion_angle_potential_energy_contribution(const MolecularCovalentStructure& C)const
    {
      //I found at http://lammps.sandia.gov/doc/dihedral_helix.html a
      //similar formula but with only 3 terms instead of 4 (the first
      //term does not exist).
      
      FT energy = 0;
      for(typename MolecularCovalentStructure::Bonds_iterator it = C.bonds_begin(); it != C.bonds_end(); it++)
    	for(typename MolecularCovalentStructure::Incident_bonds_iterator jt = C.incident_bonds_begin(C.get_particles(*it).second);
    	    jt != C.incident_bonds_end(C.get_particles(*it).second); jt++)
    	  for(typename MolecularCovalentStructure::Incident_bonds_iterator kt = C.incident_bonds_begin(C.get_particles(*jt).second);
    	      kt != C.incident_bonds_end(C.get_particles(*jt).second); kt++)
	    {
	      std::pair<bool, Torsion_angle_rep> p = C.get_torsion_angle_rep(*it, *jt, *kt);
	      if(p.first)
		{
		  FT a = MolecularForceFieldsParameters::dihedral_coefficients[GetMolecularConformationSecondaryStructure()(C, C.get_particles(*it).first)][0];
		  FT b = MolecularForceFieldsParameters::dihedral_coefficients[GetMolecularConformationSecondaryStructure()(C, C.get_particles(*it).first)][1];
		  FT c = MolecularForceFieldsParameters::dihedral_coefficients[GetMolecularConformationSecondaryStructure()(C, C.get_particles(*it).first)][2];
		  FT d = MolecularForceFieldsParameters::dihedral_coefficients[GetMolecularConformationSecondaryStructure()(C, C.get_particles(*it).first)][3];
		  FT cosine2 = C.get_signed_squared_cosine_of_torsion_angle(p.second);
		  FT cosine  = CGAL::sqrt(CGAL::abs(cosine2))*CGAL::sign(cosine2);
		  FT sine    = CGAL::sqrt(CGAL::abs(1 - cosine2))*CGAL::sign(cosine2);
		  energy += a*(1 + cosine) + b*(1 - cosine) + c*(1 + cosine*(4*CGAL::abs(cosine2) - 3) + d/CGAL::sqrt(2.)*(cosine + sine));
		}
	    }
      return energy;
    }

    template <class MolecularCovalentStructure, class MolecularForceFieldsParameters,
	      class GetMolecularConformationParticleName, class GetMolecularConformationSecondaryStructure> 
    typename T_Molecular_bonded_potential_energy_AMBER<MolecularCovalentStructure, MolecularForceFieldsParameters,
							 GetMolecularConformationParticleName, GetMolecularConformationSecondaryStructure>::FT
    T_Molecular_bonded_potential_energy_AMBER<MolecularCovalentStructure, MolecularForceFieldsParameters,
						GetMolecularConformationParticleName, GetMolecularConformationSecondaryStructure>::
    operator()(const MolecularCovalentStructure& C)const
    {
      return
	this->get_bond_length_potential_energy_contribution(C)   +
	this->get_bond_angle_potential_energy_contribution(C)    +
	this->get_torsion_angle_potential_energy_contribution(C);
    }

    template <class MolecularCovalentStructure, class MolecularForceFieldsParameters,
	      class GetMolecularConformationParticleName, class GetMolecularConformationSecondaryStructure> 
    typename T_Molecular_bonded_potential_energy_AMBER<MolecularCovalentStructure, MolecularForceFieldsParameters,
							 GetMolecularConformationParticleName, GetMolecularConformationSecondaryStructure>::FT
    T_Molecular_bonded_potential_energy_AMBER<MolecularCovalentStructure, MolecularForceFieldsParameters,
						GetMolecularConformationParticleName, GetMolecularConformationSecondaryStructure>::
    get_bond_length_potential_energy_contribution(const MolecularCovalentStructure& C)const
    {      
      FT e = 0;
      for(typename MolecularCovalentStructure::Bonds_iterator it = C.bonds_begin(); it != C.bonds_end(); it++)
	{
	  FT k = MolecularForceFieldsParameters::bond_length_force_constant
	    [GetMolecularConformationParticleName()(C, C.get_particles(*it).first)]
	    [GetMolecularConformationParticleName()(C, C.get_particles(*it).second)];
	  FT d = C.get_distance(C.get_particles(*it).first,
				C.get_particles(*it).second) -
	    MolecularForceFieldsParameters::equilibrium_bond_length
	    [GetMolecularConformationParticleName()(C, C.get_particles(*it).first)]
	    [GetMolecularConformationParticleName()(C, C.get_particles(*it).second)];
	  e += d*d*k;
	}
      return e;
    }
    
    template <class MolecularCovalentStructure, class MolecularForceFieldsParameters,
	      class GetMolecularConformationParticleName, class GetMolecularConformationSecondaryStructure> 
    typename T_Molecular_bonded_potential_energy_AMBER<MolecularCovalentStructure, MolecularForceFieldsParameters,
							 GetMolecularConformationParticleName, GetMolecularConformationSecondaryStructure>::FT
    T_Molecular_bonded_potential_energy_AMBER<MolecularCovalentStructure, MolecularForceFieldsParameters,
						GetMolecularConformationParticleName, GetMolecularConformationSecondaryStructure>::
    get_bond_angle_potential_energy_contribution(const MolecularCovalentStructure& C)const
    {    
      FT e = 0;
      unsigned i = 0;
      for(typename MolecularCovalentStructure::Bonds_iterator it = C.bonds_begin(); it != C.bonds_end(); it++)
	for(typename MolecularCovalentStructure::Incident_bonds_iterator jt = C.incident_bonds_begin(C.get_particles(*it).second);
	    jt != C.incident_bonds_end(C.get_particles(*it).second); jt++)
	  {
	    std::pair<bool, Bond_angle_rep> b = C.get_bond_angle_rep(*it, *jt);
	    if(b.first)
	      {
		FT k = MolecularForceFieldsParameters::bond_angle_force_constant
		  [GetMolecularConformationParticleName()(C, C.get_particles(*it).first)]
		  [GetMolecularConformationParticleName()(C, C.get_particles(*it).second)]
		  [GetMolecularConformationParticleName()(C, C.get_particles(*jt).second)];
		i++;
		FT d = C.get_bond_angle(b.second) -
		  MolecularForceFieldsParameters::equilibrium_bond_angle
		  [GetMolecularConformationParticleName()(C, C.get_particles(*it).first)]
		  [GetMolecularConformationParticleName()(C, C.get_particles(*it).second)]
		  [GetMolecularConformationParticleName()(C, C.get_particles(*jt).second)];
		e += d*d*k;
	      }
	  }
      return e;
    }

    template <class MolecularCovalentStructure, class MolecularForceFieldsParameters,
    	      class GetMolecularConformationParticleName, class GetMolecularConformationSecondaryStructure> 
    typename T_Molecular_bonded_potential_energy_AMBER<MolecularCovalentStructure, MolecularForceFieldsParameters,
    							 GetMolecularConformationParticleName, GetMolecularConformationSecondaryStructure>::FT
    T_Molecular_bonded_potential_energy_AMBER<MolecularCovalentStructure, MolecularForceFieldsParameters,
    						GetMolecularConformationParticleName, GetMolecularConformationSecondaryStructure>::
    get_torsion_angle_potential_energy_contribution(const MolecularCovalentStructure& C)const
    {
      //The formula can be found at : http://archive.ambermd.org/201010/0076.html
      FT energy = 0;
      SBL::GT::Trigonometric_interval_kernel::Get_cosinus get_cos;
      
      for(typename MolecularCovalentStructure::Bonds_iterator it = MolecularCovalentStructure::bonds_begin(C); it != MolecularCovalentStructure::bonds_end(C); it++)
    	for(typename MolecularCovalentStructure::Incident_bonds_iterator jt = MolecularCovalentStructure::bonds_begin(C, MolecularCovalentStructure::get_particles(C, *it).second);
    	    jt != MolecularCovalentStructure::bonds_end(C, MolecularCovalentStructure::get_particles(C, *it).second); jt++)
    	  for(typename MolecularCovalentStructure::Incident_bonds_iterator kt = MolecularCovalentStructure::bonds_begin(C, MolecularCovalentStructure::get_particles(C, *jt).second);
    	      kt != MolecularCovalentStructure::bonds_end(C, MolecularCovalentStructure::get_particles(C, *jt).second); kt++)
	    {
	      std::pair<bool, Torsion_angle_rep> b = C.get_bond_angle_rep(*it, *jt, *kt);
	      if(b.first)
		{
		  FT phi = C.get_torsion_angle(b.second);
		  
		  unsigned N = MolecularForceFieldsParameters::TORSIONAL_NUMBER_OF_TERMS
		    [GetMolecularConformationParticleName()(C, MolecularCovalentStructure::get_particles(C, *it).first)]
		    [GetMolecularConformationParticleName()(C, MolecularCovalentStructure::get_particles(C, *it).second)]
		    [GetMolecularConformationParticleName()(C, MolecularCovalentStructure::get_particles(C, *jt).second)]
		    [GetMolecularConformationParticleName()(C, MolecularCovalentStructure::get_particles(C, *kt).second)];

		  unsigned IDIVF = MolecularForceFieldsParameters::TORSIONAL_BARRIER_DIVIDER
		    [GetMolecularConformationParticleName()(C, MolecularCovalentStructure::get_particles(C, *it).first)]
		    [GetMolecularConformationParticleName()(C, MolecularCovalentStructure::get_particles(C, *it).second)]
		    [GetMolecularConformationParticleName()(C, MolecularCovalentStructure::get_particles(C, *jt).second)]
		    [GetMolecularConformationParticleName()(C, MolecularCovalentStructure::get_particles(C, *kt).second)];

		
		  for(unsigned n = 0; n < N; n++)
		    {
		      unsigned PN = MolecularForceFieldsParameters::TORSIONAL_BARRIER_PERIODICITY
			[GetMolecularConformationParticleName()(C, MolecularCovalentStructure::get_particles(C, *it).first)]
			[GetMolecularConformationParticleName()(C, MolecularCovalentStructure::get_particles(C, *it).second)]
			[GetMolecularConformationParticleName()(C, MolecularCovalentStructure::get_particles(C, *jt).second)]
			[GetMolecularConformationParticleName()(C, MolecularCovalentStructure::get_particles(C, *kt).second)]
			[N];
		      FT PK = MolecularForceFieldsParameters::TORSIONAL_HALF_BARRIER_HEIGHT
			[GetMolecularConformationParticleName()(C, MolecularCovalentStructure::get_particles(C, *it).first)]
			[GetMolecularConformationParticleName()(C, MolecularCovalentStructure::get_particles(C, *it).second)]
			[GetMolecularConformationParticleName()(C, MolecularCovalentStructure::get_particles(C, *jt).second)]
			[GetMolecularConformationParticleName()(C, MolecularCovalentStructure::get_particles(C, *kt).second)]
			[N];
		      FT PHASE = MolecularForceFieldsParameters::TORSIONAL_PHASE_SHIFT_ANGLE
			[GetMolecularConformationParticleName()(C, MolecularCovalentStructure::get_particles(C, *it).first)]
			[GetMolecularConformationParticleName()(C, MolecularCovalentStructure::get_particles(C, *it).second)]
			[GetMolecularConformationParticleName()(C, MolecularCovalentStructure::get_particles(C, *jt).second)]
			[GetMolecularConformationParticleName()(C, MolecularCovalentStructure::get_particles(C, *kt).second)]
			[N];

		      energy += PK/IDIVF*get_cos(PN*phi - PHASE);
		    }
		}
	    }
	    
      return energy;
    }

    template <class MolecularCovalentStructure, class MolecularForceFieldsParameters, class GetMolecularConformationParticleName> 
    typename T_Molecular_non_bonded_potential_energy_default<MolecularCovalentStructure, MolecularForceFieldsParameters, GetMolecularConformationParticleName>::FT
    T_Molecular_non_bonded_potential_energy_default<MolecularCovalentStructure, MolecularForceFieldsParameters, GetMolecularConformationParticleName>::
    operator()(const MolecularCovalentStructure& C)const
    {
      return 
	this->get_van_der_Waals_potential_energy_contribution(C)  +
	this->get_electrostatic_potential_energy_contribution(C);
    }
    
    template <class MolecularCovalentStructure, class MolecularForceFieldsParameters, class GetMolecularConformationParticleName> 
    typename T_Molecular_non_bonded_potential_energy_default<MolecularCovalentStructure, MolecularForceFieldsParameters, GetMolecularConformationParticleName>::FT
    T_Molecular_non_bonded_potential_energy_default<MolecularCovalentStructure, MolecularForceFieldsParameters, GetMolecularConformationParticleName>::
    get_electrostatic_potential_energy_contribution(const MolecularCovalentStructure& C)const
    {
      //Electrostatic is ignored here
      return 0;
    }

    template <class MolecularCovalentStructure, class MolecularForceFieldsParameters, class GetMolecularConformationParticleName> 
    typename T_Molecular_non_bonded_potential_energy_default<MolecularCovalentStructure, MolecularForceFieldsParameters, GetMolecularConformationParticleName>::FT
    T_Molecular_non_bonded_potential_energy_default<MolecularCovalentStructure, MolecularForceFieldsParameters, GetMolecularConformationParticleName>::
    get_van_der_Waals_potential_energy_contribution(const MolecularCovalentStructure& C)const
    {
      FT e = 0;
      for(typename MolecularCovalentStructure::Particles_iterator it = C.particles_begin(); it != C.particles_end(); it++)
	for(typename MolecularCovalentStructure::Particles_iterator jt = it; jt != C.particles_end(); jt++)
	  if(it != jt && !C.get_bond_rep(*it, *jt).first)
	    {
	      FT distance6 = C.get_squared_distance(*it, *jt);
	      distance6 *= distance6*distance6;
	      e +=
		(MolecularForceFieldsParameters::Lennard_Jones_repulsive_constants
		 [GetMolecularConformationParticleName()(C, *it)][GetMolecularConformationParticleName()(C, *jt)]/distance6 +
		 MolecularForceFieldsParameters::Lennard_Jones_attractive_constants
		 [GetMolecularConformationParticleName()(C, *it)][GetMolecularConformationParticleName()(C, *jt)])/distance6;
	    }
      return 4*e;
    }
    
    template <class MolecularCovalentStructure, class MolecularForceFieldsParameters, class MolecularBondedPotentialEnergy, class MolecularNonBondedPotentialEnergy> 
    typename T_Molecular_potential_energy<MolecularCovalentStructure, MolecularForceFieldsParameters, MolecularBondedPotentialEnergy, MolecularNonBondedPotentialEnergy>::FT
    T_Molecular_potential_energy<MolecularCovalentStructure, MolecularForceFieldsParameters, MolecularBondedPotentialEnergy, MolecularNonBondedPotentialEnergy>::
    operator()(const MolecularCovalentStructure& C)const
    {
      return
	this->get_bonded_potential_energy_contribution(C)    +
	this->get_non_bonded_potential_energy_contribution(C);
    }

    template <class MolecularCovalentStructure, class MolecularForceFieldsParameters, class MolecularBondedPotentialEnergy, class MolecularNonBondedPotentialEnergy> 
    typename T_Molecular_potential_energy<MolecularCovalentStructure, MolecularForceFieldsParameters,
					  MolecularBondedPotentialEnergy, MolecularNonBondedPotentialEnergy>::FT
    T_Molecular_potential_energy<MolecularCovalentStructure, MolecularForceFieldsParameters,
				 MolecularBondedPotentialEnergy, MolecularNonBondedPotentialEnergy>::
    get_bonded_potential_energy_contribution(const MolecularCovalentStructure& C)const
    {
      return MolecularBondedPotentialEnergy()(C);
    }

    template <class MolecularCovalentStructure, class MolecularForceFieldsParameters, class MolecularBondedPotentialEnergy, class MolecularNonBondedPotentialEnergy> 
    typename T_Molecular_potential_energy<MolecularCovalentStructure, MolecularForceFieldsParameters, MolecularBondedPotentialEnergy, MolecularNonBondedPotentialEnergy>::FT
    T_Molecular_potential_energy<MolecularCovalentStructure, MolecularForceFieldsParameters, MolecularBondedPotentialEnergy, MolecularNonBondedPotentialEnergy>::
    get_non_bonded_potential_energy_contribution(const MolecularCovalentStructure& C)const
    {
      return MolecularNonBondedPotentialEnergy()(C);
    }

  }//end namespace CSB

}//end namespace SBL

#endif
