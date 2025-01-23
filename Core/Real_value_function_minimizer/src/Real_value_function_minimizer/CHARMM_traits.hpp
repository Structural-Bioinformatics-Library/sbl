
#include <SBL/IO/Molecular_covalent_structure_loader.hpp>
#include <SBL/CSB/Molecular_covalent_structure_instantiations.hpp>

#include <SBL/CSB/Conformation_traits_vector.hpp>
#include <SBL/CSB/Conformation_traits_with_covalent_structure.hpp>
#include <SBL/CSB/Conformation_traits_with_implicit_height.hpp>
#include <SBL/IO/Conformation_loader.h>

#include <SBL/Models/Unit_system_traits_for_potential_energy.hpp>
#include <SBL/Models/Unit_system_traits_AKMA.hpp>
#include <SBL/Models/Unit_system_traits_none_AKMA.hpp>

#include <SBL/CSB/Molecular_potential_energy.hpp>
#include <SBL/CSB/Molecular_potential_energy_gradient.hpp>
#include <SBL/IO/Potential_energy_parameters.hpp>
#include <CGAL/Interval_nt.h>

#include <SBL/CSB/Molecular_potential_energy_structure_parameters_traits_default.hpp>
#include <SBL/CSB/Molecular_potential_energy_structure_parameters_traits_optimal.hpp>


// Covalent structure
typedef SBL::CSB::MCS_HIT                      Covalent_structure_base;
typedef SBL::CSB::MCS_builder_proteins_HIT     Covalent_structure_builder;
typedef SBL::CSB::MCS_loader_biomols_HIT       Covalent_structure_loader;
typedef typename Covalent_structure_base::Particle_info::Particle_traits Particle_traits;

//Conformation definition
typedef double                                                 FT;
typedef std::vector<FT>                                        Conformation;
typedef SBL::CSB::T_Conformation_traits<Conformation>       Conformation_traits;
typedef SBL::CSB::T_Conformation_builder_cartesian_default<Conformation> Conformation_builder;
typedef SBL::IO::T_Conformation_loader<Conformation_builder> Conformations_loader;

//Potential Energy definition
typedef SBL::Models::T_Unit_system_traits_none_AKMA<double>              UST_base;
typedef SBL::Models::T_Unit_system_traits_for_potential_energy<UST_base> Unit_system_traits;

typedef Unit_system_traits::Molar_energy_quantity                                                 Molar_energy;

typedef SBL::IO::T_Potential_energy_parameters<Covalent_structure_base, Unit_system_traits, FT>                                                 Potential_energy_parameters_loader;

//typedef SBL::CSB::T_Molecular_potential_energy_structure_parameters_traits_default
typedef SBL::CSB::T_Molecular_potential_energy_structure_parameters_traits_optimal<Covalent_structure_base, Potential_energy_parameters_loader>                          Structure_parameters_traits;
typedef Structure_parameters_traits::Covalent_structure          Covalent_structure;
typedef Structure_parameters_traits::Potential_energy_parameters Potential_energy_parameters;
typedef Structure_parameters_traits::Build_structure_parameters  Build_structure_parameters;


//Visitors

typedef SBL::CSB::T_Bonded_particles_visitor<Covalent_structure>   Bonds_visitor;
typedef SBL::CSB::T_Bond_angles_visitor<Covalent_structure>        Bond_angles_visitor;
typedef SBL::CSB::T_Dihedral_angles_visitor<Covalent_structure>    Proper_angles_visitor;
typedef SBL::CSB::T_Unbonded_particles_with_threshold_visitor<Covalent_structure, Conformation>        Non_bonded_visitor;

//Terms

typedef SBL::CSB::T_Molecular_potential_energy_bonded_contribution<Conformation, Covalent_structure, Potential_energy_parameters>                                   Bonded_contributions;
typedef SBL::CSB::T_Molecular_potential_energy_Lennard_Jones_term<Conformation, Covalent_structure, Potential_energy_parameters>                                    Lennard_Jones_term;
typedef SBL::CSB::T_Molecular_potential_energy_electrostatic_term<Conformation, Covalent_structure, Potential_energy_parameters>                                    Electrostatic_term;
typedef SBL::CSB::T_Molecular_potential_energy_bond_angle_term_Urey_Bradley<Conformation, Covalent_structure, Potential_energy_parameters>                          UB_term;

typedef SBL::CSB::T_Molecular_potential_energy_bond_length_gradient_harmonic<Conformation, Covalent_structure, Potential_energy_parameters>                         Bond_length_gradient_term;
typedef SBL::CSB::T_Molecular_potential_energy_bond_angle_gradient_harmonic<Conformation, Covalent_structure, Potential_energy_parameters>                          Bond_angle_gradient_term;
typedef SBL::CSB::T_Molecular_potential_energy_torsion_angle_gradient_periodic<Conformation, Covalent_structure, Potential_energy_parameters>                       Torsion_angle_gradient_term;
typedef SBL::CSB::T_Molecular_potential_energy_Lennard_Jones_gradient<Conformation, Covalent_structure, Potential_energy_parameters>                                Lennard_Jones_gradient_term;
typedef SBL::CSB::T_Molecular_potential_energy_electrostatic_gradient<Conformation, Covalent_structure, Potential_energy_parameters>                                Electrostatic_gradient_term;
typedef SBL::CSB::T_Molecular_potential_energy_bond_angle_gradient_Urey_Bradley<Conformation, Covalent_structure, Potential_energy_parameters>                      UB_gradient_term;

//Contributions
typedef SBL::CSB::T_Molecular_potential_energy_bonded_contribution<Conformation, Covalent_structure, Potential_energy_parameters>                                   Bonded_contributions;
typedef SBL::CSB::T_Molecular_potential_energy_contribution<Non_bonded_visitor, Lennard_Jones_term, Electrostatic_term>                                             Non_bonded_contributions;
typedef SBL::CSB::T_Molecular_potential_energy_contribution<Bond_angles_visitor, UB_term>                                                                           UB_contributions;
typedef SBL::CSB::T_Molecular_potential_energy_gradient_contribution<Bonds_visitor, Bond_length_gradient_term>                                                      Bond_length_gradient_contribution;
typedef SBL::CSB::T_Molecular_potential_energy_gradient_contribution<Bond_angles_visitor, Bond_angle_gradient_term>                                                 Bond_angle_gradient_contribution;
typedef SBL::CSB::T_Molecular_potential_energy_gradient_contribution<Proper_angles_visitor, Torsion_angle_gradient_term>                                            Torsion_angle_gradient_contribution;
typedef SBL::CSB::T_Molecular_potential_energy_gradient_contribution<Non_bonded_visitor, Lennard_Jones_gradient_term>                                               Lennard_Jones_gradient_contribution;
typedef SBL::CSB::T_Molecular_potential_energy_gradient_contribution<Non_bonded_visitor, Electrostatic_gradient_term>                                               Electrostatic_gradient_contribution;
typedef SBL::CSB::T_Molecular_potential_energy_gradient_contribution<Bond_angles_visitor, UB_gradient_term>                                                         UB_gradient_contribution;

typedef Electrostatic_gradient_contribution::Molar_energy_gradient_quantity Molar_energy_gradient_quantity;

typedef SBL::CSB::T_Molecular_potential_energy<Bonded_contributions,
					       UB_contributions,
					       Non_bonded_contributions> Molecular_potential_energy;
typedef SBL::CSB::T_Molecular_potential_energy_gradient<Bond_length_gradient_contribution,
							Bond_angle_gradient_contribution,
							Torsion_angle_gradient_contribution,
							Lennard_Jones_gradient_contribution,
							Electrostatic_gradient_contribution,
							UB_gradient_contribution> Molecular_potential_energy_gradient;
typedef SBL::CSB::T_Molecular_potential_energy_numerical_gradient<Molecular_potential_energy, Potential_energy_parameters>                                          Molecular_potential_energy_numerical_gradient;

class Energy_evaluator
{
public:

  typedef Energy_evaluator Self;

  typedef double            FT;
        
  Molecular_potential_energy energy;
    
  //! Covalent structure common to all conformations for which the gradient is computed.
  static Covalent_structure* s_SE;

  inline double operator()(const Conformation& C)const
  {
    return energy(C, *s_SE);
  }

  template <class ConformationWithCovalentStructure>
  inline double operator()(const ConformationWithCovalentStructure& C)const
  {
    Conformation s;
    Conformation_traits::build(SBL::CSB::T_Conformation_traits<ConformationWithCovalentStructure>::dimension(C),
			       SBL::CSB::T_Conformation_traits<ConformationWithCovalentStructure>::begin(C), 
			       SBL::CSB::T_Conformation_traits<ConformationWithCovalentStructure>::end(C),
			       s);
    return Energy_evaluator::operator()(s);
  }
          
};//end class Energy_evaluator
  
class Gradient_evaluator
{
public:

  typedef Gradient_evaluator Self;
        
  Molecular_potential_energy_gradient gradient;
  //! Covalent structure common to all conformations for which energy is computed.
  static Covalent_structure*          s_SG;

  inline void operator()(const Conformation& C, Conformation& G)const
  {
    std::vector<double> coords;
    gradient(C, *s_SG, coords);
    Conformation_traits::build(coords.size(), coords.begin(), coords.end(), G);
  }
    
  template <class ConformationWithCovalentStructure>
  inline void operator()(const ConformationWithCovalentStructure& C, ConformationWithCovalentStructure& G)const
  {
    Conformation s;
    Conformation_traits::build(SBL::CSB::T_Conformation_traits<ConformationWithCovalentStructure>::dimension(C),
			       SBL::CSB::T_Conformation_traits<ConformationWithCovalentStructure>::begin(C), 
			       SBL::CSB::T_Conformation_traits<ConformationWithCovalentStructure>::end(C),
			       s);
    std::vector<double> coords;
    gradient(s, *s_SG, coords);
    SBL::CSB::T_Conformation_traits<ConformationWithCovalentStructure>::build(coords.size(), coords.begin(), coords.end(), G);
  }

    
};//end class Gradient_evaluator
  
