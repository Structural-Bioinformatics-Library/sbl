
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
#include <SBL/IO/Potential_energy_parameters_loader.hpp>
#include <CGAL/Interval_nt.h>

#include <SBL/CSB/Molecular_covalent_structure_FF_parameterized_builder.hpp>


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

typedef SBL::IO::T_Potential_energy_parameters_loader<Covalent_structure_base, Unit_system_traits, FT>                                                 Potential_energy_parameters_loader;

typedef SBL::CSB::T_Molecular_covalent_structure_FF_parameterized_builder<Covalent_structure_base, Potential_energy_parameters_loader>                          Build_structure_parameters;
typedef Build_structure_parameters::Covalent_structure          Covalent_structure;


//Visitors

typedef SBL::CSB::T_Bonded_particles_visitor<Covalent_structure>   Bonds_visitor;
typedef SBL::CSB::T_Bond_angles_visitor<Covalent_structure>        Bond_angles_visitor;
typedef SBL::CSB::T_Dihedral_angles_visitor<Covalent_structure>    Proper_angles_visitor;
typedef SBL::CSB::T_Unbonded_particles_with_threshold_visitor<Covalent_structure, Conformation>        Non_bonded_visitor;

//Terms

typedef SBL::CSB::T_Molecular_potential_energy_bonded_contribution<Conformation, Covalent_structure>                                   Bonded_contributions;
typedef SBL::CSB::T_Molecular_potential_energy_Lennard_Jones_term<Conformation, Covalent_structure>                                    Lennard_Jones_term;
typedef SBL::CSB::T_Molecular_potential_energy_electrostatic_term<Conformation, Covalent_structure>                                    Electrostatic_term;
typedef SBL::CSB::T_Molecular_potential_energy_bond_angle_term_Urey_Bradley<Conformation, Covalent_structure>                          UB_term;


//Contributions
typedef SBL::CSB::T_Molecular_potential_energy_bonded_contribution<Conformation, Covalent_structure>                                   Bonded_contributions;
typedef SBL::CSB::T_Molecular_potential_energy_contribution<Non_bonded_visitor, Lennard_Jones_term, Electrostatic_term>                                             Non_bonded_contributions;
typedef SBL::CSB::T_Molecular_potential_energy_contribution<Bond_angles_visitor, UB_term>                                                                           UB_contributions;


typedef SBL::CSB::T_Molecular_potential_energy<Bonded_contributions,
					       UB_contributions,
					       Non_bonded_contributions> Molecular_potential_energy;
//The energy gives its gradient, energy(Cs, Ss, gradients)
typedef Molecular_potential_energy Molecular_potential_energy_gradient;
typedef Molecular_potential_energy::Molar_energy_gradient_quantity Molar_energy_gradient_quantity;
typedef SBL::CSB::T_Molecular_potential_energy_numerical_gradient<Molecular_potential_energy>                                          Molecular_potential_energy_numerical_gradient;

class Energy_evaluator
{
public:

  typedef Energy_evaluator Self;

  typedef double            FT;
        
  Molecular_potential_energy energy;
    
  //! Covalent structure common to all conformations for which the gradient is computed.
  static std::vector<Covalent_structure>* s_SE;

  inline double operator()(const Conformation& C)const
  {
    return energy(std::vector<Conformation>(1, C), *s_SE);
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
  static std::vector<Covalent_structure>* s_SG;  // the gradient takes a vector of covalent structures

  inline void operator()(const Conformation& C, Conformation& G)const
  {
    std::vector<std::vector<double> > gradients;  // one gradient per structure
    gradient(std::vector<Conformation>(1, C), *s_SG, gradients);
    const std::vector<double>& coords = gradients[0];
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
    std::vector<std::vector<double> > gradients;  // one gradient per structure
    gradient(std::vector<Conformation>(1, s), *s_SG, gradients);
    const std::vector<double>& coords = gradients[0];
    SBL::CSB::T_Conformation_traits<ConformationWithCovalentStructure>::build(coords.size(), coords.begin(), coords.end(), G);
  }

    
};//end class Gradient_evaluator
  
