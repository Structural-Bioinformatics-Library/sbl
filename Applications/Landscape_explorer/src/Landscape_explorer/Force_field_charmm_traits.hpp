#include <SBL/CSB/Molecular_potential_energy.hpp>
#include <SBL/CSB/Molecular_potential_energy_gradient.hpp>

template <class CovalentStructure, class Conformation, class PotentialEnergyParameters, class PotentialEnergyParametersLoader>
class T_Force_field_charmm_traits
{

public:
  
  //Visitors
  typedef SBL::CSB::T_Bonded_particles_visitor<CovalentStructure> Bonds_visitor;
  typedef SBL::CSB::T_Bond_angles_visitor<CovalentStructure>      Bond_angles_visitor;
  typedef SBL::CSB::T_Dihedral_angles_visitor<CovalentStructure>  Proper_angles_visitor;
  typedef SBL::CSB::T_Unbonded_particles_with_threshold_visitor
  <CovalentStructure, Conformation>                               Non_bonded_visitor;

  //Energy Terms
  typedef SBL::CSB::T_Molecular_potential_energy_bond_length_term_harmonic
  <Conformation, CovalentStructure, PotentialEnergyParameters>  Bond_length_term;
  typedef SBL::CSB::T_Molecular_potential_energy_bond_angle_term_harmonic
  <Conformation, CovalentStructure, PotentialEnergyParameters>  Bond_angle_term;
  typedef SBL::CSB::T_Molecular_potential_energy_torsion_angle_term_periodic
  <Conformation, CovalentStructure, PotentialEnergyParameters>  Torsion_angle_term;
  typedef SBL::CSB::T_Molecular_potential_energy_Lennard_Jones_term
  <Conformation, CovalentStructure, PotentialEnergyParameters>  Lennard_Jones_term;
  typedef SBL::CSB::T_Molecular_potential_energy_electrostatic_term
  <Conformation, CovalentStructure, PotentialEnergyParameters>  Electrostatic_term;
typedef SBL::CSB::T_Molecular_potential_energy_bond_angle_term_Urey_Bradley
<Conformation, CovalentStructure, PotentialEnergyParameters>    UB_term;


  //Energy Contributions
  typedef SBL::CSB::T_Molecular_potential_energy_contribution
  <Bonds_visitor, Bond_length_term>                                Bond_length_contribution;
  typedef SBL::CSB::T_Molecular_potential_energy_contribution
  <Bond_angles_visitor, Bond_angle_term>                           Bond_angle_contribution;
  typedef SBL::CSB::T_Molecular_potential_energy_contribution
  <Proper_angles_visitor, Torsion_angle_term>                      Torsion_angle_contribution;
  typedef SBL::CSB::T_Molecular_potential_energy_contribution
  <Non_bonded_visitor, Lennard_Jones_term>                         Lennard_Jones_contribution;         
  typedef SBL::CSB::T_Molecular_potential_energy_contribution
  <Non_bonded_visitor, Electrostatic_term>                         Electrostatic_contribution;     
  typedef SBL::CSB::T_Molecular_potential_energy_contribution
  <Bond_angles_visitor, UB_term>                                   UB_contribution;

  //Energy Function
  typedef SBL::CSB::T_Molecular_potential_energy
  <Bond_length_contribution,
   Bond_angle_contribution,
   Torsion_angle_contribution,
   Lennard_Jones_contribution,
   UB_contribution,
   Electrostatic_contribution>                                     Molecular_potential_energy;
  
  //Gradient Terms
  typedef SBL::CSB::T_Molecular_potential_energy_bond_length_gradient_harmonic
  <Conformation, CovalentStructure, PotentialEnergyParameters>  Bond_length_gradient_term;
  typedef SBL::CSB::T_Molecular_potential_energy_bond_angle_gradient_harmonic
  <Conformation, CovalentStructure, PotentialEnergyParameters>  Bond_angle_gradient_term;
  typedef SBL::CSB::T_Molecular_potential_energy_torsion_angle_gradient_periodic
  <Conformation, CovalentStructure, PotentialEnergyParameters>  Torsion_angle_gradient_term;
  typedef SBL::CSB::T_Molecular_potential_energy_Lennard_Jones_gradient
  <Conformation, CovalentStructure, PotentialEnergyParameters>  Lennard_Jones_gradient_term;
  typedef SBL::CSB::T_Molecular_potential_energy_electrostatic_gradient
  <Conformation, CovalentStructure, PotentialEnergyParameters>  Electrostatic_gradient_term;
  typedef SBL::CSB::T_Molecular_potential_energy_bond_angle_gradient_Urey_Bradley
  <Conformation, CovalentStructure, PotentialEnergyParameters>  UB_gradient_term;


  //Gradient Contributions
  typedef SBL::CSB::T_Molecular_potential_energy_gradient_contribution
  <Bonds_visitor, Bond_length_gradient_term>                       Bond_length_gradient_contribution;
  typedef SBL::CSB::T_Molecular_potential_energy_gradient_contribution
  <Bond_angles_visitor, Bond_angle_gradient_term>                  Bond_angle_gradient_contribution;
  typedef SBL::CSB::T_Molecular_potential_energy_gradient_contribution
  <Proper_angles_visitor, Torsion_angle_gradient_term>             Torsion_angle_gradient_contribution;
  typedef SBL::CSB::T_Molecular_potential_energy_gradient_contribution
  <Non_bonded_visitor, Lennard_Jones_gradient_term>                Lennard_Jones_gradient_contribution;
  typedef SBL::CSB::T_Molecular_potential_energy_gradient_contribution
  <Non_bonded_visitor, Electrostatic_gradient_term>                Electrostatic_gradient_contribution;
  typedef SBL::CSB::T_Molecular_potential_energy_gradient_contribution
  <Bond_angles_visitor, UB_gradient_term>                          UB_gradient_contribution;


  //Gradient Function
  typedef SBL::CSB::T_Molecular_potential_energy_gradient
  <Bond_length_gradient_contribution,
   Bond_angle_gradient_contribution,
   Torsion_angle_gradient_contribution,
   Lennard_Jones_gradient_contribution,
   UB_gradient_contribution,
   Electrostatic_gradient_contribution>                            Molecular_potential_energy_gradient;

  
};
