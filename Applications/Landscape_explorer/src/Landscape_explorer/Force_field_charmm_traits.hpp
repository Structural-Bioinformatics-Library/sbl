#include <SBL/CSB/Molecular_potential_energy.hpp>

template <class CovalentStructure, class Conformation, class PotentialEnergyParametersLoader>
class T_Force_field_charmm_traits
{

public:
  
  //Visitors
  typedef SBL::CSB::T_Bonded_particles_visitor<CovalentStructure> Bonds_visitor;
  typedef SBL::CSB::T_Bond_angles_visitor<CovalentStructure>      Bond_angles_visitor;
  typedef SBL::CSB::T_Dihedral_angles_visitor<CovalentStructure>  Proper_angles_visitor;
  typedef SBL::CSB::T_Improper_angles_visitor<CovalentStructure>  Improper_angles_visitor;
  typedef SBL::CSB::T_Unbonded_particles_with_threshold_visitor
  <CovalentStructure, Conformation>                               Non_bonded_visitor;
  typedef SBL::CSB::T_Cmap_pairs_visitor<CovalentStructure>       Cmap_pairs_visitor;

  //Energy Terms
  typedef SBL::CSB::T_Molecular_potential_energy_bond_length_term_harmonic
  <Conformation, CovalentStructure>  Bond_length_term;
  typedef SBL::CSB::T_Molecular_potential_energy_bond_angle_term_harmonic
  <Conformation, CovalentStructure>  Bond_angle_term;
  typedef SBL::CSB::T_Molecular_potential_energy_torsion_angle_term_periodic
  <Conformation, CovalentStructure>  Torsion_angle_term;
  typedef SBL::CSB::T_Molecular_potential_energy_improper_angle_term
  <Conformation, CovalentStructure>  Improper_angle_term;
  typedef SBL::CSB::T_Molecular_potential_energy_Lennard_Jones_term
  <Conformation, CovalentStructure>  Lennard_Jones_term;
  typedef SBL::CSB::T_Molecular_potential_energy_electrostatic_term
  <Conformation, CovalentStructure>  Electrostatic_term;
typedef SBL::CSB::T_Molecular_potential_energy_bond_angle_term_Urey_Bradley
<Conformation, CovalentStructure>    UB_term;
  typedef SBL::CSB::T_Molecular_potential_energy_cmap_pair_term
  <Conformation, CovalentStructure>  Cmap_term;


  //Energy Contributions
  typedef SBL::CSB::T_Molecular_potential_energy_contribution
  <Bonds_visitor, Bond_length_term>                                Bond_length_contribution;
  typedef SBL::CSB::T_Molecular_potential_energy_contribution
  <Bond_angles_visitor, Bond_angle_term>                           Bond_angle_contribution;
  typedef SBL::CSB::T_Molecular_potential_energy_contribution
  <Proper_angles_visitor, Torsion_angle_term>                      Torsion_angle_contribution;
  typedef SBL::CSB::T_Molecular_potential_energy_contribution
  <Improper_angles_visitor, Improper_angle_term>                   Improper_angle_contribution;
  typedef SBL::CSB::T_Molecular_potential_energy_contribution
  <Non_bonded_visitor, Lennard_Jones_term>                         Lennard_Jones_contribution;         
  typedef SBL::CSB::T_Molecular_potential_energy_contribution
  <Non_bonded_visitor, Electrostatic_term>                         Electrostatic_contribution;     
  typedef SBL::CSB::T_Molecular_potential_energy_contribution
  <Bond_angles_visitor, UB_term>                                   UB_contribution;
  typedef SBL::CSB::T_Molecular_potential_energy_contribution
  <Cmap_pairs_visitor, Cmap_term>                                  Cmap_contribution;

  //Energy Function
  typedef SBL::CSB::T_Molecular_potential_energy
  <Bond_length_contribution,
   Bond_angle_contribution,
   Torsion_angle_contribution,
   Improper_angle_contribution,
   Lennard_Jones_contribution,
   UB_contribution,
   Cmap_contribution,
   Electrostatic_contribution>                                     Molecular_potential_energy;
  //The energy gives its gradient, energy(Cs, Ss, gradients)
  typedef Molecular_potential_energy Molecular_potential_energy_gradient;
  
};
