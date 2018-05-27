#ifndef _BLN69_TRAITS_HPP_
#define _BLN69_TRAITS_HPP_

#include <SBL/Models/Conformation_traits_vector.hpp>
#include <SBL/Models/Conformation_traits_with_covalent_structure.hpp>
#include <SBL/Models/Geometric_particle_traits.hpp>
#include <SBL/Models/Unit_system_traits_for_potential_energy.hpp>
#include <SBL/Models/Unit_system_traits_none_AKMA.hpp>
#include <SBL/IO/Potential_energy_parameters.hpp>
#include <boost/random.hpp>
#include <boost/generator_iterator.hpp>

#include <SBL/CSB/Molecular_covalent_structure.hpp>
#include <SBL/CSB/Particle_info_string.hpp>
#include <SBL/CSB/Molecular_potential_energy_linear_structure.hpp>
#include <SBL/CSB/Molecular_potential_energy_gradient.hpp>

class BLN69_traits
{
public:
  
  typedef SBL::Models::T_Geometric_particle_traits<>            Particle_traits_base;
  typedef Particle_traits_base::Geometric_kernel                K;
  
  typedef SBL::CSB::T_Molecular_covalent_structure<std::string> Covalent_structure;

  typedef SBL::Models::T_Unit_system_traits_none_AKMA<K::FT>    UST_base;
  typedef SBL::Models::T_Unit_system_traits_for_potential_energy
  <UST_base>                                                    Unit_system_traits;
  typedef SBL::IO::T_Potential_energy_parameters
  <Covalent_structure, Unit_system_traits>                      Potential_energy_parameters;

  class Covalent_structure_builder
  {
  public:
    inline void operator()(Covalent_structure& S)
    {
      for(int i = 0; i < 69; i++)
	{
	  if(i < 9 || i == 13 || i == 15 || i == 17 || i == 19 || (i > 22 && i < 32) || i == 36 || i == 38 || i == 40 || i == 42 || (i > 45 && i < 55) || i == 59 || i == 61 || i == 63 || i == 65 || i == 67)
	    S.add_particle("B-B");
	  if(i == 12 || i == 14 || i == 16 || i == 18 || i == 35 || i == 37 || i == 39 || i == 41 || i == 58 || i == 60 || i == 62 || i == 64 || i == 66 || i == 68)
	    S.add_particle("L-L");
	  if(i == 9 || i == 10 || i == 11 || i == 20 || i == 21 || i == 22 || i == 32 || i == 33 || i == 34 || i == 43 || i == 44 || i == 45 || i == 55 || i == 56 || i == 57)
	    S.add_particle("N-N");
	  if(i > 0)
	    S.add_bond(i-1, i);
	}
    }
  };//end class Covalent_structure_builder

  typedef std::vector<K::FT>                                        Conformation_base;
  typedef SBL::Models::T_Conformation_with_covalent_structure
  <Conformation_base, Covalent_structure>                           Conformation;
  
  typedef SBL::CSB::T_Bonded_particles_visitor<Covalent_structure>  Bonds_visitor;
  
  typedef SBL::CSB::T_Bond_angles_visitor<Covalent_structure>       Bond_angles_visitor;
  
  typedef SBL::CSB::T_Dihedral_angles_visitor<Covalent_structure>   Torsion_angles_visitor;
  
  typedef SBL::CSB::T_Unbonded_particles_visitor<Covalent_structure>Non_bonded_visitor;


  
  typedef SBL::CSB::T_Molecular_potential_energy_linear_structure_bonded_contribution
  <Conformation, Covalent_structure, Potential_energy_parameters>   Bonded_contribution;
  
  typedef SBL::CSB::T_Molecular_potential_energy_Lennard_Jones_term
  <Conformation, Covalent_structure, Potential_energy_parameters>   Lennard_Jones_term;

  typedef SBL::CSB::T_Molecular_potential_energy_contribution
  <Non_bonded_visitor, Lennard_Jones_term>                          Non_bonded_contribution;

  class Energy_evaluator
  {

  public:

    typedef Energy_evaluator Self;

    typedef K::FT            FT;
    
    
    Bonded_contribution     bonded;
    Non_bonded_contribution non_bonded;
    static Covalent_structure*     s_S;

    template <class ConformationWithCovalentStructure>
    inline FT operator()(const ConformationWithCovalentStructure& C)const
    {
      return bonded(C, *Self::s_S) + non_bonded(C, *Self::s_S);
    }
      
    //For the minimizer, the input is a const array of double. We make a
    //sample and compute the energy from the sample.
    inline FT operator()(double* const C)const
    {
      Conformation c;
      SBL::Models::T_Conformation_traits<Conformation>::build(Self::s_S->get_number_of_embedded_particles()*3, C, C+(Self::s_S->get_number_of_embedded_particles()*3), c);
      return Energy_evaluator::operator()(c);
    }
    
  };//end class Energy_evaluator

  //Gradient Terms
  typedef SBL::CSB::T_Molecular_potential_energy_bond_length_gradient_harmonic
  <Conformation, Covalent_structure, Potential_energy_parameters>  Bond_length_gradient_term;
  typedef SBL::CSB::T_Molecular_potential_energy_bond_angle_gradient_harmonic
  <Conformation, Covalent_structure, Potential_energy_parameters>  Bond_angle_gradient_term;
  typedef SBL::CSB::T_Molecular_potential_energy_torsion_angle_gradient_in_linear_structure
  <Conformation, Covalent_structure, Potential_energy_parameters>  Torsion_angle_gradient_term;
  typedef SBL::CSB::T_Molecular_potential_energy_Lennard_Jones_gradient
  <Conformation, Covalent_structure, Potential_energy_parameters>  Lennard_Jones_gradient_term;

  //Gradient Contributions
  typedef SBL::CSB::T_Molecular_potential_energy_gradient_contribution
  <Bonds_visitor, Bond_length_gradient_term>                       Bond_length_gradient_contribution;
  typedef SBL::CSB::T_Molecular_potential_energy_gradient_contribution
  <Bond_angles_visitor, Bond_angle_gradient_term>                  Bond_angle_gradient_contribution;
  typedef SBL::CSB::T_Molecular_potential_energy_gradient_contribution
  <Torsion_angles_visitor, Torsion_angle_gradient_term>             Torsion_angle_gradient_contribution;
  typedef SBL::CSB::T_Molecular_potential_energy_gradient_contribution
  <Non_bonded_visitor, Lennard_Jones_gradient_term>                Lennard_Jones_gradient_contribution;

  //Gradient Function
  typedef SBL::CSB::T_Molecular_potential_energy_gradient
  <Bond_length_gradient_contribution,
   Bond_angle_gradient_contribution,
   Torsion_angle_gradient_contribution,
   Lennard_Jones_gradient_contribution>                            Molecular_potential_energy_gradient;

  class Gradient_evaluator
  {
  public:

    typedef Gradient_evaluator Self;
        
    Molecular_potential_energy_gradient gradient;
    static Covalent_structure*          s_S;

    template <class ConformationWithCovalentStructure>
    inline void operator()(const ConformationWithCovalentStructure& C, ConformationWithCovalentStructure& G)
    {
      std::vector<typename K::FT> coords;
      gradient(C, *s_S, coords);
      SBL::Models::T_Conformation_traits<ConformationWithCovalentStructure>::build(coords.size(), coords.begin(), coords.end(), G);
    }

    template <class ConformationWithCovalentStructure>
    inline void operator()(const ConformationWithCovalentStructure& C, typename K::FT* G)const
    {
      std::vector<typename K::FT> coords;
      gradient(C, *s_S, coords);
      for(std::size_t i = 0; i < coords.size(); i++)
	    G[i] = coords[i];
    }
      
    //For the minimizer, the input is a const array of double. We make a
    //sample and compute the energy from the sample.
    inline void operator()(typename K::FT* const C, typename K::FT* G)const
    {
      std::vector<typename K::FT> coords;
      for(unsigned i = 0; i < s_S->get_number_of_embedded_particles()*3; i++)
	coords.push_back(C[i]);
      Conformation s;
      SBL::Models::T_Conformation_traits<Conformation>::build(coords.size(), coords.begin(), coords.end(), s);
      Gradient_evaluator::operator()(s, G);
    }
    
  };//end class Gradient_evaluator
  
  
};//end class BLN69_traits

#endif
