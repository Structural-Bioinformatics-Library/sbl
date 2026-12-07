#ifndef _BLN69_TRAITS_HPP_
#define _BLN69_TRAITS_HPP_

#include <SBL/CSB/Conformation_traits_vector.hpp>
#include <SBL/CSB/Conformation_traits_with_covalent_structure.hpp>
#include <SBL/Models/Geometric_particle_traits.hpp>
#include <SBL/Models/Unit_system_traits_for_potential_energy.hpp>
#include <SBL/Models/Unit_system_traits_none_AKMA.hpp>
#include <SBL/IO/Potential_energy_parameters_loader.hpp>
#include <boost/random.hpp>
#include <boost/generator_iterator.hpp>

#include <SBL/CSB/Molecular_covalent_structure.hpp>
#include <SBL/CSB/Particle_info_string.hpp>
#include <SBL/CSB/Covalent_structure_builder_for_BLN69.hpp>
#include <SBL/CSB/Molecular_potential_energy_linear_structure.hpp>
#include <SBL/CSB/Molecular_covalent_structure_FF_parameterized_builder.hpp>

class BLN69_traits
{
public:
  
  typedef SBL::Models::T_Geometric_particle_traits<>            Particle_traits_base;
  typedef Particle_traits_base::Geometric_kernel                K;
  
  typedef SBL::CSB::T_Molecular_covalent_structure<std::string> Covalent_structure_base;
  typedef SBL::CSB::T_Covalent_structure_builder_for_BLN69
  <Covalent_structure_base>                                     Covalent_structure_builder;

  typedef SBL::Models::T_Unit_system_traits_none_AKMA<K::FT>    UST_base;
  typedef SBL::Models::T_Unit_system_traits_for_potential_energy
  <UST_base>                                                    Unit_system_traits;
  typedef SBL::IO::T_Potential_energy_parameters_loader
  <Covalent_structure_base, Unit_system_traits>                 Potential_energy_parameters_loader;

  //Build_structure_parameters makes from the structure as built the covalent structure the energy
  //works on, and its parameters
  typedef SBL::CSB::T_Molecular_covalent_structure_FF_parameterized_builder
  <Covalent_structure_base, Potential_energy_parameters_loader> Build_structure_parameters;
  typedef Build_structure_parameters::Covalent_structure          Covalent_structure;

  typedef std::vector<K::FT>                                        Conformation_base;
  typedef SBL::CSB::T_Conformation_with_covalent_structure
  <Conformation_base, Covalent_structure>                           Conformation;
  
  typedef SBL::CSB::T_Bonded_particles_visitor<Covalent_structure>  Bonds_visitor;
  
  typedef SBL::CSB::T_Bond_angles_visitor<Covalent_structure>       Bond_angles_visitor;
  
  typedef SBL::CSB::T_Dihedral_angles_visitor<Covalent_structure>   Torsion_angles_visitor;
  
  typedef SBL::CSB::T_Unbonded_particles_visitor<Covalent_structure>Non_bonded_visitor;


  
  typedef SBL::CSB::T_Molecular_potential_energy_linear_structure_bonded_contribution
  <Conformation, Covalent_structure>   Bonded_contribution;
  
  typedef SBL::CSB::T_Molecular_potential_energy_Lennard_Jones_term
  <Conformation, Covalent_structure>   Lennard_Jones_term;

  typedef SBL::CSB::T_Molecular_potential_energy_contribution
  <Non_bonded_visitor, Lennard_Jones_term>                          Non_bonded_contribution;

  //The energy, which gives its gradient, energy(Cs, Ss, gradients)
  typedef SBL::CSB::T_Molecular_potential_energy
  <Bonded_contribution, Non_bonded_contribution>                    Molecular_potential_energy_gradient;

  class Energy_evaluator
  {

  public:

    typedef Energy_evaluator Self;

    typedef K::FT            FT;
    
    
    Bonded_contribution     bonded;
    Non_bonded_contribution non_bonded;
    static std::vector<Covalent_structure>* s_S;  // the energy takes a vector of covalent structures

    template <class ConformationWithCovalentStructure>
    inline FT operator()(const ConformationWithCovalentStructure& C)const
    {
      const std::vector<Conformation> Cs(1, C);
      return bonded(Cs, *Self::s_S) + non_bonded(Cs, *Self::s_S);
    }
      
    //For the minimizer, the input is a const array of double. We make a
    //sample and compute the energy from the sample.
    inline FT operator()(double* const C)const
    {
      Conformation c;
      SBL::CSB::T_Conformation_traits<Conformation>::build((*Self::s_S)[0].get_number_of_embedded_particles()*3, C, C+((*Self::s_S)[0].get_number_of_embedded_particles()*3), c);
      return Energy_evaluator::operator()(c);
    }
    
  };//end class Energy_evaluator

  class Gradient_evaluator
  {
  public:

    typedef Gradient_evaluator Self;
        
    Molecular_potential_energy_gradient gradient;
    static std::vector<Covalent_structure>* s_S;  // the gradient takes a vector of covalent structures

    template <class ConformationWithCovalentStructure>
    inline void operator()(const ConformationWithCovalentStructure& C, ConformationWithCovalentStructure& G)
    {
      std::vector<std::vector<typename K::FT> > gradients;  // one gradient per structure
      gradient(std::vector<Conformation>(1, C), *s_S, gradients);
      const std::vector<typename K::FT>& coords = gradients[0];
      SBL::CSB::T_Conformation_traits<ConformationWithCovalentStructure>::build(coords.size(), coords.begin(), coords.end(), G);
    }

    template <class ConformationWithCovalentStructure>
    inline void operator()(const ConformationWithCovalentStructure& C, typename K::FT* G)const
    {
      std::vector<std::vector<typename K::FT> > gradients;  // one gradient per structure
      gradient(std::vector<Conformation>(1, C), *s_S, gradients);
      const std::vector<typename K::FT>& coords = gradients[0];
      for(std::size_t i = 0; i < coords.size(); i++)
	    G[i] = coords[i];
    }
      
    //For the minimizer, the input is a const array of double. We make a
    //sample and compute the energy from the sample.
    inline void operator()(typename K::FT* const C, typename K::FT* G)const
    {
      std::vector<typename K::FT> coords;
      for(unsigned i = 0; i < (*s_S)[0].get_number_of_embedded_particles()*3; i++)
	coords.push_back(C[i]);
      Conformation s;
      SBL::CSB::T_Conformation_traits<Conformation>::build(coords.size(), coords.begin(), coords.end(), s);
      Gradient_evaluator::operator()(s, G);
    }
    
  };//end class Gradient_evaluator
  
  
};//end class BLN69_traits

#endif
