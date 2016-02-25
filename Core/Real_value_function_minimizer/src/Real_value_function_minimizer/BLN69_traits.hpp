#ifndef _BLN69_TRAITS_HPP_
#define _BLN69_TRAITS_HPP_

#include <SBL/Models/Conformation_with_covalent_structure_traits.hpp>
#include <SBL/Models/Geometric_particle_traits.hpp>
#include <SBL/Models/Potential_energy_parameters_BLN.hpp>

#include <SBL/CSB/Molecular_covalent_structure.hpp>

class BLN69_traits
{
public:
  
  typedef SBL::Models::T_Geometric_particle_traits<>            Particle_traits_base;
  typedef Particle_traits_base::Geometric_kernel                K;
  typedef SBL::Models::T_Potential_energy_parameters_BLN<K::FT> Potential_energy_parameters;
  
  class BLN69_particle : public Particle_traits_base::Particle_type
  {
  public:
    typedef double FT;
    typedef Potential_energy_parameters::Particle_name Particle_name;
    typedef Potential_energy_parameters::Secondary_structure_name Secondary_structure_name;
    Potential_energy_parameters::Particle_name particle_name;
    Potential_energy_parameters::Secondary_structure_name secondary_structure_name;
    inline BLN69_particle() : Particle_traits_base::Particle_type(){}
    inline BLN69_particle(K::FT x, K::FT y, K::FT z) : Particle_traits_base::Particle_type(x, y, z){}
    static const Potential_energy_parameters::Particle_name sequence[69];
    static const Potential_energy_parameters::Secondary_structure_name secondary_structure[69];
  };//end class BLN69_particle
  
  typedef SBL::CSB::T_Molecular_covalent_structure<BLN69_particle>                   Covalent_structure;

  class Covalent_structure_builder
  {
  public:
    template <class ConformationType>
    inline void operator()(ConformationType& C)
    {
      for(unsigned i = 0; i < C.dimension()/3; i++)
	{
	  BLN69_particle p(C[i*3], C[i*3+1], C[i*3+2]);
	  p.particle_name = BLN69_particle::sequence[i];
	  p.secondary_structure_name = BLN69_particle::secondary_structure[i];
	  C.get_covalent_structure().add_particle(p);
	  if(i > 0)
	    C.get_covalent_structure().add_bond(i-1, i);
	}
    }
  };//end class Covalent_structure_builder
  
  typedef SBL::Models::T_Conformation_with_covalent_structure_traits<Covalent_structure, Covalent_structure_builder> Conformation_traits;
  typedef Conformation_traits::Conformation                                          Conformation;

};//end class BLN69_traits
  
const BLN69_traits::Potential_energy_parameters::Particle_name
BLN69_traits::BLN69_particle::sequence[69] =
  {
    BLN69_traits::Potential_energy_parameters::B,
    BLN69_traits::Potential_energy_parameters::B,
    BLN69_traits::Potential_energy_parameters::B,
    BLN69_traits::Potential_energy_parameters::B,
    BLN69_traits::Potential_energy_parameters::B,
    BLN69_traits::Potential_energy_parameters::B,
    BLN69_traits::Potential_energy_parameters::B,
    BLN69_traits::Potential_energy_parameters::B,
    BLN69_traits::Potential_energy_parameters::B,
    BLN69_traits::Potential_energy_parameters::N,
    BLN69_traits::Potential_energy_parameters::N,
    BLN69_traits::Potential_energy_parameters::N,
    BLN69_traits::Potential_energy_parameters::L,
    BLN69_traits::Potential_energy_parameters::B,
    BLN69_traits::Potential_energy_parameters::L,
    BLN69_traits::Potential_energy_parameters::B,
    BLN69_traits::Potential_energy_parameters::L,
    BLN69_traits::Potential_energy_parameters::B,
    BLN69_traits::Potential_energy_parameters::L,
    BLN69_traits::Potential_energy_parameters::B,
    BLN69_traits::Potential_energy_parameters::N,
    BLN69_traits::Potential_energy_parameters::N,
    BLN69_traits::Potential_energy_parameters::N,
    BLN69_traits::Potential_energy_parameters::B,
    BLN69_traits::Potential_energy_parameters::B,
    BLN69_traits::Potential_energy_parameters::B,
    BLN69_traits::Potential_energy_parameters::B,
    BLN69_traits::Potential_energy_parameters::B,
    BLN69_traits::Potential_energy_parameters::B,
    BLN69_traits::Potential_energy_parameters::B,
    BLN69_traits::Potential_energy_parameters::B,
    BLN69_traits::Potential_energy_parameters::B,
    BLN69_traits::Potential_energy_parameters::N,
    BLN69_traits::Potential_energy_parameters::N,
    BLN69_traits::Potential_energy_parameters::N,
    BLN69_traits::Potential_energy_parameters::L,
    BLN69_traits::Potential_energy_parameters::B,
    BLN69_traits::Potential_energy_parameters::L,
    BLN69_traits::Potential_energy_parameters::B,
    BLN69_traits::Potential_energy_parameters::L,
    BLN69_traits::Potential_energy_parameters::B,
    BLN69_traits::Potential_energy_parameters::L,
    BLN69_traits::Potential_energy_parameters::B,
    BLN69_traits::Potential_energy_parameters::N,
    BLN69_traits::Potential_energy_parameters::N,
    BLN69_traits::Potential_energy_parameters::N,
    BLN69_traits::Potential_energy_parameters::B,
    BLN69_traits::Potential_energy_parameters::B,
    BLN69_traits::Potential_energy_parameters::B,
    BLN69_traits::Potential_energy_parameters::B,
    BLN69_traits::Potential_energy_parameters::B,
    BLN69_traits::Potential_energy_parameters::B,
    BLN69_traits::Potential_energy_parameters::B,
    BLN69_traits::Potential_energy_parameters::B,
    BLN69_traits::Potential_energy_parameters::B,
    BLN69_traits::Potential_energy_parameters::N,
    BLN69_traits::Potential_energy_parameters::N,
    BLN69_traits::Potential_energy_parameters::N,
    BLN69_traits::Potential_energy_parameters::L,
    BLN69_traits::Potential_energy_parameters::B,
    BLN69_traits::Potential_energy_parameters::L,
    BLN69_traits::Potential_energy_parameters::B,
    BLN69_traits::Potential_energy_parameters::L,
    BLN69_traits::Potential_energy_parameters::B,
    BLN69_traits::Potential_energy_parameters::L,
    BLN69_traits::Potential_energy_parameters::B,
    BLN69_traits::Potential_energy_parameters::L,
    BLN69_traits::Potential_energy_parameters::B,
    BLN69_traits::Potential_energy_parameters::L
  };

const BLN69_traits::Potential_energy_parameters::Secondary_structure_name
BLN69_traits::BLN69_particle::secondary_structure[69] =
  {
    BLN69_traits::Potential_energy_parameters::E,
    BLN69_traits::Potential_energy_parameters::E,
    BLN69_traits::Potential_energy_parameters::E,
    BLN69_traits::Potential_energy_parameters::E,
    BLN69_traits::Potential_energy_parameters::E,
    BLN69_traits::Potential_energy_parameters::E,
    BLN69_traits::Potential_energy_parameters::E,
    BLN69_traits::Potential_energy_parameters::T,
    BLN69_traits::Potential_energy_parameters::T,
    BLN69_traits::Potential_energy_parameters::T,
    BLN69_traits::Potential_energy_parameters::T,
    BLN69_traits::Potential_energy_parameters::E,
    BLN69_traits::Potential_energy_parameters::E,
    BLN69_traits::Potential_energy_parameters::E,
    BLN69_traits::Potential_energy_parameters::E,
    BLN69_traits::Potential_energy_parameters::E,
    BLN69_traits::Potential_energy_parameters::E,
    BLN69_traits::Potential_energy_parameters::E,
    BLN69_traits::Potential_energy_parameters::T,
    BLN69_traits::Potential_energy_parameters::T,
    BLN69_traits::Potential_energy_parameters::T,
    BLN69_traits::Potential_energy_parameters::T,
    BLN69_traits::Potential_energy_parameters::E,
    BLN69_traits::Potential_energy_parameters::E,
    BLN69_traits::Potential_energy_parameters::E,
    BLN69_traits::Potential_energy_parameters::E,
    BLN69_traits::Potential_energy_parameters::E,
    BLN69_traits::Potential_energy_parameters::E,
    BLN69_traits::Potential_energy_parameters::E,
    BLN69_traits::Potential_energy_parameters::E,
    BLN69_traits::Potential_energy_parameters::T,
    BLN69_traits::Potential_energy_parameters::T,
    BLN69_traits::Potential_energy_parameters::T,
    BLN69_traits::Potential_energy_parameters::T,
    BLN69_traits::Potential_energy_parameters::E,
    BLN69_traits::Potential_energy_parameters::E,
    BLN69_traits::Potential_energy_parameters::E,
    BLN69_traits::Potential_energy_parameters::E,
    BLN69_traits::Potential_energy_parameters::E,
    BLN69_traits::Potential_energy_parameters::E,
    BLN69_traits::Potential_energy_parameters::E,
    BLN69_traits::Potential_energy_parameters::T,
    BLN69_traits::Potential_energy_parameters::T,
    BLN69_traits::Potential_energy_parameters::T,
    BLN69_traits::Potential_energy_parameters::T,
    BLN69_traits::Potential_energy_parameters::E,
    BLN69_traits::Potential_energy_parameters::E,
    BLN69_traits::Potential_energy_parameters::E,
    BLN69_traits::Potential_energy_parameters::E,
    BLN69_traits::Potential_energy_parameters::E,
    BLN69_traits::Potential_energy_parameters::E,
    BLN69_traits::Potential_energy_parameters::E,
    BLN69_traits::Potential_energy_parameters::E,
    BLN69_traits::Potential_energy_parameters::T,
    BLN69_traits::Potential_energy_parameters::T,
    BLN69_traits::Potential_energy_parameters::T,
    BLN69_traits::Potential_energy_parameters::T,
    BLN69_traits::Potential_energy_parameters::E,
    BLN69_traits::Potential_energy_parameters::E,
    BLN69_traits::Potential_energy_parameters::E,
    BLN69_traits::Potential_energy_parameters::E,
    BLN69_traits::Potential_energy_parameters::E,
    BLN69_traits::Potential_energy_parameters::E,
    BLN69_traits::Potential_energy_parameters::E,
    BLN69_traits::Potential_energy_parameters::E,
    BLN69_traits::Potential_energy_parameters::E,
    BLN69_traits::Potential_energy_parameters::E,
    BLN69_traits::Potential_energy_parameters::E,
    BLN69_traits::Potential_energy_parameters::E
  };

#endif
