#include <iostream>

#include <SBL/CSB/Molecular_potential_energy.hpp>
#include <SBL/Models/Conformation_with_covalent_structure_traits.hpp>
#include <SBL/Models/Geometric_particle_traits.hpp>
#include <SBL/Models/Potential_energy_parameters_BLN.hpp>

//Load a PDB file
#include <SBL/Models/Conformations_file_loader.hpp>

typedef SBL::Models::T_Geometric_particle_traits<> Particle_traits;
typedef Particle_traits::Geometric_kernel K;
typedef SBL::Models::T_Potential_energy_parameters_BLN<K::FT>                                            Potential_energy_parameters;

class BLN69_particle : public Particle_traits::Particle_type
{
public:
  typedef double FT;
  typedef Potential_energy_parameters::Particle_name Particle_name;
  typedef Potential_energy_parameters::Secondary_structure_name Secondary_structure_name;
  Potential_energy_parameters::Particle_name particle_name;
  Potential_energy_parameters::Secondary_structure_name secondary_structure_name;
  inline BLN69_particle() : Particle_traits::Particle_type(){}
  inline BLN69_particle(K::FT x, K::FT y, K::FT z) : Particle_traits::Particle_type(x, y, z){}
  static const Potential_energy_parameters::Particle_name sequence[69];
  static const Potential_energy_parameters::Secondary_structure_name secondary_structure[69];
};

const Potential_energy_parameters::Particle_name BLN69_particle::sequence[69] =
  {Potential_energy_parameters::B,
   Potential_energy_parameters::B,
   Potential_energy_parameters::B,
   Potential_energy_parameters::B,
   Potential_energy_parameters::B,
   Potential_energy_parameters::B,
   Potential_energy_parameters::B,
   Potential_energy_parameters::B,
   Potential_energy_parameters::B,
   Potential_energy_parameters::N,
   Potential_energy_parameters::N,
   Potential_energy_parameters::N,
   Potential_energy_parameters::L,
   Potential_energy_parameters::B,
   Potential_energy_parameters::L,
   Potential_energy_parameters::B,
   Potential_energy_parameters::L,
   Potential_energy_parameters::B,
   Potential_energy_parameters::L,
   Potential_energy_parameters::B,
   Potential_energy_parameters::N,
   Potential_energy_parameters::N,
   Potential_energy_parameters::N,
   Potential_energy_parameters::B,
   Potential_energy_parameters::B,
   Potential_energy_parameters::B,
   Potential_energy_parameters::B,
   Potential_energy_parameters::B,
   Potential_energy_parameters::B,
   Potential_energy_parameters::B,
   Potential_energy_parameters::B,
   Potential_energy_parameters::B,
   Potential_energy_parameters::N,
   Potential_energy_parameters::N,
   Potential_energy_parameters::N,
   Potential_energy_parameters::L,
   Potential_energy_parameters::B,
   Potential_energy_parameters::L,
   Potential_energy_parameters::B,
   Potential_energy_parameters::L,
   Potential_energy_parameters::B,
   Potential_energy_parameters::L,
   Potential_energy_parameters::B,
   Potential_energy_parameters::N,
   Potential_energy_parameters::N,
   Potential_energy_parameters::N,
   Potential_energy_parameters::B,
   Potential_energy_parameters::B,
   Potential_energy_parameters::B,
   Potential_energy_parameters::B,
   Potential_energy_parameters::B,
   Potential_energy_parameters::B,
   Potential_energy_parameters::B,
   Potential_energy_parameters::B,
   Potential_energy_parameters::B,
   Potential_energy_parameters::N,
   Potential_energy_parameters::N,
   Potential_energy_parameters::N,
   Potential_energy_parameters::L,
   Potential_energy_parameters::B,
   Potential_energy_parameters::L,
   Potential_energy_parameters::B,
   Potential_energy_parameters::L,
   Potential_energy_parameters::B,
   Potential_energy_parameters::L,
   Potential_energy_parameters::B,
   Potential_energy_parameters::L,
   Potential_energy_parameters::B,
   Potential_energy_parameters::L};

const Potential_energy_parameters::Secondary_structure_name BLN69_particle::secondary_structure[69] =
  {Potential_energy_parameters::E,
   Potential_energy_parameters::E,
   Potential_energy_parameters::E,
   Potential_energy_parameters::E,
   Potential_energy_parameters::E,
   Potential_energy_parameters::E,
   Potential_energy_parameters::E,
   Potential_energy_parameters::T,
   Potential_energy_parameters::T,
   Potential_energy_parameters::T,
   Potential_energy_parameters::T,
   Potential_energy_parameters::E,
   Potential_energy_parameters::E,
   Potential_energy_parameters::E,
   Potential_energy_parameters::E,
   Potential_energy_parameters::E,
   Potential_energy_parameters::E,
   Potential_energy_parameters::E,
   Potential_energy_parameters::T,
   Potential_energy_parameters::T,
   Potential_energy_parameters::T,
   Potential_energy_parameters::T,
   Potential_energy_parameters::E,
   Potential_energy_parameters::E,
   Potential_energy_parameters::E,
   Potential_energy_parameters::E,
   Potential_energy_parameters::E,
   Potential_energy_parameters::E,
   Potential_energy_parameters::E,
   Potential_energy_parameters::E,
   Potential_energy_parameters::T,
   Potential_energy_parameters::T,
   Potential_energy_parameters::T,
   Potential_energy_parameters::T,
   Potential_energy_parameters::E,
   Potential_energy_parameters::E,
   Potential_energy_parameters::E,
   Potential_energy_parameters::E,
   Potential_energy_parameters::E,
   Potential_energy_parameters::E,
   Potential_energy_parameters::E,
   Potential_energy_parameters::T,
   Potential_energy_parameters::T,
   Potential_energy_parameters::T,
   Potential_energy_parameters::T,
   Potential_energy_parameters::E,
   Potential_energy_parameters::E,
   Potential_energy_parameters::E,
   Potential_energy_parameters::E,
   Potential_energy_parameters::E,
   Potential_energy_parameters::E,
   Potential_energy_parameters::E,
   Potential_energy_parameters::E,
   Potential_energy_parameters::T,
   Potential_energy_parameters::T,
   Potential_energy_parameters::T,
   Potential_energy_parameters::T,
   Potential_energy_parameters::E,
   Potential_energy_parameters::E,
   Potential_energy_parameters::E,
   Potential_energy_parameters::E,
   Potential_energy_parameters::E,
   Potential_energy_parameters::E,
   Potential_energy_parameters::E,
   Potential_energy_parameters::E,
   Potential_energy_parameters::E,
   Potential_energy_parameters::E,
   Potential_energy_parameters::E,
   Potential_energy_parameters::E};

typedef SBL::Models::T_Conformation_with_covalent_structure_traits<BLN69_particle> Conformation_traits;
typedef Conformation_traits::Conformation                                          Conformation;

class BLN69_conformation_builder
{
public:
      template<class PointD>
      inline Conformation operator()(const PointD& p)
      {
	Conformation C(p.dimension(), p.cartesian_begin(), p.cartesian_end());
	for(unsigned i = 0; i < p.dimension()/3; i++)
	  {
	    BLN69_particle q(p[i*3], p[i*3+1], p[i*3+2]);
	    q.particle_name = BLN69_particle::sequence[i];
	    q.secondary_structure_name = BLN69_particle::secondary_structure[i];
	    C.get_covalent_structure().add_particle(q);
	    if(i > 0)
	      C.get_covalent_structure().add_bond(i-1, i);
	  }
	return C;
      }
      template <class ESBTLMolecularSystem>
      inline Conformation operator()(const ESBTLMolecularSystem& system, unsigned model)
      {
	return Conformation();
      }  
};


typedef SBL::Models::T_Conformations_file_loader<Conformation, BLN69_conformation_builder>      Molecular_geometry_loader;

typedef SBL::CSB::T_Molecular_potential_energy<Conformation::Covalent_structure, Potential_energy_parameters> Potential_energy;

int main(int argc, char *argv[])
{
  if(argc < 2)
    return -1;
  
  //Loads a Conformation ensemble file.
  Molecular_geometry_loader loader;
  loader.add_input_points_file_name(argv[1]);
  loader.load(true, std::cout);

  Potential_energy calculator;
  for(unsigned i = 0; i < loader.get_geometric_model_ensemble().size(); i++)
    std::cout << calculator(loader.get_geometric_model_ensemble()[i].get_covalent_structure()) << std::endl;

  return 0;
}
