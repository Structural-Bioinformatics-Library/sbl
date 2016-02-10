#include <iostream>

#include <SBL/CSB/Molecular_potential_energy_gradient.hpp>
#include <SBL/CSB/Molecular_covalent_structure.hpp>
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

typedef SBL::CSB::T_Molecular_covalent_structure<BLN69_particle> Covalent_structure;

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
};

typedef SBL::Models::T_Conformation_with_covalent_structure_traits<Covalent_structure, Covalent_structure_builder> Conformation_traits;
typedef Conformation_traits::Conformation                                          Conformation;

typedef SBL::Models::T_Conformations_file_loader<Conformation>      Molecular_geometry_loader;

typedef SBL::CSB::T_Molecular_potential_energy_gradient<Covalent_structure, Potential_energy_parameters> Gradient_calculator;


int main(int argc, char *argv[])
{
  if(argc < 2)
    return -1;
  
  //Loads a Conformation ensemble file.
  Molecular_geometry_loader loader;
  loader.add_input_points_file_name(argv[1]);
  loader.load(true, std::cout);
      

  std::ofstream out("gradient.txt");
  Gradient_calculator gradient;
  
  for(unsigned i = 0; i < loader.get_geometric_model_ensemble(0).size(); i++)
    {
      double* C = new double[207];
      double* G = new double[207];
      for(unsigned j = 0; j < loader.get_geometric_model_ensemble(0)[i].dimension(); j++)
	C[j] = loader.get_geometric_model_ensemble(0)[i][j];
      gradient(C, G);

      out << loader.get_geometric_model_ensemble(0)[i].dimension();
      for(unsigned j = 0; j < loader.get_geometric_model_ensemble(0)[i].dimension(); j++)
	out << " " << G[j];
      out << std::endl;

    }

  out.close();

  return 0;
}
