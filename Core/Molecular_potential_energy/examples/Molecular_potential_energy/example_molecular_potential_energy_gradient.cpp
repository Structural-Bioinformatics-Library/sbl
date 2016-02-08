#include <iostream>

#include <SBL/CSB/Molecular_potential_energy.hpp>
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

typedef SBL::CSB::T_Molecular_potential_energy<Conformation::Covalent_structure, Potential_energy_parameters> Potential_energy;

#include <Molecular_potential_energy_gradient.hpp>
typedef SBL::CSB::T_Molecular_potential_energy_gradient<> Gradient_calculator;


int main(int argc, char *argv[])
{
  if(argc < 2)
    return -1;
  
  //Loads a Conformation ensemble file.
  Molecular_geometry_loader loader;
  loader.add_input_points_file_name(argv[1]);
  loader.load(true, std::cout);

  std::ofstream out("gradient.txt");
  
  for(unsigned i = 0; i < loader.get_geometric_model_ensemble().size(); i++)
    {
      Gradient_calculator::Conformation_type C;
      Gradient_calculator::Conformation_type_b Cb;
      Gradient_calculator::Conformation_type_b Cd;
      double res, resd, respeps, resmeps, resb, saveval, eps, diffdiv;
      int testi,testj ;
      double ddres[69][3], tgtres[69][3] ;
      for(unsigned j = 0; j < loader.get_geometric_model_ensemble()[i].dimension()/3; j++)
	{
          double x = loader.get_geometric_model_ensemble()[i][3*j];
          double y = loader.get_geometric_model_ensemble()[i][3*j+1];
          double z = loader.get_geometric_model_ensemble()[i][3*j+2];
          C.particles[j].index = j;
          C.particles[j].coordinates[0] = x;
          C.particles[j].coordinates[1] = y;
          C.particles[j].coordinates[2] = z;
          C.particles[j].particle_name = Gradient_calculator::Conformation_particle_name[j];
          C.particles[j].secondary_structure_name = Gradient_calculator::Conformation_secondary_structure[j];
          Cb.particles[j].coordinates[0] = 0.0 ;
          Cb.particles[j].coordinates[1] = 0.0 ;
          Cb.particles[j].coordinates[2] = 0.0 ;
          Cd.particles[j].coordinates[0] = 0.0 ;
          Cd.particles[j].coordinates[1] = 0.0 ;
          Cd.particles[j].coordinates[2] = 0.0 ;
          if(j > 0)
            {
              C.bonds[j-1].first  = j-1;
              C.bonds[j-1].second = j;
            }
	}
      
      resb = 1.0 ;
      Gradient_calculator::PotentialEnergy_get_potential_energy_b(&C, &Cb, resb) ;

      out << loader.get_geometric_model_ensemble()[i].dimension();
      for(unsigned j = 0; j < loader.get_geometric_model_ensemble()[i].dimension()/3; j++)
	out << " " << Cb.particles[j].coordinates[0] << " " << Cb.particles[j].coordinates[1] << " " << Cb.particles[j].coordinates[2];
      out << std::endl;
      
    }

  out.close();

  return 0;
}
