#ifndef _BLN69_TRAITS_HPP_
#define _BLN69_TRAITS_HPP_

#include "Conformation_to_PDB.hpp"
#include <SBL/Models/Conformation_with_covalent_structure_traits.hpp>
#include <SBL/Models/Geometric_particle_traits.hpp>
#include <SBL/Models/Potential_energy_parameters_BLN.hpp>
#include <boost/random.hpp>
#include <boost/generator_iterator.hpp>

#include <SBL/Models/Conformation_with_implicit_height_traits.hpp>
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
      for(int i = 0; i < C.dimension()/3; i++)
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
  typedef Conformation_traits::Conformation Conformation;

  class Internal_coordinates_to_cartesian
  {
  public:

    inline void operator()(const std::vector<K::FT>& ic, std::vector<K::FT>& cc)const
    {
      this->ic2cart(ic, cc);
    }
    
  private:
    inline K::FT& get_x(std::vector<K::FT>& cc, unsigned i)const
    {
      return cc[3*(i-1)];
    }

    inline K::FT& get_y(std::vector<K::FT>& cc, unsigned i)const
    {
      return cc[3*(i-1)+1];
    }

    inline K::FT& get_z(std::vector<K::FT>& cc, unsigned i)const
    {
      return cc[3*(i-1)+2];
    }

    inline const K::FT& get_bond_distance(const std::vector<K::FT>& ic, unsigned i)const
    {
      return ic[3*(i-1)];
    }

    inline const K::FT& get_bond_angle(const std::vector<K::FT>& ic, unsigned i)const
    {
      return ic[3*(i-1)+1];
    }

    inline const K::FT& get_torsion_angle(const std::vector<K::FT>& ic, unsigned i)const
    {
      return ic[3*(i-1)+2];
    }

    inline void ic2cart(const std::vector<K::FT>& ic, std::vector<K::FT>& cc)const
    {
      cc.clear();
      cc.reserve(ic.size());
      cc.resize(ic.size(), 0);

      this->get_x(cc, 1) = 0;
      this->get_y(cc, 1) = 0;
      this->get_z(cc, 1) = 0;
      this->get_x(cc, 2) = 0;
      this->get_y(cc, 2) = 0;
      this->get_z(cc, 2) = this->get_bond_distance(ic, 2);
      this->get_x(cc, 3) = 0;
      this->get_y(cc, 3) = std::sin(this->get_bond_angle(ic, 3))*this->get_bond_distance(ic, 3);
      this->get_z(cc, 3) = this->get_z(cc, 2) - std::cos(this->get_bond_angle(ic, 3))*this->get_bond_distance(ic, 3);

      for(unsigned i = 4; i <= ic.size()/3; i++)
	{
	  K::FT r = this->get_bond_distance(ic, i);
	  K::FT theta = this->get_bond_angle(ic, i);
	  K::FT psi = this->get_torsion_angle(ic, i);
	  K::FT D21 = -r*std::cos(theta);
	  K::FT D22 = r*std::sin(theta)*std::cos(psi);
	  K::FT D23 = r*std::sin(theta)*std::sin(psi);
	  K::FT AB1 = (this->get_x(cc, i-2)-this->get_x(cc, i-3))/this->get_bond_distance(ic, i-2);
	  K::FT AB2 = (this->get_y(cc, i-2)-this->get_y(cc, i-3))/this->get_bond_distance(ic, i-2);
	  K::FT AB3 = (this->get_z(cc, i-2)-this->get_z(cc, i-3))/this->get_bond_distance(ic, i-2);
	  K::FT BC1 = (this->get_x(cc, i-1)-this->get_x(cc, i-2))/this->get_bond_distance(ic, i-1);
	  K::FT BC2 = (this->get_y(cc, i-1)-this->get_y(cc, i-2))/this->get_bond_distance(ic, i-1);
	  K::FT BC3 = (this->get_z(cc, i-1)-this->get_z(cc, i-2))/this->get_bond_distance(ic, i-1);
	  K::FT N1 = AB2*BC3 - BC2*AB3;
	  K::FT N2 = BC1*AB3 - AB1*BC3;
	  K::FT N3 = AB1*BC2 - BC1*AB2;
	  K::FT DN = std::sqrt(N1*N1 + N2*N2 + N3*N3);
	  N1 /= DN; N2 /= DN; N3 /= DN;
	  K::FT Y1 = N2*BC3 - BC2*N3;
	  K::FT Y2 = BC1*N3 - N1*BC3;
	  K::FT Y3 = N1*BC2 - BC1*N2;
	  K::FT M11 = BC1;
	  K::FT M21 = BC2;
	  K::FT M31 = BC3;
	  K::FT M12 = Y1;
	  K::FT M22 = Y2;
	  K::FT M32 = Y3;
	  K::FT M13 = N1;
	  K::FT M23 = N2;
	  K::FT M33 = N3;
	  K::FT D1 = M11*D21 + M12*D22 + M13*D23;
	  K::FT D2 = M21*D21 + M22*D22 + M23*D23;
	  K::FT D3 = M31*D21 + M32*D22 + M33*D23;

	  this->get_x(cc, i) = this->get_x(cc, i-1) + D1;
	  this->get_y(cc, i) = this->get_y(cc, i-1) + D2;
	  this->get_z(cc, i) = this->get_z(cc, i-1) + D3;
	}
    }
    
  };//end class Internal_coordinates_to_cartesian
  
  //Generation of a random conformation of BLN69
  template <class ELSampleType>
  class T_BLN69_random_generator
  {
  public:
    Internal_coordinates_to_cartesian ic2cart;
    boost::mt19937             rng;
    boost::uniform_real<>      distribution;
    boost::variate_generator
      <boost::mt19937,
       boost::uniform_real<> > dice;
    inline T_BLN69_random_generator(void)
      : rng(std::time(NULL)),
	distribution(boost::uniform_real<>(-CGAL_PI, CGAL_PI)),
	dice(boost::variate_generator<boost::mt19937, boost::uniform_real<> >(this->rng, this->distribution))
    {}
  public:
    inline ELSampleType operator()(void)
    {
      std::vector<K::FT> ic(207, 0);

      //bond lengths
      for(unsigned i = 1; i < ic.size()/3; i++)
	ic[3*i] = 1.;
      
      //bond angles
      for(unsigned i = 2; i < ic.size()/3; i++)
	ic[3*i+1] = 1.8326;
      
      //torsion angles
      for(unsigned i = 3; i < ic.size()/3; i++)
	ic[3*i+2] = this->dice();

      std::vector<K::FT> coords;
      this->ic2cart(ic, coords);

      return ELSampleType(coords.size(), coords.begin(), coords.end());
    }
    
  private:
    
  };//end class T_BLN69_random_generator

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

//Specialization of PDB writer for BLN69 Conformation (for Record_new_sample_module)
namespace SBL
{
  template <class HeightFunctor>
  class T_Conformation_to_PDB<SBL::Models::T_Conformation_with_implicit_height<HeightFunctor, BLN69_traits::Conformation> >
  {
    BLN69_traits::Internal_coordinates_to_cartesian ic2cart;
  public:
    std::ostream& operator()(const SBL::Models::T_Conformation_with_implicit_height<HeightFunctor, BLN69_traits::Conformation>& C, std::ostream& out)const
    {
      //coordinates of conformations are stored as internal
      //coordinates. The name cartesian comes from the CGAL data
      //structure, and has no semantic value in this context.
      std::vector<typename BLN69_traits::K::FT> ic(C.cartesian_begin(), C.cartesian_end());
      std::vector<typename BLN69_traits::K::FT> cc;
      this->ic2cart(ic, cc);
	
      for(unsigned i = 0; i < cc.size()/3; i++)
	{
	  std::string resname;
	  switch(BLN69_traits::BLN69_particle::sequence[i])
	    {
	    case BLN69_traits::Potential_energy_parameters::B : resname = "ASX"; break;
	    case BLN69_traits::Potential_energy_parameters::L : resname = "LEU"; break;
	    case BLN69_traits::Potential_energy_parameters::N : resname = "ASN"; break;
	    }
	  std::ostringstream oss_index;
	  if(i < 9)
	    oss_index << "    " << (i+1);
	  else if(i < 99)
	    oss_index << "   " << (i+1);
	  else if(i < 999)
	    oss_index << "  " << (i+1);
	  else if(i < 9999)
	    oss_index << " " << (i+1);
	  else
	    oss_index << (i+1);
	  std::ostringstream oss_coords;
	  oss_coords.precision(2);
	  oss_coords << std::fixed;
	  
	  if(0 <= cc[(3*i+0)] && cc[(3*i+0)] < 10)
	    oss_coords << "    " << cc[(3*i+0)];
	  else if(10 <= cc[(3*i+0)] && cc[(3*i+0)] < 100)
	    oss_coords << "   " << cc[(3*i+0)];
	  else if(100 <= cc[(3*i+0)] && cc[(3*i+0)] < 1000)
	    oss_coords << "  " << cc[(3*i+0)];
	  else if(1000 <= cc[(3*i+0)] && cc[(3*i+0)] < 10000)
	    oss_coords << " " << cc[(3*i+0)];
	  else if(10000 <= cc[(3*i+0)] && cc[(3*i+0)] < 100000)
	    oss_coords << cc[(3*i+0)];
	  else if(-10 < cc[(3*i+0)] && cc[(3*i+0)] < 0)
	    oss_coords << "   " << cc[(3*i+0)];
	  else if(-100 < cc[(3*i+0)] && cc[(3*i+0)] <= -10)
	    oss_coords << "  " << cc[(3*i+0)];
	  else if(-1000 < cc[(3*i+0)] && cc[(3*i+0)] <= -100)
	    oss_coords << " " << cc[(3*i+0)];
	  else if(-10000 < cc[(3*i+0)] && cc[(3*i+0)] <= -1000)
	    oss_coords << cc[(3*i+0)];
	  
	  if(0 <= cc[(3*i+1)] && cc[(3*i+1)] < 10)
	    oss_coords << "    " << cc[(3*i+1)];
	  else if(10 <= cc[(3*i+1)] && cc[(3*i+1)] < 100)
	    oss_coords << "   " << cc[(3*i+1)];
	  else if(100 <= cc[(3*i+1)] && cc[(3*i+1)] < 1000)
	    oss_coords << "  " << cc[(3*i+1)];
	  else if(1000 <= cc[(3*i+1)] && cc[(3*i+1)] < 10000)
	    oss_coords << " " << cc[(3*i+1)];
	  else if(10000 <= cc[(3*i+1)] && cc[(3*i+1)] < 100000)
	    oss_coords << cc[(3*i+1)];
	  else if(-10 < cc[(3*i+1)] && cc[(3*i+1)] < 0)
	    oss_coords << "   " << cc[(3*i+1)];
	  else if(-100 < cc[(3*i+1)] && cc[(3*i+1)] <= -10)
	    oss_coords << "  " << cc[(3*i+1)];
	  else if(-1000 < cc[(3*i+1)] && cc[(3*i+1)] <= -100)
	    oss_coords << " " << cc[(3*i+1)];
	  else if(-10000 < cc[(3*i+1)] && cc[(3*i+1)] <= -1000)
	    oss_coords << cc[(3*i+1)];
	  
	  if(0 <= cc[(3*i+2)] && cc[(3*i+2)] < 10)
	    oss_coords << "    " << cc[(3*i+2)];
	  else if(10 <= cc[(3*i+2)] && cc[(3*i+2)] < 100)
	    oss_coords << "   " << cc[(3*i+2)];
	  else if(100 <= cc[(3*i+2)] && cc[(3*i+2)] < 1000)
	    oss_coords << "  " << cc[(3*i+2)];
	  else if(1000 <= cc[(3*i+2)] && cc[(3*i+2)] < 10000)
	    oss_coords << " " << cc[(3*i+2)];
	  else if(10000 <= cc[(3*i+2)] && cc[(3*i+2)] < 100000)
	    oss_coords << cc[(3*i+2)];
	  else if(-10 < cc[(3*i+2)] && cc[(3*i+2)] < 0)
	    oss_coords << "   " << cc[(3*i+2)];
	  else if(-100 < cc[(3*i+2)] && cc[(3*i+2)] <= -10)
	    oss_coords << "  " << cc[(3*i+2)];
	  else if(-1000 < cc[(3*i+2)] && cc[(3*i+2)] <= -100)
	    oss_coords << " " << cc[(3*i+2)];
	  else if(-10000 < cc[(3*i+2)] && cc[(3*i+2)] <= -1000)
	    oss_coords << cc[(3*i+2)];

	  out << "ATOM  " << oss_index.str() << "  C   " << resname << " " << oss_index.str() << "    " << oss_coords.str() << std::endl;
	}
      out << "END" << std::endl;
      return out;
    }      
  };
}
#endif
