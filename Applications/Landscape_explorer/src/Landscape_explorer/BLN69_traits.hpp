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

#include <SBL/Models/Conformation_traits_with_implicit_height.hpp>
#include <SBL/CSB/Molecular_covalent_structure.hpp>

#include <SBL/CSB/Particle_info_string.hpp>

#include <SBL/CSB/Molecular_potential_energy_linear_structure.hpp>
#include <SBL/CSB/Molecular_potential_energy_gradient.hpp>

#include <SBL/CSB/Molecular_potential_energy_structure_parameters_traits_default.hpp>
#include <SBL/CSB/Molecular_potential_energy_structure_parameters_traits_optimal.hpp>

#include "Conformation_to_PDB.hpp"

class BLN69_traits
{
public:
  
  typedef SBL::Models::T_Geometric_particle_traits<>                       Particle_traits_base;
  typedef Particle_traits_base::Geometric_kernel                           K;
  
  typedef SBL::CSB::T_Molecular_covalent_structure<std::string>            Covalent_structure_base;
  
  typedef SBL::Models::T_Unit_system_traits_none_AKMA<K::FT>               UST_base;
  typedef SBL::Models::T_Unit_system_traits_for_potential_energy<UST_base> Unit_system_traits;

  typedef SBL::IO::T_Potential_energy_parameters
  <Covalent_structure_base, Unit_system_traits>                                 Potential_energy_parameters_loader;

  class Covalent_structure_builder
  {
  public:
    inline void operator()(Covalent_structure_base& S)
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
  
  //typedef SBL::CSB::T_Molecular_potential_energy_structure_parameters_traits_default
  typedef SBL::CSB::T_Molecular_potential_energy_structure_parameters_traits_optimal
  <Covalent_structure_base, Potential_energy_parameters_loader>                          Structure_parameters_traits;

  typedef Structure_parameters_traits::Covalent_structure          Covalent_structure;
  typedef Structure_parameters_traits::Potential_energy_parameters Potential_energy_parameters;
  typedef Structure_parameters_traits::Build_structure_parameters  Build_structure_parameters;
  
  typedef std::vector<K::FT>                                    Conformation_base;
  typedef SBL::Models::T_Conformation_with_covalent_structure
  <Conformation_base, Covalent_structure>                       Conformation; 
  typedef SBL::Models::T_Conformation_traits<Conformation>      Conformation_traits;
  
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
    boost::mt19937                    rng;
    boost::uniform_real<>             distribution;
    boost::variate_generator
    <boost::mt19937,
     boost::uniform_real<> >          dice;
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
      
      ELSampleType C;
      SBL::Models::T_Conformation_traits<ELSampleType>::build(coords.size(), coords.begin(), coords.end(), C);
      return C;
    }
        
  };//end class T_BLN69_random_generator


  //Visitors
  typedef SBL::CSB::T_Bonded_particles_visitor<Covalent_structure>   Bonds_visitor;
  typedef SBL::CSB::T_Bond_angles_visitor<Covalent_structure>        Bond_angles_visitor;
  typedef SBL::CSB::T_Dihedral_angles_visitor<Covalent_structure>    Proper_angles_visitor;
  typedef SBL::CSB::T_Unbonded_particles_visitor<Covalent_structure> Non_bonded_visitor;

  typedef SBL::CSB::T_Molecular_potential_energy_linear_structure_bonded_contribution
  <Conformation, Covalent_structure, Potential_energy_parameters>                          Bonded_contribution;
  typedef SBL::CSB::T_Molecular_potential_energy_Lennard_Jones_term
  <Conformation, Covalent_structure, Potential_energy_parameters>                          Lennard_Jones_term;
  typedef SBL::CSB::T_Molecular_potential_energy_contribution
  <Non_bonded_visitor, Lennard_Jones_term>                                                 Non_bonded_contribution;

  class Energy_evaluator
  {

  public:

    typedef Energy_evaluator Self;
    typedef K::FT            FT;
        
    Bonded_contribution        bonded;
    Non_bonded_contribution    non_bonded;
    static Covalent_structure* s_S;

    inline FT operator()(const Conformation& C)const
    {
      return bonded(C, *s_S) + non_bonded(C, *s_S);
    }

    template <class ConformationWithCovalentStructure>
    inline FT operator()(const ConformationWithCovalentStructure& C)const
    {
      Conformation s;
      Conformation_traits::build(SBL::Models::T_Conformation_traits<ConformationWithCovalentStructure>::dimension(C),
    				 SBL::Models::T_Conformation_traits<ConformationWithCovalentStructure>::begin(C), 
    				 SBL::Models::T_Conformation_traits<ConformationWithCovalentStructure>::end(C),
    				 s);
      Conformation_traits::set_covalent_structure(s, *s_S);
      return Energy_evaluator::operator()(s);
    }
      
    //For the minimizer, the input is a const array of double. We make a
    //sample and compute the energy from the sample.
    inline FT operator()(double* const C)const
    {
      Conformation s;
      Conformation_traits::build(Self::s_S->get_number_of_embedded_particles()*3, C, C+(Self::s_S->get_number_of_embedded_particles()*3), s);
      Conformation_traits::set_covalent_structure(s, *s_S);
      return Energy_evaluator::operator()(s);
    }
    
  };//end class Energy_evaluator


  //Gradient Terms
  typedef SBL::CSB::T_Molecular_potential_energy_bond_length_gradient_harmonic
  <Conformation, Covalent_structure, Potential_energy_parameters>              Bond_length_gradient_term;
  typedef SBL::CSB::T_Molecular_potential_energy_bond_angle_gradient_harmonic
  <Conformation, Covalent_structure, Potential_energy_parameters>              Bond_angle_gradient_term;
  typedef SBL::CSB::T_Molecular_potential_energy_torsion_angle_gradient_in_linear_structure
  <Conformation, Covalent_structure, Potential_energy_parameters>              Torsion_angle_gradient_term;
  typedef SBL::CSB::T_Molecular_potential_energy_Lennard_Jones_gradient
  <Conformation, Covalent_structure, Potential_energy_parameters>              Lennard_Jones_gradient_term;


  //Gradient Contributions
  typedef SBL::CSB::T_Molecular_potential_energy_gradient_contribution
  <Bonds_visitor, Bond_length_gradient_term>                                   Bond_length_gradient_contribution;
  typedef SBL::CSB::T_Molecular_potential_energy_gradient_contribution
  <Bond_angles_visitor, Bond_angle_gradient_term>                              Bond_angle_gradient_contribution;
  typedef SBL::CSB::T_Molecular_potential_energy_gradient_contribution
  <Proper_angles_visitor, Torsion_angle_gradient_term>                         Torsion_angle_gradient_contribution;
  typedef SBL::CSB::T_Molecular_potential_energy_gradient_contribution
  <Non_bonded_visitor, Lennard_Jones_gradient_term>                            Lennard_Jones_gradient_contribution;


  //Gradient Function
  typedef SBL::CSB::T_Molecular_potential_energy_gradient
  <Bond_length_gradient_contribution,
   Bond_angle_gradient_contribution,
   Torsion_angle_gradient_contribution,
   Lennard_Jones_gradient_contribution>                                        Molecular_potential_energy_gradient;

  
  class Gradient_evaluator
  {
  public:

    typedef Gradient_evaluator Self;
        
    Molecular_potential_energy_gradient gradient;
    static Covalent_structure*          s_S;

    inline void operator()(const Conformation& C, Conformation& G)const
    {
      std::vector<K::FT> coords;
      gradient(C, *s_S, coords);
      Conformation_traits::build(coords.size(), coords.begin(), coords.end(), G);
    }
    
    template <class ConformationWithCovalentStructure>
    inline void operator()(const ConformationWithCovalentStructure& C, ConformationWithCovalentStructure& G)const
    {
      Conformation s;
      Conformation_traits::build(SBL::Models::T_Conformation_traits<ConformationWithCovalentStructure>::dimension(C),
				 SBL::Models::T_Conformation_traits<ConformationWithCovalentStructure>::begin(C), 
				 SBL::Models::T_Conformation_traits<ConformationWithCovalentStructure>::end(C),
				 s);
      std::vector<K::FT> coords;
      gradient(s, *s_S, coords);
      SBL::Models::T_Conformation_traits<ConformationWithCovalentStructure>::build(coords.size(), coords.begin(), coords.end(), G);
    }
      
    template <class ConformationWithCovalentStructure>
    inline void operator()(const ConformationWithCovalentStructure& C, K::FT* G)const
    {
      std::vector<K::FT> coords;
      gradient(C, *s_S, coords);
      for(std::size_t i = 0; i < coords.size(); i++)
	    G[i] = coords[i];
    }
      
    //For the minimizer, the input is a const array of double. We make a
    //sample and compute the energy from the sample.
    inline void operator()(K::FT* const C, K::FT* G)const
    {
      std::vector<K::FT> coords;
      for(unsigned i = 0; i < s_S->get_number_of_embedded_particles()*3; i++)
	coords.push_back(C[i]);
      Conformation s;
      Conformation_traits::build(coords.size(), coords.begin(), coords.end(), s);
      Conformation_traits::set_covalent_structure(s, *s_S);
      Gradient_evaluator::operator()(s, G);
    }
    
  };//end class Gradient_evaluator
  
};//end class BLN69_traits

namespace SBL
{
  template <class Conf, class E>
  class T_Conformation_to_PDB<SBL::Models::T_Conformation_with_implicit_height<Conf, E> >
  {
  public:
    typedef SBL::Models::T_Conformation_with_implicit_height<Conf, E> Conformation;
    typedef SBL::Models::T_Conformation_traits<Conformation>      Conformation_traits;
    static BLN69_traits::Covalent_structure* s_S;
    std::ostream& operator()(const Conformation& C, std::ostream& out)const
    {
      for(std::size_t n = 1; n <= Conformation_traits::dimension(C)/3; n++)
	{
	  if(n < 10)
	    out << "ATOM      ";
	  else if(n < 100)
	    out << "ATOM     ";
	  else if(n < 1000)
	    out << "ATOM    ";
	  else if(n < 10000)
	    out << "ATOM   ";
	  if(s_S->get_particles()[n-1][0] == 'B')
	    out << n << "  B     B X";
	  else if(s_S->get_particles()[n-1][0] == 'L')
	    out << n << "  L     L X";
	  else if(s_S->get_particles()[n-1][0] == 'N')
	    out << n << "  N     N X";
	  if(n < 10)
	    out << "   ";
	  else if(n < 100)
	    out << "  ";
	  else if(n < 1000)
	    out << " ";
	  out << n << "     ";
	  out<< std::fixed << std::setprecision(3);
	  if(Conformation_traits::at(C, (n-1)*3) > 0)
	    out << " ";
	  out << Conformation_traits::at(C, (n-1)*3) << "  ";
	  if(Conformation_traits::at(C, (n-1)*3+1) > 0)
	    out << " ";
	  out << Conformation_traits::at(C, (n-1)*3+1) << "  ";
	  if(Conformation_traits::at(C, (n-1)*3+2) > 0)
	    out << " ";
	  out << Conformation_traits::at(C, (n-1)*3+2) << "  1.00  0.00";
	  out << "           " << s_S->get_particles()[n-1][0];
	  out << std::endl;
	}
      out << "END" << std::endl;
      return out;
    }      
  };
  template <class Conf, class E>
  typename BLN69_traits::Covalent_structure* T_Conformation_to_PDB<SBL::Models::T_Conformation_with_implicit_height<Conf, E> >::s_S = NULL;
}//end namespace SBL

#endif
