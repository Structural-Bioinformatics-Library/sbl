#include <SBL/Models/Conformation_traits_vector.hpp>
#include <SBL/Models/Conformation_traits_with_covalent_structure.hpp>
#include <SBL/Models/Conformation_traits_with_implicit_height.hpp>
#include <SBL/Models/Conformations_file_loader.hpp>
#include <SBL/Models/Unit_system_traits_for_potential_energy.hpp>
#include <SBL/Models/Unit_system_traits_none_AKMA.hpp>

#include <SBL/CSB/Particle_info_for_force_field.hpp>
#include <SBL/CSB/Molecular_covalent_structure.hpp>
#include <SBL/IO/Molecular_covalent_structure_loader_from_PDB.hpp>

#include <SBL/CSB/Molecular_potential_energy.hpp>
#include <SBL/CSB/Molecular_potential_energy_gradient.hpp>
#include <SBL/IO/Potential_energy_parameters.hpp>

#include <CGAL/Cartesian_d.h>
#include <CGAL/Cartesian.h>

#include <boost/random.hpp>
#include <boost/generator_iterator.hpp>

#include <SBL/CSB/Molecular_potential_energy_structure_parameters_traits_default.hpp>
#include <SBL/CSB/Molecular_potential_energy_structure_parameters_traits_optimal.hpp>
#include "Conformation_to_PDB.hpp"


class Amber_traits
{

public:
  
  typedef double                                                   FT;
  typedef CGAL::Cartesian_d<FT>                                    K;

  //Covalent Structure definition
  typedef SBL::CSB::Particle_info_for_force_field                       Particle_info;
  typedef SBL::CSB::T_Molecular_covalent_structure<Particle_info>       Covalent_structure_base;
  typedef SBL::CSB::T_Molecular_covalent_structure_builder_for_proteins
  <Covalent_structure_base>                                             Covalent_structure_builder;
  typedef SBL::IO::T_Molecular_covalent_structure_loader_from_PDB
  <Covalent_structure_base, Covalent_structure_builder>                 Covalent_structure_loader;

  //Potential Energy Parameters definition
  typedef SBL::Models::T_Unit_system_traits_none_AKMA<FT>               UST_base;
  typedef SBL::Models::T_Unit_system_traits_for_potential_energy
  <UST_base>                                                            Unit_system_traits;
  
  typedef SBL::IO::T_Potential_energy_parameters
  <Covalent_structure_base, Unit_system_traits,
   SBL::IO::T_Get_particle_name_default<Covalent_structure_base>, FT>   Potential_energy_parameters_loader;
  
  //typedef SBL::CSB::T_Molecular_potential_energy_structure_parameters_traits_default
  typedef SBL::CSB::T_Molecular_potential_energy_structure_parameters_traits_optimal
  <Covalent_structure_base, Potential_energy_parameters_loader>                          Structure_parameters_traits;

  typedef Structure_parameters_traits::Covalent_structure          Covalent_structure;
  typedef Structure_parameters_traits::Potential_energy_parameters Potential_energy_parameters;
  typedef Structure_parameters_traits::Build_structure_parameters  Build_structure_parameters;
  
  //Conformation definition
  typedef std::vector<K::FT> Conformation_base;
  typedef SBL::Models::T_Conformation_with_covalent_structure<Conformation_base, Covalent_structure> Conformation; 
  typedef SBL::Models::T_Conformation_traits<Conformation> Conformation_traits;
  typedef SBL::Models::T_Conformations_file_loader<Conformation>   Conformations_loader;

  //Visitors
  typedef SBL::CSB::T_Bonded_particles_visitor<Covalent_structure> Bonds_visitor;
  typedef SBL::CSB::T_Bond_angles_visitor<Covalent_structure>      Bond_angles_visitor;
  typedef SBL::CSB::T_Dihedral_angles_visitor<Covalent_structure>  Proper_angles_visitor;
  typedef SBL::CSB::T_Unbonded_particles_with_threshold_visitor
  <Covalent_structure, Conformation>                               Non_bonded_visitor;

  //Energy Terms
  typedef SBL::CSB::T_Molecular_potential_energy_bond_length_term_harmonic
  <Conformation, Covalent_structure, Potential_energy_parameters>  Bond_length_term;
  typedef SBL::CSB::T_Molecular_potential_energy_bond_angle_term_harmonic
  <Conformation, Covalent_structure, Potential_energy_parameters>  Bond_angle_term;
  typedef SBL::CSB::T_Molecular_potential_energy_torsion_angle_term_periodic
  <Conformation, Covalent_structure, Potential_energy_parameters>  Torsion_angle_term;
  typedef SBL::CSB::T_Molecular_potential_energy_Lennard_Jones_term
  <Conformation, Covalent_structure, Potential_energy_parameters>  Lennard_Jones_term;
  typedef SBL::CSB::T_Molecular_potential_energy_electrostatic_term
  <Conformation, Covalent_structure, Potential_energy_parameters>  Electrostatic_term;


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

  //Energy Function
  typedef SBL::CSB::T_Molecular_potential_energy
  <Bond_length_contribution,
   Bond_angle_contribution,
   Torsion_angle_contribution,
   Lennard_Jones_contribution,
   Electrostatic_contribution>                                     Molecular_potential_energy;
  
  class Energy_evaluator
  {
  public:

    typedef Energy_evaluator Self;

    typedef K::FT            FT;
        
    Molecular_potential_energy energy;
    
    //! Covalent structure common to all conformations for which the gradient is computed.
    static Covalent_structure* s_SE;

    inline FT operator()(const Conformation& C)const
    {
      return energy(C, *s_SE);
    }

    template <class ConformationWithCovalentStructure>
    inline FT operator()(const ConformationWithCovalentStructure& C)const
    {
      Conformation s;
      Conformation_traits::build(SBL::Models::T_Conformation_traits<ConformationWithCovalentStructure>::dimension(C),
				 SBL::Models::T_Conformation_traits<ConformationWithCovalentStructure>::begin(C), 
				 SBL::Models::T_Conformation_traits<ConformationWithCovalentStructure>::end(C),
				 s);
      Conformation_traits::set_covalent_structure(s, *s_SE);
      return Energy_evaluator::operator()(s);
    }
      
    //For the minimizer, the input is a const array of double. We make a
    //sample and compute the energy from the sample.
    inline FT operator()(double* const C)const
    {
      std::vector<FT> coords;
      for(unsigned i = 0; i < s_SE->get_number_of_modeled_particles()*3; i++)
	coords.push_back(C[i]);
      Conformation s;
      Conformation_traits::build(coords.size(), coords.begin(), coords.end(), s);
      Conformation_traits::set_covalent_structure(s, *s_SE);
      return Energy_evaluator::operator()(s);
    }
    
  };//end class Energy_evaluator


  //Gradient Terms
  typedef SBL::CSB::T_Molecular_potential_energy_bond_length_gradient_harmonic
  <Conformation, Covalent_structure, Potential_energy_parameters>  Bond_length_gradient_term;
  typedef SBL::CSB::T_Molecular_potential_energy_bond_angle_gradient_harmonic
  <Conformation, Covalent_structure, Potential_energy_parameters>  Bond_angle_gradient_term;
  typedef SBL::CSB::T_Molecular_potential_energy_torsion_angle_gradient_periodic
  <Conformation, Covalent_structure, Potential_energy_parameters>  Torsion_angle_gradient_term;
  typedef SBL::CSB::T_Molecular_potential_energy_Lennard_Jones_gradient
  <Conformation, Covalent_structure, Potential_energy_parameters>  Lennard_Jones_gradient_term;
  typedef SBL::CSB::T_Molecular_potential_energy_electrostatic_gradient
  <Conformation, Covalent_structure, Potential_energy_parameters>  Electrostatic_gradient_term;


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


  //Gradient Function
  typedef SBL::CSB::T_Molecular_potential_energy_gradient
  <Bond_length_gradient_contribution,
   Bond_angle_gradient_contribution,
   Torsion_angle_gradient_contribution,
   Lennard_Jones_gradient_contribution,
   Electrostatic_gradient_contribution>                            Molecular_potential_energy_gradient;

  
  class Gradient_evaluator
  {
  public:

    typedef Gradient_evaluator Self;
        
    Molecular_potential_energy_gradient gradient;
    //! Covalent structure common to all conformations for which energy is computed.
    static Covalent_structure*          s_SG;

    inline void operator()(const Conformation& C, Conformation& G)const
    {
      std::vector<K::FT> coords;
      gradient(C, *s_SG, coords);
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
      gradient(s, *s_SG, coords);
      SBL::Models::T_Conformation_traits<ConformationWithCovalentStructure>::build(coords.size(), coords.begin(), coords.end(), G);
    }

    template <class ConformationWithCovalentStructure>
    inline void operator()(const ConformationWithCovalentStructure& C, FT* G)const
    {
      std::vector<FT> coords;
      gradient(C, *s_SG, coords);
      for(std::size_t i = 0; i < coords.size(); i++)
	    G[i] = coords[i];
    }
      
    //For the minimizer, the input is a const array of double. We make a
    //sample and compute the energy from the sample.
    inline void operator()(FT* const C, FT* G)const
    {
      std::vector<FT> coords;
      for(unsigned i = 0; i < s_SG->get_number_of_modeled_particles()*3; i++)
	coords.push_back(C[i]);
      Conformation s;
      Conformation_traits::build(coords.size(), coords.begin(), coords.end(), s);
      Conformation_traits::set_covalent_structure(s, *s_SG);
      Gradient_evaluator::operator()(s, G);
    }
    
  };//end class Gradient_evaluator
  
  //Generation of a random conformation
  template <class ELSampleType>
  class T_Conformation_random_generator
  {
  public:
    boost::mt19937                    rng;
    boost::uniform_real<>             distribution;
    boost::variate_generator
    <boost::mt19937,
     boost::uniform_real<> >          dice;
    static Covalent_structure*        s_S;
    inline T_Conformation_random_generator(void)
      : rng(std::time(NULL)),
	distribution(boost::uniform_real<>(-CGAL_PI, CGAL_PI)),
	dice(boost::variate_generator<boost::mt19937, boost::uniform_real<> >(this->rng, this->distribution))
    {}
  public:
    inline ELSampleType operator()(void)
    {
      std::vector<K::FT> cc(s_S->get_number_of_modeled_particles()*3, 0);
      std::vector<Covalent_structure::Particle_rep> molecules;
      s_S->get_molecules(std::back_inserter(molecules));
      for(std::size_t i = 0; i < molecules.size(); i++)
	{
	  std::vector<Covalent_structure::Particle_rep> molecule;
	  s_S->get_particles_in_molecule(molecules[i], std::back_inserter(molecule));
	  coordinates_of_molecule(molecule.begin(), molecule.end(), cc);
	}

      ELSampleType s;
      SBL::Models::T_Conformation_traits<ELSampleType>::build(cc.size(), cc.begin(), cc.end(), s);
      return s;
    }

  private:

    template<class InputIterator>
    inline void coordinates_of_molecule(InputIterator begin, InputIterator end, std::vector<K::FT>& cc)
    {
      //We iterate over all the particles of the covalent structure :
      InputIterator first = begin;
      InputIterator second = first;second++;
      InputIterator third = second;third++;
      for(InputIterator it = first; it != end; it++)
	{
	  Covalent_structure::Particle_rep p = *it;
	  int pp = s_S->get_model_position(p);
	  
	  //if the first particle, do nothing
	  if(it == first)
	    {
	      continue;
	    }

	  //Find a second particle that is ensured to be already
	  //modeled. Assert that one is found.
	  Covalent_structure::Incident_bonds_iterator jt = s_S->incident_bonds_begin(p);
	  while(jt != s_S->incident_bonds_end(p) &&
		p < s_S->get_particle_rep(*jt, 1))
	    jt++;
	    
	  assert(jt != s_S->incident_bonds_end(p));
	  if(jt == s_S->incident_bonds_end(p))
	    {
	      continue;
	    }
	  
	  Covalent_structure::Particle_rep q = s_S->get_particle_rep(*jt, 1);
	  int pq = s_S->get_model_position(q);
	  Covalent_structure::Bond_rep  bpq = s_S->get_bond_rep(p, q).second;
	  FT d = Potential_energy_parameters::get_equilibrium_bond_length(*s_S, *jt);
	  
	  //if the second particle, set the x coordinate to the
	  //equilibrium bond distance
	  if(it == second)
	    {
	      cc[3*pp+2] = d;
	      continue;
	    }

	  //Find a third particle that is ensured to be already
	  //modeled. Assert that one is found.
	  jt = s_S->incident_bonds_begin(q);
	  while(jt != s_S->incident_bonds_end(q) &&
		p <= s_S->get_particle_rep(*jt,1))
	    jt++;
	    
	  assert(jt != s_S->incident_bonds_end(q));
	  if(jt == s_S->incident_bonds_end(q))
	    {
	      continue;
	    }
	  
	  Covalent_structure::Particle_rep r = s_S->get_particle_rep(*jt,1);
	  Covalent_structure::Bond_rep  bqr = s_S->get_bond_rep(q, r).second;
	  Covalent_structure::Bond_angle_rep a_rep;
	  if(s_S->get_bond_angle_rep(bpq, bqr).first)
	    a_rep = s_S->get_bond_angle_rep(bpq, bqr).second;
	  else
	    continue;
	  int pr = s_S->get_model_position(r);
	  FT theta = Potential_energy_parameters::get_equilibrium_bond_angle(*s_S, a_rep);
	  
	  //if the third particle, computes x and y coordinates as a
 //function of equilibrium bond distance and angle
	  if(it == third)
	    {
	      cc[3*pp+1] = std::sin(theta)*d;
	      cc[3*pp+2] = cc[3*pq+2] - std::cos(theta)*d;
	      continue;
	    }


	  //Find a fourth particle that is ensured to be already
	  //modeled. Assert that one is found.
	  jt = s_S->incident_bonds_begin(r);
	  while(jt != s_S->incident_bonds_end(r) &&
		(p <= s_S->get_particle_rep(*jt,1)  ||
		 q == s_S->get_particle_rep(*jt,1)))
	    jt++;
	    
	  assert(jt != s_S->incident_bonds_end(r));
	  if(jt == s_S->incident_bonds_end(r))
	    {
	      continue;
	    }
	  
	  Covalent_structure::Particle_rep s = s_S->get_particle_rep(*jt,1);
	  int ps = s_S->get_model_position(s);
	  
	  //Otherwise, computes x, y and z as a function of
	  //equilibrium bond distance and angle, and random torsion
	  //angle
	  FT psi = dice();
	  FT dqr = Potential_energy_parameters::get_equilibrium_bond_length(*s_S,  bqr);
	  FT drs = Potential_energy_parameters::get_equilibrium_bond_length(*s_S, bpq);
	  K::FT D21 = -d*std::cos(theta);
	  K::FT D22 = d*std::sin(theta)*std::cos(psi);
	  K::FT D23 = d*std::sin(theta)*std::sin(psi);
	  K::FT AB1 = (cc[3*pr  ]-cc[3*ps  ])/drs;
	  K::FT AB2 = (cc[3*pr+1]-cc[3*ps+1])/drs;
	  K::FT AB3 = (cc[3*pr+2]-cc[3*ps+2])/drs;
	  K::FT BC1 = (cc[3*pq  ]-cc[3*pr  ])/dqr;
	  K::FT BC2 = (cc[3*pq+1]-cc[3*pr+1])/dqr;
	  K::FT BC3 = (cc[3*pq+2]-cc[3*pr+2])/dqr;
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
	  

	  cc[3*pp  ] = cc[3*pq  ] + D1;
	  cc[3*pp+1] = cc[3*pq+1] + D2;
	  cc[3*pp+2] = cc[3*pq+2] + D3;
	}
    }
    
  };//end class T_Conformation_random_generator

};

template<class ELSampleType>
Amber_traits::Covalent_structure* Amber_traits::T_Conformation_random_generator<ELSampleType>::s_S = NULL;


namespace SBL
{
  template <class Conf, class E>
  class T_Conformation_to_PDB<SBL::Models::T_Conformation_with_implicit_height<Conf, E> >
  {
  public:
    typedef SBL::Models::T_Conformation_with_implicit_height<Conf, E> Conformation;
    typedef SBL::Models::T_Conformation_traits<Conformation>      Conformation_traits;
    static Amber_traits::Covalent_structure* s_S;
    std::ostream& operator()(const Conformation& C, std::ostream& out)const
    {
      for(std::size_t n = 1; n <= Conformation_traits::dimension(C)/3; n++)
	{
	  int N = s_S->get_particles()[n-1].res_id;
	  if(N < 10)
	    out << "ATOM      ";
	  else if(N < 100)
	    out << "ATOM     ";
	  else if(N < 1000)
	    out << "ATOM    ";
	  else if(N < 10000)
	    out << "ATOM   ";
	  out << N << "  " << s_S->get_particles()[n-1].atom_name[0] << "   ";
	  //Some amino acids are written with a four letter code
	  //(starting with N or C for temrinals), so we put only the
	  //three last caracters
	  out << s_S->get_particles()[n-1].res_name.substr(s_S->get_particles()[n-1].res_name.length()-3, 3);
	  out << " " << s_S->get_particles()[n-1].chain_id << "        ";
	  out<< std::fixed << std::setprecision(3);
	  if(Conformation_traits::at(C, (n-1)*3) > 0)
	    out << " ";
	  if(CGAL::abs(Conformation_traits::at(C, (n-1)*3)) < 10)
	    out << "  ";
	  else if(CGAL::abs(Conformation_traits::at(C, (n-1)*3)) < 100)
	    out << " ";
	  out << Conformation_traits::at(C, (n-1)*3);
	  if(Conformation_traits::at(C, (n-1)*3+1) > 0)
	    out << " ";
	  if(CGAL::abs(Conformation_traits::at(C, (n-1)*3+1)) < 10)
	    out << "  ";
	  else if(CGAL::abs(Conformation_traits::at(C, (n-1)*3+1)) < 100)
	    out << " ";
	  out << Conformation_traits::at(C, (n-1)*3+1);
	  if(Conformation_traits::at(C, (n-1)*3+2) > 0)
	    out << " ";
	  if(CGAL::abs(Conformation_traits::at(C, (n-1)*3+2)) < 10)
	    out << "  ";
	  else if(CGAL::abs(Conformation_traits::at(C, (n-1)*3+2)) < 100)
	    out << " ";
	  out << Conformation_traits::at(C, (n-1)*3+2) << "  1.00  0.00";
	  out << std::endl;
	}
      out << "END" << std::endl;
      return out;
    }      
  };
  template <class Conf, class E>
  typename Amber_traits::Covalent_structure* T_Conformation_to_PDB<SBL::Models::T_Conformation_with_implicit_height<Conf, E> >::s_S = NULL;
}//end namespace SBL
