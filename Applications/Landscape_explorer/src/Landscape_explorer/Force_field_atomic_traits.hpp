#ifndef _FORCE_FIELD_ATOMIC_TRAITS_HPP_
#define _FORCE_FIELD_ATOMIC_TRAITS_HPP_

#include <CGAL/Cartesian_d.h>
#include <CGAL/Cartesian.h>

#include <SBL/CSB/Conformation_traits_vector.hpp>
#include <SBL/CSB/Conformation_traits_with_covalent_structure.hpp>
#include <SBL/CSB/Conformation_traits_with_implicit_height.hpp>
#include <SBL/IO/Conformation_loader.h>

#include <SBL/Models/Atom_with_hierarchical_info_traits.hpp>

#include <SBL/Models/Unit_system_traits_for_potential_energy.hpp>
#include <SBL/Models/Unit_system_traits_none_AKMA.hpp>

#include <SBL/IO/Potential_energy_parameters.hpp>

#include <boost/random.hpp>
#include <boost/generator_iterator.hpp>

/*
#include <SBL/CSB/Molecular_covalent_structure.hpp>
#include <SBL/CSB/Molecular_covalent_structure_builder_for_proteins.hpp>
#include <SBL/IO/Molecular_covalent_structure_loader.hpp>
#include <SBL/CSB/Particle_info_for_proteins.hpp>
*/
#include <SBL/CSB/Molecular_covalent_structure_instantiations.hpp>

#include <SBL/CSB/Molecular_potential_energy_structure_parameters_traits_default.hpp>
#include <SBL/CSB/Molecular_potential_energy_structure_parameters_traits_optimal.hpp>

#include "Conformation_to_PDB.hpp"

template < template <typename CS, typename C, typename PEP, typename PEPL> class TForceFieldFunctionTraits>
class T_Force_field_atomic_traits
{

public:
  
  typedef double                                                        FT;
  typedef CGAL::Cartesian_d<FT>                                         K;

  //Covalent Structure definition
/*
  typedef SBL::Models::T_Atom_with_hierarchical_info_traits<>           Particle_traits;
  typedef SBL::CSB::T_Particle_info_for_proteins<Particle_traits>       Particle_info;
  typedef SBL::CSB::T_Molecular_covalent_structure<Particle_info>       Covalent_structure_base;
  typedef SBL::CSB::T_Molecular_covalent_structure_builder_for_proteins<Covalent_structure_base>     Covalent_structure_builder;
  typedef SBL::IO::T_Molecular_covalent_structure_loader<Covalent_structure_builder>                 Covalent_structure_loader;
*/
  typedef SBL::CSB::MCS_HIT                      Covalent_structure_base;
  typedef SBL::CSB::MCS_builder_proteins_HIT     Covalent_structure_builder;
  typedef SBL::CSB::MCS_loader_biomols_HIT       Covalent_structure_loader;

  //Potential Energy Parameters definition
  typedef SBL::Models::T_Unit_system_traits_none_AKMA<FT>             UST_base;
  typedef SBL::Models::T_Unit_system_traits_for_potential_energy
  <UST_base>                                                          Unit_system_traits;
  
  typedef SBL::IO::T_Potential_energy_parameters
  <Covalent_structure_base, Unit_system_traits, FT> Potential_energy_parameters_loader_base;

  class Potential_energy_parameters_loader : public Potential_energy_parameters_loader_base
  {
  public:
    typedef Potential_energy_parameters_loader_base Base;
    typedef Potential_energy_parameters_loader      Self;
    
    static std::string s_force_field;

    boost::program_options::options_description add_options(void) override
    {
      boost::program_options::options_description options("Force Fields Parameters loader");
      options.add_options()
	("ff-type",
	 boost::program_options::value<std::string>(&Self::s_force_field)->default_value("amber"), 
	 "Force Field type (amber by default, or charmm).")
	("ff-parameters-filename",
	 boost::program_options::value<std::string>(&Base::s_file_name), 
	 "Force Field parameters file name.");
      return options;
    }
    
    bool check_options(std::string& message) const override
    {
      bool b = Base::check_options(message);
      if(b)
	{
	  if(s_force_field.compare("amber") != 0 && s_force_field.compare("charmm") != 0)
	    {
	      message = "Force field type should be amber or charmm.";
	      return false;
	    }	    
	}

      return b;
    }
    
    bool load(unsigned verbose, std::ostream& out) override
    {
      if(s_force_field.compare("amber") == 0)
	{
	  Base::set_is_nanometer(true);
	  Base::set_is_kilojoule(true);
	  Base::set_is_coulomb(true);
	  Base::set_is_degree(false);
	  Base::set_ignore_1_3_interactions(true);
	}
      else if (s_force_field.compare("charmm") == 0)
	{
	  Base::set_is_nanometer(false);
	  Base::set_is_kilojoule(false);
	  Base::set_is_coulomb(true);
	  Base::set_is_degree(true);
	  Base::set_ignore_1_3_interactions(false);
	}

      return Base::load(verbose, out);
    }
  };
  
  //typedef SBL::CSB::T_Molecular_potential_energy_structure_parameters_traits_default
  typedef SBL::CSB::T_Molecular_potential_energy_structure_parameters_traits_optimal
  <Covalent_structure_base, Potential_energy_parameters_loader>         Structure_parameters_traits;

  typedef typename Structure_parameters_traits::Covalent_structure               Covalent_structure;
  typedef typename Structure_parameters_traits::Potential_energy_parameters      Potential_energy_parameters;
  typedef typename Structure_parameters_traits::Build_structure_parameters       Build_structure_parameters;
  
  //Conformation definition
  typedef std::vector<K::FT> Conformation_base;
  typedef SBL::CSB::T_Conformation_with_covalent_structure
  <Conformation_base, Covalent_structure>                               Conformation; 
  typedef SBL::CSB::T_Conformation_traits<Conformation>              Conformation_traits;
  typedef SBL::IO::T_Conformation_loader<Conformation>        Conformations_loader;
  
  typedef TForceFieldFunctionTraits
  <Covalent_structure, Conformation, Potential_energy_parameters, Potential_energy_parameters_loader>       Force_field_function_traits;

  typedef typename Force_field_function_traits::
  Molecular_potential_energy                                            Molecular_potential_energy;

  typedef typename Force_field_function_traits::
  Molecular_potential_energy_gradient                                   Molecular_potential_energy_gradient;
  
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
      Conformation_traits::build(SBL::CSB::T_Conformation_traits<ConformationWithCovalentStructure>::dimension(C),
				 SBL::CSB::T_Conformation_traits<ConformationWithCovalentStructure>::begin(C), 
				 SBL::CSB::T_Conformation_traits<ConformationWithCovalentStructure>::end(C),
				 s);
      Conformation_traits::set_covalent_structure(s, *s_SE);
      return Energy_evaluator::operator()(s);
    }
      
    //For the minimizer, the input is a const array of double. We make a
    //sample and compute the energy from the sample.
    inline FT operator()(double* const C)const
    {
      std::vector<FT> coords;
      for(unsigned i = 0; i < s_SE->get_number_of_embedded_particles()*3; i++)
	coords.push_back(C[i]);
      Conformation s;
      Conformation_traits::build(coords.size(), coords.begin(), coords.end(), s);
      Conformation_traits::set_covalent_structure(s, *s_SE);
      return Energy_evaluator::operator()(s);
    }
    
  };//end class Energy_evaluator
  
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
      Conformation_traits::build(SBL::CSB::T_Conformation_traits<ConformationWithCovalentStructure>::dimension(C),
				 SBL::CSB::T_Conformation_traits<ConformationWithCovalentStructure>::begin(C), 
				 SBL::CSB::T_Conformation_traits<ConformationWithCovalentStructure>::end(C),
				 s);
      std::vector<K::FT> coords;
      gradient(s, *s_SG, coords);
      SBL::CSB::T_Conformation_traits<ConformationWithCovalentStructure>::build(coords.size(), coords.begin(), coords.end(), G);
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
      for(unsigned i = 0; i < s_SG->get_number_of_embedded_particles()*3; i++)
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
      std::vector<typename K::FT> cc(s_S->get_number_of_embedded_particles()*3, 0);
      std::vector<typename Covalent_structure::Particle_rep> molecules;
      s_S->get_molecules(std::back_inserter(molecules));
      for(std::size_t i = 0; i < molecules.size(); i++)
	{
	  std::vector<typename Covalent_structure::Particle_rep> molecule;
	  s_S->get_particles_in_molecule(molecules[i], std::back_inserter(molecule));
	  coordinates_of_molecule(molecule.begin(), molecule.end(), cc);
	}

      ELSampleType s;
      SBL::CSB::T_Conformation_traits<ELSampleType>::build(cc.size(), cc.begin(), cc.end(), s);
      return s;
    }

  private:
    
    template<class InputIterator>
    inline void coordinates_of_molecule(InputIterator begin, InputIterator end, std::vector<K::FT>& cc)
    {
      //We iterate over all the particles of the covalent structure :
      std::vector<typename Covalent_structure::Particle_rep> unvisited(begin, end);
      std::set<typename Covalent_structure::Particle_rep> visited;
      bool first = true;
      while(!unvisited.empty()){
	int nb_unvisited = unvisited.size();
	std::vector<typename Covalent_structure::Particle_rep> particles(unvisited.begin(), unvisited.end());
	unvisited.clear();
	
	for(std::size_t i = 0; i < particles.size(); i++)
	  {
	    typename Covalent_structure::Particle_rep p = particles[i];
	    int pp = s_S->get_particle_linearPosition(p);
	    
	    //if the first iteration, takes only N, C and CA to go through the backbone as a linear path
	    if(first && !(s_S->get_particle_info(p).atom_name.compare("N") == 0 ||
			  s_S->get_particle_info(p).atom_name.compare("C") == 0 ||
			  s_S->get_particle_info(p).atom_name.compare("CA") == 0 ||
			  s_S->get_particle_info(p).atom_name.compare("CH3") == 0))
	      {
		unvisited.push_back(p);
		continue;
	      }
	  
	    //if the first particle, do nothing
	    if(visited.size() == 0)
	      {
		visited.insert(p);
		continue;
	      }

	    //Find a second particle that is ensured to be already
	    //embedded. Assert that one is found.
	    typename Covalent_structure::Incident_bonds_iterator jt = s_S->incident_bonds_begin(p);
	    while(jt != s_S->incident_bonds_end(p) &&
		  (visited.find(s_S->get_particle_rep(*jt, 1)) == visited.end()))
	      {
		jt++;
	      }
	    
	    if(jt == s_S->incident_bonds_end(p))
	      {
		unvisited.push_back(p);
		continue;
	      }
	  
	    typename Covalent_structure::Particle_rep q = s_S->get_particle_rep(*jt, 1);
	    int pq = s_S->get_particle_linearPosition(q);
	    typename Covalent_structure::Bond_rep  bpq = s_S->get_bond_rep(p, q).second;
	    FT d = Potential_energy_parameters::get_equilibrium_bond_length(*s_S, *jt);
	  
	    //if the second particle, set the x coordinate to the
	    //equilibrium bond distance
	    if(visited.size() == 1)
	      {
		visited.insert(p);
		cc[3*pp+2] = d;
		continue;
	      }

	    //Find a third particle that is ensured to be already
	    //embedded. Assert that one is found.
	    jt = s_S->incident_bonds_begin(q);
	    while(jt != s_S->incident_bonds_end(q) &&
		  (visited.find(s_S->get_particle_rep(*jt, 1)) == visited.end() ||
		   s_S->get_particle_rep(*jt,1) == p))
	      jt++;
	    
	    if(jt == s_S->incident_bonds_end(q))
	      {
		unvisited.push_back(p);
		continue;
	      }
	  
	    typename Covalent_structure::Particle_rep r = s_S->get_particle_rep(*jt,1);
	    typename Covalent_structure::Bond_rep  bqr = s_S->get_bond_rep(q, r).second;
	    typename Covalent_structure::Bond_angle_rep a_rep;
	    if(s_S->get_bond_angle_rep(bpq, bqr).first)
	      a_rep = s_S->get_bond_angle_rep(bpq, bqr).second;
	    else
	      {
		unvisited.push_back(p);
		continue;
	      }
	    int pr = s_S->get_particle_linearPosition(r);
	    FT theta = Potential_energy_parameters::get_equilibrium_bond_angle(*s_S, a_rep);
	  
	    //if the third particle, computes x and y coordinates as a
	    //function of equilibrium bond distance and angle
	    if(visited.size() == 2)
	      {
		visited.insert(p);
		cc[3*pp+1] = std::sin(theta)*d;
		cc[3*pp+2] = cc[3*pq+2] - std::cos(theta)*d;
		continue;
	      }


	    //Find a fourth particle that is ensured to be already
	    //embedded. Assert that one is found.
	    jt = s_S->incident_bonds_begin(r);
	    while(jt != s_S->incident_bonds_end(r) &&
		  (visited.find(s_S->get_particle_rep(*jt, 1)) == visited.end() ||
		   q == s_S->get_particle_rep(*jt,1)))
	      {
		jt++;
	      }
	    
	    if(jt == s_S->incident_bonds_end(r))
	      {
		unvisited.push_back(p);
		continue;
	      }
	  
	    typename Covalent_structure::Particle_rep s = s_S->get_particle_rep(*jt,1);
	    int ps = s_S->get_particle_linearPosition(s);
	    typename Covalent_structure::Bond_rep  brs = s_S->get_bond_rep(r, s).second;
	  
	    //Otherwise, computes x, y and z as a function of
	    //equilibrium bond distance and angle, and random torsion
	    //angle
	    FT psi = dice();
	    FT dqr = Potential_energy_parameters::get_equilibrium_bond_length(*s_S,  bqr);
	    FT drs = Potential_energy_parameters::get_equilibrium_bond_length(*s_S, brs);
	    FT D21 = -d*std::cos(theta);
	    FT D22 = d*std::sin(theta)*std::cos(psi);
	    FT D23 = d*std::sin(theta)*std::sin(psi);
	    FT AB1 = (cc[3*pr  ]-cc[3*ps  ])/drs;
	    FT AB2 = (cc[3*pr+1]-cc[3*ps+1])/drs;
	    FT AB3 = (cc[3*pr+2]-cc[3*ps+2])/drs;
	    FT BC1 = (cc[3*pq  ]-cc[3*pr  ])/dqr;
	    FT BC2 = (cc[3*pq+1]-cc[3*pr+1])/dqr;
	    FT BC3 = (cc[3*pq+2]-cc[3*pr+2])/dqr;
	    FT N1 = AB2*BC3 - BC2*AB3;
	    FT N2 = BC1*AB3 - AB1*BC3;
	    FT N3 = AB1*BC2 - BC1*AB2;
	    FT DN = std::sqrt(N1*N1 + N2*N2 + N3*N3);
	    N1 /= DN; N2 /= DN; N3 /= DN;
	    FT Y1 = N2*BC3 - BC2*N3;
	    FT Y2 = BC1*N3 - N1*BC3;
	    FT Y3 = N1*BC2 - BC1*N2;
	    FT M11 = BC1;
	    FT M21 = BC2;
	    FT M31 = BC3;
	    FT M12 = Y1;
	    FT M22 = Y2;
	    FT M32 = Y3;
	    FT M13 = N1;
	    FT M23 = N2;
	    FT M33 = N3;
	    FT D1 = M11*D21 + M12*D22 + M13*D23;
	    FT D2 = M21*D21 + M22*D22 + M23*D23;
	    FT D3 = M31*D21 + M32*D22 + M33*D23;
	  
	    cc[3*pp  ] = cc[3*pq  ] + D1;
	    cc[3*pp+1] = cc[3*pq+1] + D2;
	    cc[3*pp+2] = cc[3*pq+2] + D3;

	    visited.insert(p);
	  }

	first = false;
	if(nb_unvisited == unvisited.size()){
	  std::cerr << std::endl << "Error in random generator : unable to build " << nb_unvisited << " atoms " << std::endl;
	  exit(EXIT_FAILURE);
	}
      }

    }
    
  };//end class T_Conformation_random_generator

};

template < template <typename CS, typename C, typename PEP, typename PEPL> class TForceFieldFunctionTraits>
template<class ELSampleType>
typename T_Force_field_atomic_traits<TForceFieldFunctionTraits>::Covalent_structure*
T_Force_field_atomic_traits<TForceFieldFunctionTraits>::T_Conformation_random_generator<ELSampleType>::s_S = NULL;
template < template <typename CS, typename C, typename PEP, typename PEPL> class TForceFieldFunctionTraits>
typename T_Force_field_atomic_traits<TForceFieldFunctionTraits>::Covalent_structure*
T_Force_field_atomic_traits<TForceFieldFunctionTraits>::Energy_evaluator::s_SE = NULL;
template < template <typename CS, typename C, typename PEP, typename PEPL> class TForceFieldFunctionTraits>
typename T_Force_field_atomic_traits<TForceFieldFunctionTraits>::Covalent_structure*
T_Force_field_atomic_traits<TForceFieldFunctionTraits>::Gradient_evaluator::s_SG = NULL;
template < template <typename CS, typename C, typename PEP, typename PEPL> class TForceFieldFunctionTraits>
std::string
T_Force_field_atomic_traits<TForceFieldFunctionTraits>::Potential_energy_parameters_loader::s_force_field = "amber";

namespace SBL
{
  template <class CS, class Conf, class E>
  class T_Conformation_to_PDB<SBL::CSB::T_Conformation_with_implicit_height<SBL::CSB::T_Conformation_with_covalent_structure<Conf, CS>, E> >
  {
  public:
    typedef SBL::CSB::T_Conformation_with_implicit_height<SBL::CSB::T_Conformation_with_covalent_structure<Conf, CS>, E> Conformation;
    typedef SBL::CSB::T_Conformation_traits<Conformation>      Conformation_traits;
    static CS* s_S;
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
	  out << n << "  " << s_S->get_particles()[n-1].atom_name[0]<< "   ";
	  //Some amino acids are written with a four letter code
	  //(starting with N or C for temrinals), so we put only the
	  //three last caracters
	  out << s_S->get_particles()[n-1].res_name.substr(s_S->get_particles()[n-1].res_name.length()-3, 3);
	  out << " " << s_S->get_particles()[n-1].chain_id;
	  int N = s_S->get_particles()[n-1].res_id;
	  if(N < 10)
	    out << "   ";
	  else if(N < 100)
	    out << "  ";
	  else if(N < 1000)
	    out << " ";
	  out << N << "   ";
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
	  out << "           " << s_S->get_particles()[n-1].atom_name[0];
	  out << std::endl;
	}
      out << "END" << std::endl;
      return out;
    }
  };
  template <class CS, class Conf, class E>
  CS* T_Conformation_to_PDB<SBL::CSB::T_Conformation_with_implicit_height<SBL::CSB::T_Conformation_with_covalent_structure<Conf, CS>, E> >::s_S = NULL;
}//end namespace SBL

#endif
