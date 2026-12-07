#include "Force_field_amber_traits.hpp"
#include "Force_field_charmm_traits.hpp"
#include <boost/program_options.hpp>
#include <vector>

template <class CovalentStructure, class Conformation, class PotentialEnergyParametersLoader>
class T_Force_field_switch_traits
{

public:

  typedef T_Force_field_amber_traits<CovalentStructure, Conformation, PotentialEnergyParametersLoader> Force_field_amber_traits;
  typedef T_Force_field_charmm_traits<CovalentStructure, Conformation, PotentialEnergyParametersLoader> Force_field_charmm_traits;

  class Molecular_potential_energy
  {
  public:

    typedef typename Force_field_amber_traits::Molecular_potential_energy::FT FT;
    
    typename Force_field_amber_traits::Molecular_potential_energy amber;
    typename Force_field_charmm_traits::Molecular_potential_energy charmm;

    inline FT operator()(const std::vector<Conformation>& Cs, const std::vector<CovalentStructure>& Ss)const
    {
      if(PotentialEnergyParametersLoader::s_force_field.compare("amber") == 0)
	return amber(Cs, Ss);
      else if(PotentialEnergyParametersLoader::s_force_field.compare("charmm") == 0)
	return charmm(Cs, Ss);
      else
	{
	  std::cerr << "Force Field type should be amber or charmm (option ff-type) !" << std::endl;
	  exit(EXIT_FAILURE);
	  return 0;
	}
    }
  };
  
  class Molecular_potential_energy_gradient
  {
  public:

    typedef typename Force_field_amber_traits::Molecular_potential_energy::FT FT;
    
    typename Force_field_amber_traits::Molecular_potential_energy_gradient  amber;
    typename Force_field_charmm_traits::Molecular_potential_energy_gradient charmm;

    inline void operator()(const std::vector<Conformation>& Cs, const std::vector<CovalentStructure>& Ss, std::vector<std::vector<FT> >& G)const
    {
      if(PotentialEnergyParametersLoader::s_force_field.compare("amber") == 0)
	amber(Cs, Ss, G);
      else if(PotentialEnergyParametersLoader::s_force_field.compare("charmm") == 0)
	charmm(Cs, Ss, G);
    }

  };
  
};
