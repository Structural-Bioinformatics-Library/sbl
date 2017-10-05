#include "Force_field_amber_traits.hpp"
#include "Force_field_charmm_traits.hpp"
#include <boost/program_options.hpp>

template <class CovalentStructure, class Conformation, class PotentialEnergyParameters>
class T_Force_field_switch_traits
{

public:

  typedef T_Force_field_amber_traits<CovalentStructure, Conformation, PotentialEnergyParameters> Force_field_amber_traits;
  typedef T_Force_field_charmm_traits<CovalentStructure, Conformation, PotentialEnergyParameters> Force_field_charmm_traits;

  static std::string s_force_field;

  static void add_options(boost::program_options::options_description& options)
  {
    options.add_options()
      ("ff-type",
       boost::program_options::value<std::string>(&s_force_field)->default_value("amber"), 
       "Force Field Type (charmm or amber).");
  }

  class Molecular_potential_energy
  {
  public:

    typedef typename Force_field_amber_traits::Molecular_potential_energy::FT FT;
    
    typename Force_field_amber_traits::Molecular_potential_energy amber;
    typename Force_field_charmm_traits::Molecular_potential_energy charmm;

    inline FT operator()(const Conformation& C, const CovalentStructure& CS)const
    {
      if(s_force_field.compare("amber") == 0)
	return amber(C, CS);
      else if(s_force_field.compare("charmm") == 0)
	return charmm(C, CS);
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

    inline void operator()(const Conformation& C, const CovalentStructure& CS, std::vector<FT>& G)const
    {
      if(s_force_field.compare("amber") == 0)
	return amber(C, CS, G);
      else if(s_force_field.compare("charmm") == 0)
	return charmm(C, CS, G);
    }

  };
  
};
