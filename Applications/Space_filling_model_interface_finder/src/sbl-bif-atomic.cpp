//! \addExecutableToApplications{sbl-bif-atomic.exe, List all water mediated binary interfaces between chains of an input molecular complex, Space_filling_model_interface_finder}

#include "Space_filling_model_interface_finder_traits.hpp"
#include "Space_filling_model_interface_finder_manager.hpp"
#include <SBL/Models/Default_atom_traits.hpp>

struct Get_chain_identifier
{

public:

  typedef Get_chain_identifier Self;

  //The result type should have a total ordering and concatenable with the operator +
  typedef std::string          result_type;

public:

  template <class ParticleHandle>
  inline result_type operator()(ParticleHandle p)const
  {
    std::ostringstream oss;
    oss << p->chain_identifier();
    return oss.str();
  }

  template <class ParticleHandle>
  inline bool is_null_identifier(ParticleHandle p)const
  {
    return false;
  }

};//end struct Get_chain_identifier

typedef SBL::Models::Default_atom_with_epick_traits::Default_atoms_builder  ESBTL_particles_builder;
typedef T_Space_filling_model_interface_finder_traits<SBL::Models::Default_atom_with_epick_traits, 
						      ESBTL_particles_builder,
						      Get_chain_identifier>            Space_filling_model_interface_finder_traits;
typedef T_Space_filling_model_interface_finder_manager
<Space_filling_model_interface_finder_traits>                                          Space_filling_model_interface_finder_manager;


int main(int argc, char *argv[])
{
  std::string specific_help = "This application is designed for the atomic level, and each chain is considerated as a partner.";
  Space_filling_model_interface_finder_manager app("sbl-bif-atomic", specific_help);
  app.parse_command_line(argc, argv);
  app.run_application();

  return 0;
}

