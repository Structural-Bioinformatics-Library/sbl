//! \addExecutableToApplications{sbl-bif-atomic.exe, List all water mediated binary interfaces between chains of an input molecular complex, Space_filling_model_interface_finder}

#include "Intervor_bif_traits.hpp"
#include "Intervor_bif_manager.hpp"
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
typedef T_Intervor_bif_traits<SBL::Models::Default_atom_with_epick_traits, 
			      ESBTL_particles_builder,
			      Get_chain_identifier>            Intervor_bif_traits;
typedef T_Intervor_bif_manager<Intervor_bif_traits>            Intervor_bif_manager;


int main(int argc, char *argv[])
{
  string specific_help = "This application is designed for the atomic level, and each chain is considerated as a partner.";
  Intervor_bif_manager app("sbl-bif-atomic", specific_help);
  app.parse_command_line(argc, argv);
  app.run_application();

  return 0;
}

