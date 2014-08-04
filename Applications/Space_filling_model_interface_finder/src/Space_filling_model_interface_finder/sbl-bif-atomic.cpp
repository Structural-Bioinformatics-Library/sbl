//! \addExecutableToApplications{sbl-bif-atomic.exe, List all water mediated binary interfaces between chains of an input molecular complex, Space_filling_model_interface_finder}

#include "Space_filling_model_interface_finder_traits.hpp"
#include "Space_filling_model_interface_finder_workflow.hpp"
#include <SBL/Models/Default_atom_traits.hpp>

struct Get_chain_identifier
{

public:

  typedef Get_chain_identifier Self;

  typedef SBL::Models::No_label_traits Partner_labels_traits;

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
						      Get_chain_identifier>            Traits;
typedef T_Space_filling_model_interface_finder_workflow<Traits>                        Workflow;


int main(int argc, char *argv[])
{
  std::string specific_help = "This application is designed for the atomic level, and each chain is considerated as a partner.";
  Workflow workflow("sbl-bif-atomic", specific_help);
  workflow.init();
  workflow.parse_command_line(argc, argv);
  workflow.start();

  return 0;
}

