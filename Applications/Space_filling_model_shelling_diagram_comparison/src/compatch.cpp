#include "ABS-models/Default_atom_traits.hpp"

#include "Compatch_traits.hpp"
#include "Compatch_manager.hpp"

typedef Default_atom_with_epick_traits                 Particle_traits;


typedef T_Compatch_traits<Particle_traits>     Compatch_traits;

typedef T_Compatch_manager<Compatch_traits>            Compatch_manager;

int main(int argc, char *argv[])
{
  Compatch_manager app("compatch");
  app.parse_command_line(argc, argv);
  app.run_application();

  return 0;
}
