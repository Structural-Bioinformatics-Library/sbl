//! \addExecutableToApplications{sbl-vorlume-pdb-fastest.exe, Compute the volume of a moleculular complex from a PDB file (fastest version), Space_filling_model_surface_volume}

#include <SBL/Models/Default_atom_traits.hpp>

#include "Vorlume_traits_for_PDB.hpp"
#include "Vorlume_manager.hpp"

typedef SBL::Models::Default_atom_with_epick_traits::Default_atoms_builder ESBTL_particles_builder;

typedef CGAL::Simple_cartesian<CGAL::Interval_nt<false> >  K;
typedef CGAL::Algebraic_kernel_for_spheres_2_3<K::FT>      AK;
typedef CGAL::Spherical_kernel_3<K, AK>                    SK;

typedef T_Vorlume_traits_for_PDB<SBL::Models::Default_atom_with_epick_traits, 
				 ESBTL_particles_builder, SK>      Vorlume_traits;
typedef T_Vorlume_manager<Vorlume_traits>                  Vorlume_manager;

int main(int argc, char *argv[])
{
  Vorlume_manager app("sbl-vorlume-pdb-fastest");
  app.parse_command_line(argc, argv);
  app.run_application();

  return 0;
}
