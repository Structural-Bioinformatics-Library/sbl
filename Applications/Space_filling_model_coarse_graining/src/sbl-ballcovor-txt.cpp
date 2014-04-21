//! \addExecutableToApplications{sbl-ballcovor-txt.exe, Coarse grain model of a list of input spheres in a plain txt file, Space_filling_model_coarse_graining}

#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <SBL/Models/Spheres_3_file_loader.hpp>

#include "Space_filling_model_coarse_graining_traits_for_spheres.hpp"
#include "Space_filling_model_coarse_graining_manager.hpp"

#include <SBL/CADS/Greedy_selection.hpp>
#include <SBL/CADS/Greedy_selection_incremental.hpp>

typedef CGAL::Exact_predicates_inexact_constructions_kernel K;
typedef SBL::Models::T_Spheres_3_file_loader<CGAL::Weighted_point<K::Point_3, K::FT>, K::Point_3>    File_loader_base;

struct File_loader : public File_loader_base
{

  //Accessors

public:

  inline unsigned get_number_of_systems(void)const
  {
    return 1;
  }

  inline const File_loader_base::Sphere_3_vector& get_ith_data(unsigned i)const
  {
    return this->get_data();
  }

  inline File_loader_base::Sphere_3_vector& get_ith_data(unsigned i)
  {
    return this->get_data();
  }

  inline std::string get_ith_name(unsigned i)const
  {
    return "Spheres";
  }

  inline bool build(void)
  {
    return File_loader_base::build();
  }

};

typedef T_Space_filling_model_coarse_graining_traits_for_spheres<K, File_loader, 
								 SBL::CADS::T_Greedy_selection>      Space_filling_model_coarse_graining_traits;

typedef T_Space_filling_model_coarse_graining_manager<Space_filling_model_coarse_graining_traits>                 Space_filling_model_coarse_graining_manager;

int main(int argc, char *argv[])
{
  std::string specific_help = "";
  Space_filling_model_coarse_graining_manager app("sbl-ballcovor-txt", specific_help);
  app.parse_command_line(argc, argv);
  app.run_application();

  return 0;
}
