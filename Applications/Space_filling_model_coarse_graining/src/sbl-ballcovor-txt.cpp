//! \addExecutableToApplications{sbl-ballcovor-txt.exe, Coarse grain model of a list of input spheres in a plain txt file, Space_filling_model_coarse_graining}

#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>

#include "Space_filling_model_coarse_graining_traits_for_spheres.hpp"
#include "Space_filling_model_coarse_graining_manager.hpp"

typedef CGAL::Exact_predicates_inexact_constructions_kernel K;

template <class FileLoaderBase>
struct T_File_loader : public FileLoaderBase
{

  //Accessors

public:

  inline unsigned get_number_of_systems(void)const
  {
    return 1;
  }

  inline const typename FileLoaderBase::Sphere_3_vector& get_ith_data(unsigned i)const
  {
    return this->get_data();
  }

  inline typename FileLoaderBase::Sphere_3_vector& get_ith_data(unsigned i)
  {
    return this->get_data();
  }

  inline std::string get_ith_name(unsigned i)const
  {
    return "Spheres";
  }

  inline bool build(void)
  {
    return FileLoaderBase::build();
  }

};

typedef T_Space_filling_model_coarse_graining_traits_for_spheres<K, T_File_loader>      Space_filling_model_coarse_graining_traits;

typedef T_Space_filling_model_coarse_graining_manager<Space_filling_model_coarse_graining_traits>                 Space_filling_model_coarse_graining_manager;

int main(int argc, char *argv[])
{
  std::string specific_help = "";
  Space_filling_model_coarse_graining_manager app("sbl-ballcovor-txt", specific_help);
  app.parse_command_line(argc, argv);
  app.run_application();

  return 0;
}
