//! \addExecutableToApplications{sbl-ballcovor-txt.exe, Coarse grain model of a list of input spheres in a plain txt file, Space_filling_model_coarse_graining}

#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Regular_triangulation_euclidean_traits_3.h>
#include <CGAL/Regular_triangulation_3.h>
#include <CGAL/Fixed_alpha_shape_vertex_base_3.h>
#include <CGAL/Fixed_alpha_shape_cell_base_3.h>
#include <CGAL/Fixed_alpha_shape_3.h>

#include <SBL/Models/Spheres_3_file_loader.hpp>

#include "Space_filling_model_coarse_graining_traits.hpp"

#include "Space_filling_model_coarse_graining_manager.hpp"

//Alpha complex definition
typedef CGAL::Exact_predicates_inexact_constructions_kernel K;
typedef CGAL::Regular_triangulation_euclidean_traits_3<K>   Traits;
typedef CGAL::Fixed_alpha_shape_vertex_base_3<Traits>       Vb;
typedef CGAL::Fixed_alpha_shape_cell_base_3<Traits>         Cb;
typedef CGAL::Triangulation_data_structure_3<Vb, Cb>        Tds;
typedef CGAL::Regular_triangulation_3<Traits, Tds>          Rt;
typedef CGAL::Fixed_alpha_shape_3<Rt>                       Alpha_complex;

//File loader definition
typedef CGAL::Weighted_point<K::Point_3, K::FT>                          Weighted_point;
typedef SBL::Models::T_Spheres_3_file_loader<Weighted_point, K::Point_3> File_loader_base;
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

//Construct the triangulation for spheres
struct  Triangulation_builder
{
  void operator()(File_loader& file_loader, unsigned index, Alpha_complex::Triangulation& T)const
  { 
    T.insert(file_loader.get_data()[index]);
  }
};//end struct Triangulation_builder


//Instantiation of the application
typedef T_Space_filling_model_coarse_graining_traits<Alpha_complex, File_loader, Triangulation_builder> Space_filling_model_coarse_graining_traits;
typedef T_Space_filling_model_coarse_graining_manager<Space_filling_model_coarse_graining_traits>       Space_filling_model_coarse_graining_manager;

int main(int argc, char *argv[])
{
  std::string specific_help = "";
  Space_filling_model_coarse_graining_manager app("sbl-ballcovor-txt", specific_help);
  app.parse_command_line(argc, argv);
  app.run_application();

  return 0;
}
