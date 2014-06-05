//! \addExecutableToApplications{sbl-vorlume-txt.exe, Computes the volume of a molecular complex from a txt file listing 3D spheres, Space_filling_model_surface_volume}


#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Regular_triangulation_euclidean_traits_3.h>
#include <CGAL/Regular_triangulation_3.h>
#include <CGAL/Fixed_alpha_shape_vertex_base_3.h>
#include <CGAL/Fixed_alpha_shape_cell_base_3.h>
#include <CGAL/Fixed_alpha_shape_3.h>
#include <SBL/Models/Spheres_3_file_loader.hpp>

#include "Space_filling_model_surface_volume_traits.hpp"
#include "Space_filling_model_surface_volume_manager.hpp"

//Alpha complex definition
typedef CGAL::Exact_predicates_inexact_constructions_kernel   K;
typedef CGAL::Regular_triangulation_euclidean_traits_3<K>     Traits;
typedef CGAL::Fixed_alpha_shape_vertex_base_3<Traits>         Vb;
typedef CGAL::Fixed_alpha_shape_cell_base_3<Traits>           Cb;
typedef CGAL::Triangulation_data_structure_3<Vb, Cb>          Tds;
typedef CGAL::Regular_triangulation_3<Traits, Tds>            Rt;
typedef CGAL::Fixed_alpha_shape_3<Rt>                         Alpha_complex;

typedef SBL::Models::T_Spheres_3_file_loader<Rt::Weighted_point, K::Point_3> File_loader;

//Construct the input data set: note that the input data set is a triangulation.
struct Input_data_builder
{
  typedef Alpha_complex::Triangulation result_type;
  
  void operator()(File_loader& file_loader, result_type& T)const
  { 
    for(unsigned i = 0; i < file_loader.get_data().size(); i++)
      T.insert(file_loader.get_data()[i]);
  }
  
};//end struct Input_data_builder

typedef T_Space_filling_model_surface_volume_traits
<Alpha_complex, File_loader, Input_data_builder>                                               Space_filling_model_surface_volume_traits;
typedef T_Space_filling_model_surface_volume_manager<Space_filling_model_surface_volume_traits> Space_filling_model_surface_volume_manager;

int main(int argc, char *argv[])
{
  std::string helper = "This executable takes as input a txt file listing 3D spheres.";
  Space_filling_model_surface_volume_manager app("sbl-vorlume-txt", helper);
  app.parse_command_line(argc, argv);
  app.run_application();

  return 0;
}
