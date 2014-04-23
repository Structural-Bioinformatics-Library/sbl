//! \addExecutableToApplications{sbl-vorlume-txt.exe, Computes the volume of an union of balls from a plain txt file, Space_filling_model_surface_volume}

#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Regular_triangulation_euclidean_traits_3.h>
#include <CGAL/Regular_triangulation_3.h>
#include <CGAL/Fixed_alpha_shape_vertex_base_3.h>
#include <CGAL/Fixed_alpha_shape_cell_base_3.h>
#include <CGAL/Fixed_alpha_shape_3.h>

#include <SBL/Models/Spheres_3_file_loader.hpp>

#include <SBL/GT/IO/Weighted_alpha_complex_3_serialized.hpp>

#include "Space_filling_model_surface_volume_traits.hpp"
#include "Space_filling_model_surface_volume_manager.hpp"

//Alpha complex definition
typedef CGAL::Exact_predicates_inexact_constructions_kernel K;
typedef CGAL::Regular_triangulation_euclidean_traits_3<K>   Traits;
typedef CGAL::Fixed_alpha_shape_vertex_base_3<Traits>       Vb;
typedef CGAL::Fixed_alpha_shape_cell_base_3<Traits>         Cb;
typedef CGAL::Triangulation_data_structure_3<Vb, Cb>        Tds;
typedef CGAL::Regular_triangulation_3<Traits, Tds>          Rt;
typedef Rt                                                  Triangulation;
typedef CGAL::Fixed_alpha_shape_3<Rt>                       Alpha_complex;

//File loader definition
typedef CGAL::Weighted_point<K::Point_3, K::FT>                          Weighted_point;
typedef SBL::Models::T_Spheres_3_file_loader<Weighted_point, K::Point_3> File_loader;

//Construct the triangulation for spheres
struct  Construct_triangulation
{
  void operator()(File_loader& file_loader, Alpha_complex::Triangulation& T)const
  { 
    for(unsigned i = 0; i < file_loader.get_data().size(); i++)
      T.insert(file_loader.get_data()[i]);
  }
};//end struct Construct_triangulation

//Serialization of vertices
typedef SBL::GT::T_Weighted_alpha_complex_3_serialized_vertex<Alpha_complex> Serialized_vertex;

//Instantiation of the application
typedef T_Space_filling_model_surface_volume_traits
<Alpha_complex, File_loader, Construct_triangulation, Serialized_vertex>                        Space_filling_model_surface_volume_traits;
typedef T_Space_filling_model_surface_volume_manager<Space_filling_model_surface_volume_traits> Space_filling_model_surface_volume_manager;

int main(int argc, char *argv[])
{
  std::string helper = "This executable takes as input a plain txt file listing a list of spheres (x_i y_i z_i r_i).";
  Space_filling_model_surface_volume_manager app("sbl-vorlume-txt", helper);
  app.parse_command_line(argc, argv);
  app.run_application();

  return 0;
}
