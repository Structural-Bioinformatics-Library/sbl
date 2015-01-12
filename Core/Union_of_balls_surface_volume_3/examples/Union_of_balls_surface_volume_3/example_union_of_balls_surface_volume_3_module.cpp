//Load a file listing the spheres
#include <SBL/Models/Spheres_3_file_loader.hpp>
//CGAL alpha complex
#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Regular_triangulation_euclidean_traits_3.h>
#include <CGAL/Regular_triangulation_3.h>
#include <CGAL/Fixed_alpha_shape_vertex_base_3.h>
#include <CGAL/Fixed_alpha_shape_cell_base_3.h>
#include <CGAL/Fixed_alpha_shape_3.h>
//Boundary
#include <SBL/GT/Union_of_balls_boundary_3_data_structure.hpp>
//Modules
#include <SBL/Modules/Alpha_complex_of_molecular_model_module.hpp>
#include <SBL/Modules/Union_of_balls_surface_volume_3_module.hpp>
#include <SBL/Modules/Module_based_workflow.hpp>
//serialize the vertices of the alpha-complex, for the surface volume module
#include <SBL/IO/Alpha_complex_3_serialize.hpp>

//Traits and Modules
class Traits
{
public:
  typedef CGAL::Exact_predicates_inexact_constructions_kernel                K;
  typedef SBL::Models::T_Spheres_3_file_loader
  <CGAL::Weighted_point<K::Point_3, K::FT>, K::Point_3>                      File_loader;
  typedef CGAL::Regular_triangulation_euclidean_traits_3<K>                  RTraits;
  typedef CGAL::Fixed_alpha_shape_vertex_base_3<RTraits>                     Vb;
  typedef CGAL::Fixed_alpha_shape_cell_base_3<RTraits>                       Cb;
  typedef CGAL::Triangulation_data_structure_3<Vb, Cb>                       Tds;
  typedef CGAL::Regular_triangulation_3<RTraits, Tds>                        Rt;
  typedef CGAL::Fixed_alpha_shape_3<Rt>                                      Alpha_complex;
  typedef std::vector<CGAL::Weighted_point<K::Point_3, K::FT> >              Particles_container;
  typedef SBL::GT::T_Union_of_balls_boundary_3_data_structure<Alpha_complex> Union_of_balls_boundary_3;
};//end class Traits
typedef SBL::Modules::T_Alpha_complex_of_molecular_model_module<Traits>      Alpha_complex_module;
typedef SBL::Modules::T_Union_of_balls_surface_volume_3_module<Traits>       Surface_volume_module;

//Joints
void set_spheres(SBL::Modules::Loader_base& loader, SBL::Modules::Module_base& module)
{
  Traits::File_loader& file_loader = (Traits::File_loader&)loader;
  Alpha_complex_module& alpha_complex_module = (Alpha_complex_module&)module;
  
  std::copy(file_loader.get_data().begin(), file_loader.get_data().end(),
	    std::back_inserter(alpha_complex_module.get_particles()));
}
void set_alpha_complex(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
{
  Alpha_complex_module& alpha_complex_module = (Alpha_complex_module&)module_in;
  Surface_volume_module& surface_volume_module = (Surface_volume_module&)module_out;
  
  surface_volume_module.get_alpha_complex() = &alpha_complex_module.get_alpha_complex();
}

int main(int argc, char *argv[]){

  SBL::Modules::Module_based_workflow workflow;
  SBL::Modules::Module_based_workflow::Vertex file_loader = workflow.register_loader<Traits::File_loader>("File Loader");
  SBL::Modules::Module_based_workflow::Vertex alpha_complex_module = workflow.register_module<Alpha_complex_module>("Alpha Complex");
  workflow.make_loader_flow(file_loader, alpha_complex_module, &set_spheres, "spheres");

  SBL::Modules::Module_based_workflow::Vertex surface_volume_module = workflow.register_module<Surface_volume_module>("Surface / Volume");
  workflow.make_module_flow(alpha_complex_module, surface_volume_module, &set_alpha_complex, "alpha-complex");

  workflow.set_end_module(surface_volume_module);

  workflow.parse_command_line(argc, argv);
  workflow.start();

  return 0;
}
