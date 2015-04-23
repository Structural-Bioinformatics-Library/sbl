//! \sbl_add_executable_to_Applications{sbl-ballcovor-txt.exe, Coarse grain model of a list of input spheres in a plain txt file, Space_filling_model_coarse_graining}

#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Regular_triangulation_euclidean_traits_3.h>
#include <CGAL/Regular_triangulation_3.h>
#include <CGAL/Fixed_alpha_shape_vertex_base_3.h>
#include <CGAL/Fixed_alpha_shape_cell_base_3.h>
#include <CGAL/Fixed_alpha_shape_3.h>
#include <SBL/IO/Alpha_complex_3_serialize.hpp>
#include <SBL/Models/Spheres_3_file_loader.hpp>
#include <SBL/Models/No_particle_annotator.hpp>
#include "Space_filling_model_coarse_graining_traits.hpp"
#include "Space_filling_model_coarse_graining_workflow.hpp"

//Alpha complex definition
typedef CGAL::Exact_predicates_inexact_constructions_kernel  K;
typedef CGAL::Regular_triangulation_euclidean_traits_3<K>    RTraits;
typedef CGAL::Fixed_alpha_shape_vertex_base_3<RTraits>       Vb;
typedef CGAL::Fixed_alpha_shape_cell_base_3<RTraits>         Cb;
typedef CGAL::Triangulation_data_structure_3<Vb, Cb>         Tds;
typedef CGAL::Regular_triangulation_3<RTraits, Tds>          Rt;
typedef CGAL::Fixed_alpha_shape_3<Rt>                        Alpha_complex;

//File loader definition
typedef CGAL::Weighted_point<K::Point_3, K::FT>                          Weighted_point;
typedef SBL::Models::T_Spheres_3_file_loader<Weighted_point, K::Point_3> Molecular_geometric_model_loader;
typedef SBL::Models::No_particle_annotator                                 Annotations_loader;

//Set the input of the alpha-complex
struct Alpha_complex_input_builder
{
  template <class AlphaComplexModule>
  inline void operator()(Molecular_geometric_model_loader& file_loader, unsigned i, AlphaComplexModule& module)
  {
    std::copy(file_loader.get_data(i).begin(),
	      file_loader.get_data(i).end(),
	      std::back_inserter(*module.get_particles()));
  }
};//end struct Alpha_complex_input_builder

//Instantiation of the application
typedef T_Space_filling_model_coarse_graining_traits<Molecular_geometric_model_loader, Annotations_loader, Weighted_point, Alpha_complex, Alpha_complex_input_builder> Traits;
typedef T_Space_filling_model_coarse_graining_workflow<Traits, boost::archive::xml_oarchive>                                               Workflow;

int main(int argc, char *argv[])
{
  std::string specific_help = "";
  Workflow workflow("sbl-ballcovor-txt", specific_help, "no loop");
  workflow.start(argc, argv);

  return 0;
}
