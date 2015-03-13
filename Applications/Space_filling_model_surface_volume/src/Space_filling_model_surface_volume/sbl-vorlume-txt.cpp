//! \sbl_add_executable_to_Applications{sbl-vorlume-txt.exe, Computes the volume of a molecular complex from a txt file listing 3D spheres, Space_filling_model_surface_volume}

#include <SBL/Models/Spheres_3_file_loader.hpp>
#include <SBL/Models/No_particle_annotator.hpp>

#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Regular_triangulation_euclidean_traits_3.h>
#include <CGAL/Regular_triangulation_3.h>
#include <CGAL/Fixed_alpha_shape_vertex_base_3.h>
#include <CGAL/Fixed_alpha_shape_cell_base_3.h>
#include <CGAL/Fixed_alpha_shape_3.h>

#include <SBL/IO/Alpha_complex_3_molecular_draw.hpp>
#include <SBL/IO/Alpha_complex_3_serialize.hpp>

#include "Space_filling_model_surface_volume_traits.hpp"
#include "Space_filling_model_surface_volume_workflow.hpp"


//Alpha complex definition
typedef CGAL::Exact_predicates_inexact_constructions_kernel                K;

typedef CGAL::Weighted_point<K::Point_3, K::FT>                            Weighted_point;
typedef SBL::Models::T_Spheres_3_file_loader<Weighted_point, K::Point_3>   File_loader;
typedef SBL::Models::No_particle_annotator                                 Annotations_loader;

typedef CGAL::Regular_triangulation_euclidean_traits_3<K>                  RTraits;
typedef CGAL::Fixed_alpha_shape_vertex_base_3<RTraits>                     Vb; 
typedef CGAL::Fixed_alpha_shape_cell_base_3<RTraits>                       Cb;
typedef CGAL::Triangulation_data_structure_3<Vb, Cb>                       Tds;
typedef CGAL::Regular_triangulation_3<RTraits, Tds>                        Rt;
typedef CGAL::Fixed_alpha_shape_3<Rt>                                      Alpha_complex;


struct Alpha_complex_input_builder
{
  template <class AlphaComplexModule>
  void operator()(File_loader& loader, AlphaComplexModule& module)const
  {
     std::copy(loader.get_data().begin(), loader.get_data().end(), 
	       std::back_inserter(*module.get_particles()));
  }
};

typedef T_Space_filling_model_surface_volume_traits<File_loader, Annotations_loader, Weighted_point, 
						    Alpha_complex, Alpha_complex_input_builder> Traits;
typedef T_Space_filling_model_surface_volume_workflow<Traits, boost::archive::xml_oarchive>     Workflow;

int main(int argc, char *argv[])
{
  Workflow workflow("sbl-vorlume-txt", "This executable takes as input a txt file listing 3D spheres.");
  workflow.start(argc, argv);

  return 0;
}
