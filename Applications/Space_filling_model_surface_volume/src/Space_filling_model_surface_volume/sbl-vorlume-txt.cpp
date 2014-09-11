//! \addExecutableToApplications{sbl-vorlume-txt.exe, Computes the volume of a molecular complex from a txt file listing 3D spheres, Space_filling_model_surface_volume}

#include <SBL/Models/Spheres_3_file_loader.hpp>

#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Regular_triangulation_euclidean_traits_3.h>
#include <CGAL/Regular_triangulation_3.h>
#include <CGAL/Fixed_alpha_shape_vertex_base_3.h>
#include <CGAL/Fixed_alpha_shape_cell_base_3.h>
#include <CGAL/Fixed_alpha_shape_3.h>

#include "Space_filling_model_surface_volume_traits.hpp"
#include "Space_filling_model_surface_volume_workflow.hpp"

//TODO: move it to alpha complex extensions
//serializing vertices of the alpha-complex
namespace boost
{
  namespace serialization
  {
    template <class Archive, class Traits, class Vb>
    void save(Archive& ar, 
	      const typename CGAL::Fixed_alpha_shape_vertex_base_3<Traits, Vb>& v, 
	      typename boost::serialization::version_type version)
    {
      double x = CGAL::to_double(v.point().point().x());
      double y = CGAL::to_double(v.point().point().y());
      double z = CGAL::to_double(v.point().point().z());
      double w = CGAL::to_double(v.point().weight());
      ar & make_nvp("x", x);
      ar & make_nvp("y", y);
      ar & make_nvp("z", z);
      ar & make_nvp("w", w);
    }
    template <class Archive, class Traits, class Vb>
    void load(Archive& ar, 
	      typename CGAL::Fixed_alpha_shape_vertex_base_3<Traits, Vb>& v, 
	      typename boost::serialization::version_type version)
    {
      assert(false);
    }
    template <class Archive, class Traits, class Vb>
    void serialize(Archive& ar, 
		   typename CGAL::Fixed_alpha_shape_vertex_base_3<Traits, Vb>& v, 
		   typename boost::serialization::version_type version)
    {
      split_free(ar, v, version);
    }
  }
}

//Alpha complex definition
typedef CGAL::Exact_predicates_inexact_constructions_kernel                K;

typedef CGAL::Weighted_point<K::Point_3, K::FT>                            Weighted_point;
typedef SBL::Models::T_Spheres_3_file_loader<Weighted_point, K::Point_3>   File_loader;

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
    return std::copy(loader.get_data().begin(), loader.get_data().end(), 
		     std::back_inserter(module.get_particles()));
  }
};

typedef T_Space_filling_model_surface_volume_traits<File_loader, Weighted_point, 
						    Alpha_complex, Alpha_complex_input_builder> Traits;
typedef T_Space_filling_model_surface_volume_workflow<Traits, boost::archive::xml_oarchive>     Workflow;

int main(int argc, char *argv[])
{
  Workflow workflow("sbl-vorlume-txt", "This executable takes as input a txt file listing 3D spheres.");
  workflow.init();
  workflow.parse_command_line(argc, argv);
  workflow.start();

  return 0;
}
