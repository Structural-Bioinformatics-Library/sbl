//! \addExecutableToApplications{sbl-vorlume-txt.exe, Computes the volume of a molecular complex from a txt file listing 3D spheres, Space_filling_model_surface_volume}


#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>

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
typedef CGAL::Exact_predicates_inexact_constructions_kernel   K;

typedef T_Space_filling_model_surface_volume_traits_for_spheres<K>                          Traits;
typedef T_Space_filling_model_surface_volume_workflow<Traits, boost::archive::xml_oarchive> Workflow;

int main(int argc, char *argv[])
{
  Workflow workflow("sbl-vorlume-txt", "This executable takes as input a txt file listing 3D spheres.");
  workflow.init();
  workflow.parse_command_line(argc, argv);
  workflow.start();

  return 0;
}
