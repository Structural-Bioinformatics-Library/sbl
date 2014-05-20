//! \addExecutableToApplications{sbl-vorlume-txt.exe, Computes the volume of an union of balls from a plain txt file, Space_filling_model_surface_volume}

#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Regular_triangulation_euclidean_traits_3.h>
#include <CGAL/Regular_triangulation_3.h>
#include <CGAL/Fixed_alpha_shape_vertex_base_3.h>
#include <CGAL/Fixed_alpha_shape_cell_base_3.h>
#include <CGAL/Fixed_alpha_shape_3.h>

#include <SBL/Models/Spheres_3_file_loader.hpp>

#include "Space_filling_model_surface_volume_traits.hpp"
#include "Space_filling_model_surface_volume_manager.hpp"

#include <boost/serialization/nvp.hpp>
#include <boost/serialization/split_free.hpp>

//Alpha complex definition

//Vertex with an index for an ordering used in the serialization.
template < class GT, class Vb = CGAL::Triangulation_ds_vertex_base_3<> >
class T_My_vertex_base : public Vb
{
public:
  typedef T_My_vertex_base<GT, Vb> Self;
  typedef Vb                       Base;
private:
  static int s_count;
  int        m_index;
public:
  T_My_vertex_base(void) : Base(), m_index(s_count++) {}

  template < class TDS2 >
  struct Rebind_TDS {
    typedef typename Vb::template Rebind_TDS<TDS2>::Other  Vb2;
    typedef T_My_vertex_base<GT, Vb2>                Other;
  };
  friend inline bool operator<(const Self& u, const Self& v)
  {
    return u.m_index < v.m_index;
  }
};//end class T_My_vertex_base
template < class GT, class Vb>
int T_My_vertex_base<GT, Vb>::s_count = 0;

typedef CGAL::Exact_predicates_inexact_constructions_kernel K;
typedef CGAL::Regular_triangulation_euclidean_traits_3<K>   Traits;
typedef CGAL::Fixed_alpha_shape_vertex_base_3<Traits>       Vb;
typedef T_My_vertex_base<Traits, Vb>                        Mvb;
typedef CGAL::Fixed_alpha_shape_cell_base_3<Traits>         Cb;
typedef CGAL::Triangulation_data_structure_3<Mvb, Cb>       Tds;
typedef CGAL::Regular_triangulation_3<Traits, Tds>          Rt;
typedef Rt                                                  Triangulation;
typedef CGAL::Fixed_alpha_shape_3<Rt>                       Alpha_complex;

//File loader definition
typedef CGAL::Weighted_point<K::Point_3, K::FT>                          Weighted_point;
typedef SBL::Models::T_Spheres_3_file_loader<Weighted_point, K::Point_3> File_loader;

//Construct the triangulation for spheres
struct  Triangulation_builder
{
  void operator()(File_loader& file_loader, Alpha_complex::Triangulation& T)const
  { 
    for(unsigned i = 0; i < file_loader.get_data().size(); i++)
      T.insert(file_loader.get_data()[i]);
  }
};//end struct Triangulation_builder

//Serialization of vertices
namespace boost
{
  namespace serialization
  {
    template <class Archive>
    inline void save(Archive& ar, const Alpha_complex::Vertex& v, const unsigned int version)
    {
      Weighted_point wp = v.point();
      double x = CGAL::to_double(wp.point().x());
      double y = CGAL::to_double(wp.point().y());
      double z = CGAL::to_double(wp.point().z());
      double r = CGAL::sqrt(CGAL::to_double(wp.weight()));
      ar << boost::serialization::make_nvp("x", x);
      ar << boost::serialization::make_nvp("y", y);
      ar << boost::serialization::make_nvp("z", z);
      ar << boost::serialization::make_nvp("radius", r);
    }
    template <class Archive>
    inline void load(Archive& ar, const Alpha_complex::Vertex& v, const unsigned int version)
    {
      assert(false);
    }
  }
}
BOOST_SERIALIZATION_SPLIT_FREE(Alpha_complex::Vertex)

//Instantiation of the application
typedef T_Space_filling_model_surface_volume_traits
<Alpha_complex, File_loader, Triangulation_builder>                        Space_filling_model_surface_volume_traits;
typedef T_Space_filling_model_surface_volume_manager<Space_filling_model_surface_volume_traits> Space_filling_model_surface_volume_manager;

int main(int argc, char *argv[])
{
  std::string helper = "This executable takes as input a plain txt file listing a list of spheres (x_i y_i z_i r_i).";
  Space_filling_model_surface_volume_manager app("sbl-vorlume-txt", helper);
  app.parse_command_line(argc, argv);
  app.run_application();

  return 0;
}
