#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Regular_triangulation_euclidean_traits_3.h>
#include <CGAL/Regular_triangulation_3.h>
#include <CGAL/Fixed_alpha_shape_vertex_base_3.h>
#include <CGAL/Fixed_alpha_shape_cell_base_3.h>
#include <CGAL/Fixed_alpha_shape_3.h>

#include <CGAL/Exact_spherical_kernel_3.h>
#include <SBL/GT/Union_of_balls_surface_volume_3.hpp>

#include <iostream>
#include <fstream>

typedef CGAL::Exact_predicates_exact_constructions_kernel      K;
typedef CGAL::Regular_triangulation_euclidean_traits_3<K>        Traits;
typedef CGAL::Fixed_alpha_shape_vertex_base_3<Traits>            Vb;
typedef CGAL::Fixed_alpha_shape_cell_base_3
<Traits, CGAL::Regular_triangulation_cell_base_3<Traits> >       Cb;
typedef CGAL::Triangulation_data_structure_3<Vb, Cb>             Tds;
typedef CGAL::Regular_triangulation_3<Traits, Tds>               Rt;
typedef CGAL::Fixed_alpha_shape_3<Rt>                            Alpha_complex;

#ifndef NDEBUG
typedef CGAL::Exact_spherical_kernel_3                           SK;
#else
typedef CGAL::Simple_cartesian<double>                           KE;
typedef CGAL::Algebraic_kernel_for_spheres_2_3<double>           AK;
typedef CGAL::Spherical_kernel_3<KE, AK>                         SK;
#endif

typedef SBL::GT::T_Union_of_balls_surface_volume_3<Alpha_complex, SK>    Union_of_balls_surface_volume_3;

int main(int argc, char *argv[])
{

  if(argc < 2) return -1;
  std::ifstream in(argv[1]);
  std::vector<Alpha_complex::Weighted_point> spheres;
  while(!in.eof())
    {
      K::Point_3 p;
      K::FT r;
      in >> p >> r;
      if(!in.eof())
	spheres.push_back(Alpha_complex::Weighted_point(p, r*r));
    }
  in.close();

  Alpha_complex A_init(spheres.begin(), spheres.end());
  Union_of_balls_surface_volume_3 surface_volume_init(A_init);
  
  std::ofstream out("spheres_with_cavities.txt");
  std::vector<Alpha_complex::Weighted_point> not_interior_spheres;
  for(Alpha_complex::Finite_vertices_iterator it = A_init.finite_vertices_begin(); it != A_init.finite_vertices_end(); it++)
    if(A_init.classify(it) != Alpha_complex::EXTERIOR && A_init.classify(it) != Alpha_complex::INTERIOR)
      {
	out << it->point().point() << " " << CGAL::sqrt(CGAL::to_double(it->point().weight())) << std::endl;
	not_interior_spheres.push_back(it->point());
      }
  out.close();

  Alpha_complex A(not_interior_spheres.begin(), not_interior_spheres.end());
  Union_of_balls_surface_volume_3 surface_volume(A);

  Union_of_balls_surface_volume_3::FT_output total_area_init = surface_volume_init.area();
  for(unsigned i = 0; i < surface_volume_init.get_number_of_cavities(); i++)
    total_area_init -= surface_volume_init.get_area_of_cavity(i);
  
  Union_of_balls_surface_volume_3::FT_output total_area = surface_volume.area();
  for(unsigned i = 0; i < surface_volume.get_number_of_cavities(); i++)
    total_area -= surface_volume.get_area_of_cavity(i);

  Union_of_balls_surface_volume_3::FT_output total_volume_init = surface_volume_init.volume();
  for(unsigned i = 0; i < surface_volume_init.get_number_of_cavities(); i++)
    total_volume_init += surface_volume_init.get_volume_of_cavity(i);
  
  Union_of_balls_surface_volume_3::FT_output total_volume = surface_volume.volume();
  for(unsigned i = 0; i < surface_volume.get_number_of_cavities(); i++)
    total_volume += surface_volume.get_volume_of_cavity(i);

  CGAL::Uncertain<bool> same_area = (total_area_init == total_area);
  CGAL::Uncertain<bool> same_volume = (total_volume_init == total_volume);
  std::cout << "Total areas:" << total_area_init << " " << total_area << std::endl;
  std::cout << "Equality test:" << (!same_area.is_certain() || same_area) << std::endl;
  // assert(!same_area.is_certain() || same_area);
  std::cout << "Total volumes:" << total_volume_init << " " << total_volume << std::endl;
  std::cout << "Equality test:" << (!same_volume.is_certain() || same_volume) << std::endl;
  // assert(!same_volume.is_certain() || same_volume);
  return 0;
}


