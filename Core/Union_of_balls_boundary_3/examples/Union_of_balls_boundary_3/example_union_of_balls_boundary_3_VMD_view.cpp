#include <iostream>
#include <fstream>

#include <SBL/Models/Geometric_particle_traits.hpp>

#include <SBL/CSB/Alpha_complex_of_molecular_model.hpp>
#include <SBL/GT/Union_of_balls_boundary_3_data_structure.hpp>
#include <SBL/GT/Union_of_balls_boundary_3_builder.hpp>

#include <SBL/IO/VMD_viewer.hpp>
#include <SBL/IO/Union_of_balls_boundary_3_molecular_view.hpp>

typedef SBL::Models::T_Geometric_particle_traits<>                            Particle_traits;
typedef Particle_traits::Geometric_kernel                                     K;

typedef SBL::CSB::T_Alpha_complex_of_molecular_model<Particle_traits>         Alpha_complex;
typedef SBL::GT::T_Union_of_balls_boundary_3_data_structure<Alpha_complex>    Boundary;
typedef SBL::GT::T_Union_of_balls_boundary_3_builder<Boundary>                Boundary_builder;

int main(int argc, char *argv[]){

  if(argc < 2) return -1;

  std::ifstream in(argv[1]);
  std::vector<K::Sphere_3> spheres;
  while(!in.eof())
    {
      K::Point_3 p;
      K::FT r;
      in >> p >> r;
      if(!in.eof())
	spheres.push_back(K::Sphere_3(p, r*r));
    }
  in.close();

  Boundary boundary(spheres.begin(), spheres.end());
  Boundary_builder boundary_builder;
  boundary_builder(boundary);

  std::ofstream out("boundary.vmd");
  {
    SBL::IO::VMD_viewer viewer(out);
    viewer.make_new_molecule("Boundary Halfedges");
    viewer.set_graphics_color("red");
    viewer.delete_first_representation();
    viewer.add_new_representation();
    for(Boundary::Halfedge_iterator it = boundary.halfedges_begin(); it != boundary.halfedges_end(); (it++)++)
      {
	viewer << std::make_pair((const Boundary*)(&boundary), (Boundary::Halfedge_handle)it);
	out << std::endl;
      }
  }
  out.close();

  return 0;
}
