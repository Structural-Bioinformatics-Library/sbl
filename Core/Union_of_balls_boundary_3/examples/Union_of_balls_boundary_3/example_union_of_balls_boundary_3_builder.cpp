#include <iostream>
#include <fstream>

#include <SBL/Models/Geometric_particle_traits.hpp>

#include <SBL/CSB/Alpha_complex_of_molecular_model.hpp>
#include <SBL/GT/Union_of_balls_boundary_3_data_structure.hpp>
#include <SBL/GT/Union_of_balls_boundary_3_builder.hpp>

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

  std::cout << "number of vertices: " << boundary.size_of_vertices() << std::endl;
  std::cout << "number of halfedges: " << boundary.size_of_halfedges() << std::endl;
  std::cout << "number of faces: " << boundary.size_of_faces() << std::endl;
  std::cout << "number of c.c. of faces: " 
	    << boundary.get_number_of_connected_components_of_faces() << std::endl;
  std::cout << "number of exterior c.c.s of faces: " 
	    << boundary.get_number_of_exterior_connected_components_of_faces() << std::endl;
  std::cout << "size of first exterior c.c. of faces: " 
	    << boundary.get_exterior_connected_component_of_faces(0).size() << std::endl;
  unsigned nb_holes = 0;
  for(Boundary::Face_iterator it = boundary.faces_begin(); it != boundary.faces_end(); it++)
    nb_holes += boundary.get_number_of_holes(it);
  std::cout << "total number of holes: " << nb_holes << std::endl;

  return 0;
}
