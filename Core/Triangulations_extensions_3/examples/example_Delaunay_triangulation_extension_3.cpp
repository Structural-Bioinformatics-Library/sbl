#include <iostream>
#include <fstream>

#include <SBL/GT/Delaunay_triangulation_extension_3.hpp>
#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Delaunay_triangulation_3.h>

//Instantiation of a 3D Delaunay triangulation with CGAL, using
//rational number types.
typedef CGAL::Exact_predicates_inexact_constructions_kernel             K;
typedef CGAL::Delaunay_triangulation_3<K>                               Triangulation_3;

//Extension for the 3D Delaunay triangulation.
typedef SBL::GT::T_Delaunay_triangulation_extension_3<Triangulation_3>  Extension;

int main(int argc, char *argv[])
{
  Triangulation_3 T;

  //Read 3D point from an input file and insert them in the
  //triangulation.
  if(argc < 2) return -1;
  std::ifstream in(argv[1]);
  while(!in.eof())
    {
      K::Point_3 p;
      in >> p;
      if(in.eof()) continue;
      unsigned n; in >> n;
      T.insert(p);
    }
  in.close();

  //Compute the area of the dual of all finite edges of the triangulation.
  Extension::Get_area_of_dual_of_edge get_area(T);
  for(Triangulation_3::Finite_edges_iterator it = T.finite_edges_begin();
      it != T.finite_edges_end(); it++)
    std::cout << "area of dual of edge: " << get_area(*it)<< std::endl;
 
  return 0;
}
