#include <iostream>
#include <fstream>

#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Regular_triangulation_euclidean_traits_3.h>
#include <CGAL/Regular_triangulation_3.h>

#include <SBL/IO/VMD_viewer.hpp>
#include <SBL/IO/Regular_triangulation_3_molecular_view.hpp>

typedef CGAL::Exact_predicates_inexact_constructions_kernel      K;
typedef CGAL::Regular_triangulation_euclidean_traits_3<K>        RTraits;
typedef CGAL::Triangulation_vertex_base_3<RTraits>               Vb;
typedef CGAL::Regular_triangulation_cell_base_3<RTraits>         Cb;
typedef CGAL::Triangulation_data_structure_3<Vb, Cb>             Tds;
typedef CGAL::Regular_triangulation_3<RTraits, Tds>              Regular_triangulation_3;

int main(int argc, char *argv[])
{
  Regular_triangulation_3 T;

  //Read 3D point from an input file and insert them in the
  //triangulation.
  if(argc < 2) return -1;
  std::ifstream in(argv[1]);
  while(!in.eof())
    {
      CGAL::Weighted_point<K::Point_3, K::FT> wp;
      in >> wp;
      if(in.eof()) continue;
      T.insert(wp);
    }
  in.close();

  std::ofstream out("triangulation.vmd");
  SBL::IO::VMD_viewer viewer(out);
  viewer << std::make_pair("Triangulation", &T);
  out.close();

  return 0;
}
