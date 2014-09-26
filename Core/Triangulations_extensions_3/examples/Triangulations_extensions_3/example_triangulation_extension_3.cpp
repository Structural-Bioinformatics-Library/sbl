#include <iostream>
#include <fstream>
#include <set>

#include <SBL/GT/Triangulation_extension_3.hpp>
#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Triangulation_3.h>

typedef CGAL::Exact_predicates_inexact_constructions_kernel      K;
typedef CGAL::Triangulation_3<K>                                 Triangulation_3;
typedef Triangulation_3::Cell_handle                             Cell_handle;
typedef Triangulation_3::Facet                                   Facet;

//Extension for the 3D Triangulation.
typedef SBL::GT::T_Triangulation_extension_3<Triangulation_3>    Extension;

//Canonical representation of facets of the triangulation.
typedef Extension::Canonical_facet                               Canonical_facet;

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

  //Collect the facets and sort them using their canonical representation.
  std::set<Canonical_facet> facets;
  for(Triangulation_3::Finite_facets_iterator it = T.finite_facets_begin();
      it != T.finite_facets_end(); it++)
    facets.insert(Canonical_facet(*it, T));
  std::cout << "Number of finite facets in the triangulation: " << facets.size() << std::endl;

  //Check that the cells bounding a facet (here the first one of the
  //collected facets) are cofaces of this facet.
  Extension::Is_coface is_coface;
  Cell_handle c_1 = facets.begin()->get_facet().first;
  Cell_handle c_2 = facets.begin()->get_facet().first->neighbor(facets.begin()->get_facet().second);
  std::cout << "Incident cells are cofaces of a facet: "
	    << (is_coface(c_1, facets.begin()->get_facet()) &&
		is_coface(c_2, facets.begin()->get_facet())) << std::endl;

  //Check that the common facet f' of the bounding cells of a facet f is f.
  Extension::Get_common_facet get_common_facet;
  Facet f = get_common_facet(c_1, c_2);
  std::cout << "Common facet of incident cells is the facet itself: " 
	    << (Canonical_facet(f, T) == *facets.begin()) << std::endl;

  return 0;
}
