#include <iostream>
#include <fstream>

#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Triangulation_3.h>

#include <boost/archive/xml_oarchive.hpp>
#include <boost/serialization/list.hpp>
#include <SBL/IO/Triangulation_3_serialize.hpp>

typedef CGAL::Exact_predicates_inexact_constructions_kernel      K;
typedef CGAL::Triangulation_3<K>                                 Triangulation_3;
typedef Triangulation_3::Cell_handle                             Cell_handle;
typedef Triangulation_3::Facet                                   Facet;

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


  //Store in a xml archive the serialized vertices of the triangulation.
  std::ofstream out("triangulation.xml");
  boost::archive::xml_oarchive* xml = new boost::archive::xml_oarchive(out);
  std::list<Triangulation_3::Vertex> vertices(T.finite_vertices_begin(), T.finite_vertices_end());
  *xml <<  boost::serialization::make_nvp("triangulation_vertices", vertices);
  delete xml;
  out.close();

  return 0;
}
