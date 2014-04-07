#include <iostream>
#include <fstream>
#include <set>

#include "ABS-core/GT/Triangulation_extension_3.hpp"
#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Triangulation_3.h>
//serialization and archiving
#include "ABS-core/GT/IO/Triangulation_3_serialized.hpp"
#include <boost/archive/xml_oarchive.hpp>
#include <boost/archive/xml_iarchive.hpp>

//Instantiation of a 3D Triangulation with CGAL, using rational number
//types.
typedef CGAL::Exact_predicates_exact_constructions_kernel        K;
typedef CGAL::Triangulation_3<K>                                 Triangulation_3_base;
typedef GT::T_Triangulation_3_serialized<Triangulation_3_base>   Triangulation_3;
typedef Triangulation_3::Cell_handle                             Cell_handle;
typedef Triangulation_3::Facet                                   Facet;

//Extension for the 3D Triangulation.
typedef GT::T_Triangulation_extension_3<Triangulation_3>  Extension;

//Canonical representation of facets of the triangulation.
typedef Extension::Canonical_facet                        Canonical_facet;

int main(int argc, char *argv[])
{
  Triangulation_3 T;

  //Read 3D point from an input file and insert them in the
  //triangulation.
  if(argc < 2)
    {
      //Load from a xml archive the serialized vertices of the triangulation.
      std::ifstream in("triangulation.xml");
      boost::archive::xml_iarchive* xml = new boost::archive::xml_iarchive(in);
      *xml >> boost::serialization::make_nvp("Triangulation", T);
      delete xml;
      in.close();
    }
  else
    {
      std::ifstream in(argv[1]);
      unsigned n; in >> n;
      for(unsigned i = 0; i < n; i++){K::Point_3 p; in >> p; T.insert(p);}
      in.close();
    }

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

  //Store in a xml archive the serialized vertices of the triangulation.
  std::ofstream out("triangulation.xml");
  boost::archive::xml_oarchive* xml = new boost::archive::xml_oarchive(out);
  *xml <<  boost::serialization::make_nvp("Triangulation", T);
  delete xml;
  out.close();

  return 0;
}
