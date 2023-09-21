#include <SBL/CADS/Directed_acyclic_graph.hpp>
#include <SBL/IO/Directed_acyclic_graph_serialize.hpp>
#include <boost/archive/xml_oarchive.hpp>
#include <boost/archive/xml_iarchive.hpp>
#include <iostream>
#include <fstream>

//Representation of the DAG.
typedef SBL::CADS::T_Directed_acyclic_graph<unsigned> DAG;

int main(int argv, char* argc[])
{
  if(argv < 2) return -1;

  //Instantiate a DAG where the maximal elements are the roots of the DAG.
  DAG H(DAG::MAXIMAL_ROOT_ORIENTATION);
  std::vector<DAG::Vertex> vertices;
  std::ifstream in(argc[1]);;
  while(!in.eof())
    {
      unsigned i, j;
      in >> i; if(in.eof()) continue; 
      in >> j; if(in.eof()) continue; 
      while(H.get_number_of_vertices() <= std::max(i, j))
	vertices.push_back(H.add_vertex(H.get_number_of_vertices()));
      H.add_edge(vertices[i], vertices[j]);
    }
  in.close();

  std::ofstream out_ar("dag.xml");
  boost::archive::xml_oarchive* xml_out = new boost::archive::xml_oarchive(out_ar);
  *xml_out << boost::serialization::make_nvp("dag", H);
  delete xml_out;
  out_ar.close();

  DAG T;
  std::ifstream in_ar("dag.xml");
  boost::archive::xml_iarchive* xml_in = new boost::archive::xml_iarchive(in_ar);
  *xml_in >> boost::serialization::make_nvp("dag", T);
  delete xml_in;
  in_ar.close();

  return 0;
}
