
#ifndef BOOST_NO_HASH
#define BOOST_NO_HASH
#endif

#include <boost/graph/adjacency_list.hpp>
#include <boost/graph/adj_list_serialize.hpp>

#include <boost/archive/xml_oarchive.hpp>
#include <boost/archive/xml_iarchive.hpp>

#include <fstream> 
#include <iostream>

//If the vertex property is a serializable boost property, no need to
//define the serialization. 
typedef boost::property<boost::vertex_name_t, double> Vertex_property;

//If not, we have to define the following method:

// struct Vertex_property
// { 
//   double mass;
// };
// namespace boost
// { 
//   namespace serialization
//   { 
//     template <class Archive>
//     void serialize(Archive& ar, Vertex_property& vp, const unsigned int version)
//     { 
//       ar & boost::serialization::make_nvp("mass", vp.mass);
//     }
//   }
// }


typedef boost::adjacency_list<boost::vecS, boost::vecS, boost::undirectedS, Vertex_property> Graph;

int main() 
{ 
  Graph G;

  //load from a file
  std::ifstream in("graph.xml");
  boost::archive::xml_iarchive* xml_in = new boost::archive::xml_iarchive(in);
  *xml_in >> boost::serialization::make_nvp("graph", G);
  delete xml_in;
  in.close();

  //save in a file
  std::ofstream out("graph.xml");
  boost::archive::xml_oarchive* xml_out = new boost::archive::xml_oarchive(out);
  *xml_out << boost::serialization::make_nvp("graph", G);
  delete xml_out;
  out.close();

  return 0;
}
