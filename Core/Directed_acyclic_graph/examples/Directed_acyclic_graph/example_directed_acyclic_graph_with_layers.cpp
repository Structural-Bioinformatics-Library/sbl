#include <SBL/CADS/Directed_acyclic_graph_with_layers.hpp>
#include <SBL/IO/Directed_acyclic_graph_with_layers_serialize.hpp>
#include <SBL/IO/Directed_acyclic_graph_with_layers_dot.hpp>
// #include <Forest_with_roots_embedder.hpp>
// #include <Eps_graph_displayer.hpp>
#include <set>
#include <string>
#include <iostream>
#include <fstream>
#include <boost/archive/xml_oarchive.hpp>
#include <boost/archive/xml_iarchive.hpp>


//Representation of a protein complex, that is a set of protein types
//(i.e string).
struct Protein_complex : public std::set<std::string>
{
  //Dump the protein complex in an output stream.
  friend std::istream& operator>>(std::istream& in, Protein_complex& P){
    int size; std::string p;
    in >> size;
    for(unsigned i = 0; i < size; i++){in >> p; P.insert(p);}
    return in;
  }
  
public:
  
  friend class access;
  
  template<class Archive> inline void save(Archive& ar, const unsigned version)const
  {
    int size = this->size();
    ar <<  boost::serialization::make_nvp("size", size);
    for(const_iterator it = this->begin(); it != this->end(); it++)
      {
	std::string name = *it;
	ar <<  boost::serialization::make_nvp("name", name);
      }
  }
      
  template<class Archive> inline void load(Archive& ar, const unsigned version)
  {
    int size;
    ar >> boost::serialization::make_nvp("size", size);
    for(unsigned i = 0; i < size; i++)
      {
	std::string name;
	ar >>  boost::serialization::make_nvp("name", name);
	this->insert(name);
      }
  }
  
  BOOST_SERIALIZATION_SPLIT_MEMBER();
};


namespace SBL
{

  namespace IO
  {
    void save_in_dot_format(std::ostream& out, const Protein_complex& P)
    {
      std::set<std::string>::const_iterator it = P.begin();
      out << "label=\"{" << *it;
      it++;
      int i = 1;
      for(; it != P.end(); it++, i++){
	if(i % 2 == 0) out << "\\n";
	out << ", " << *it;
      }
      out << "}\"";
      
    }

  }
}


//Partial order of a set of protein complexes, that is an inclusion
//relationship.
struct Is_subcomplex
{
  bool operator()(const Protein_complex& P_1, const Protein_complex& P_2)const
  {
    return P_1.size() < P_2.size() && std::includes(P_2.begin(), P_2.end(), P_1.begin(), P_1.end());
  }
};

//Representation of the DAG with layers, and data structure for the output in DOT format.
typedef SBL::CADS::T_Directed_acyclic_graph_with_layers<Protein_complex>     DAG;

struct Children_range
{
  std::pair<DAG::Children_iterator, DAG::Children_iterator>
  operator()(DAG::Vertex v, const DAG& G)const
  {
    return std::make_pair(G.children_begin(v), G.children_end(v));
  }
};

struct Get_layer
{
  const DAG* m_G;
  Get_layer(const DAG& G):m_G(&G){}
  unsigned operator()(DAG::Vertex v)const
  {
    return this->m_G->get_height(v);
  }
};

// typedef T_Forest_with_roots_embedder<DAG, DAG::Vertex, Children_range> Forest_embedder;
// typedef T_Eps_graph_displayer<Forest_embedder>                         Eps_displayer;

int main(int argv, char* argc[]){
  //Instantiate a DAG with layers where the maximal elements are the roots of the DAG.
  DAG H(DAG::MAXIMAL_ROOT_ORIENTATION);
  
  //the protein complexes with their associated height in the DAG with layers.
  std::vector<std::pair<unsigned, Protein_complex > > complexes;

  //Read the protein complexes from an input stream (the height of a
  //protein complex is determined by the size of that protein complex)
  if(argv < 2) return -1;

  std::ifstream in(argc[1]);
  int n; in >> n;
  for(unsigned i = 0; i < n; i++){
    complexes.push_back(std::make_pair(0, Protein_complex()));
    in >> complexes.back().second;
    complexes.back().first = complexes.back().second.size();
  }
  in.close();

  //Fill the DAG with the protein complexes using the partial order Is_subcomplex.
  H.build_from_partially_ordered_set(complexes.begin(), complexes.end(), Is_subcomplex());

  //Assuming that there are at least 5 layers, store all the vertices
  //of layers number 2, 3 and 4.
  std::vector<DAG::Vertex> vertices;
  std::copy(H.layer_begin(2), H.layer_end(2), std::back_inserter(vertices));
  std::copy(H.layer_begin(3), H.layer_end(3), std::back_inserter(vertices));
  std::copy(H.layer_begin(4), H.layer_end(4), std::back_inserter(vertices));

  //Store all the edges of the induced subgraph of the stored vertices.
  std::vector<DAG::Edge> edges;
  H.get_induced_subgraph(vertices.begin(), vertices.end(), std::back_inserter(edges));

  //Create a DAG , that is the subgraph of H with the given vertices and edges.
  DAG subgraph(DAG::MAXIMAL_ROOT_ORIENTATION);
  H.get_subgraph(vertices.begin(), vertices.end(), edges.begin(), edges.end(), subgraph);
  std::cout << "Number of edges in subgraph: " << subgraph.get_number_of_edges() << std::endl;

  //Print the subgraph in Dot format.
  SBL::IO::save_in_dot_format(std::cout, H);

  Get_layer get_layer(H);
  // Forest_embedder embedder(H, H.maximal_elements_begin(), H.maximal_elements_end(), get_layer);
  // std::ofstream out("test.eps");
  // Eps_displayer displayer(embedder, H.vertices_begin(), H.vertices_end(), out);
  // for(DAG::Vertices_iterator it = H.vertices_begin(); it != H.vertices_end(); it++)
  //   {
  //     displayer(*it);
  //     for(DAG::Children_iterator jt = H.children_begin(*it); jt != H.children_end(*it); jt++)
  // 	displayer(*it, *jt);
  //   }
  // out.close();

  std::ofstream out2("dag.xml");
  boost::archive::xml_oarchive* xml = new boost::archive::xml_oarchive(out2);
  *xml << boost::serialization::make_nvp("dag", H);
  delete xml;
  out2.close();

  DAG T;
  std::ifstream in2("dag.xml");
  boost::archive::xml_iarchive* xml_in = new boost::archive::xml_iarchive(in2);
  *xml_in >> boost::serialization::make_nvp("dag", T);
  delete xml_in;
  in2.close();
  return 0;
}
