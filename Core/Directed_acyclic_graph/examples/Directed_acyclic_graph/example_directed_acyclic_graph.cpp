#include <SBL/CADS/Directed_acyclic_graph.hpp>
#include <iostream>
#include <fstream>

//Representation of the DAG, and data structure for the output in DOT format.
typedef SBL::CADS::T_Directed_acyclic_graph<unsigned>    DAG;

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

  //Store the minimal elements lower than the first vertex in the DAG and count them.
  std::vector<DAG::Vertex> mins;
  H.get_minimal_elements_from(*(H.vertices_begin()), std::back_inserter(mins));
  std::cout << "Number of minimal elements of the first inserted vertex: " << mins.size() << std::endl;

  return 0;
}
