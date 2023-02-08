//! \sbl_add_program_to_Applications{sbl-protein-info.exe, Loads a PDB file and prints a number of statistics about the loaded polypetidic chains, Protein_representation}

#include <list>
#include <iostream>
#include <sstream>
#include <iterator>
#include <algorithm>
#include <boost/program_options.hpp>



// Defining the traits class and instantiating Spectrus
//i===============================================================================
// #include <../../../include/SBL/CSB/Spectrus.hpp> // WHY THE CORRECT ONE DOES NOT WORK? 
#include <SBL/CSB/Spectral_clustering.hpp>


typedef T_Spectral_clustering<SC_graph_type> Spectral_clust;


void build_graph1(SC_graph_type& g){
  SCG_vertex v1, v2, v3, v4;
  SCG_edge e;

  v1 = add_vertex(g); g[v1].index = 0; g[v1].degree = 2.;
  v2 = add_vertex(g);
  v3 = add_vertex(g);
  v4 = add_vertex(g);
  
  e = (add_edge(v1, v2, g)).first;//add_edge returns a pair
  g[e].weight = 2.;

/*
  SCG_vertex_index_pmap  vi_pm = get(vertex_index_t(), g);

 

  v2 = add_vertex(g);
  v3 = add_vertex(g);
  v4 = add_vertex(g);

  e = (add_edge(v1, v2, g)).first;//add_edge returns a pair
  boost::put(boost::edge_weight, g, e, 2);
*/
}

int main(int argv, char** argc){
  
  // todo add vertices and edges
  SC_graph_type g;
  build_graph1(g);

  // spectral clust
  Spectral_clust sc(g);
  sc.compute_degrees_and_graph_volume();
}

