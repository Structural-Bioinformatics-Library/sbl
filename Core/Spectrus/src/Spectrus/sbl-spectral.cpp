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

// build the complete graph Kn on n vertices
void build_Kn(SC_graph_type& g, unsigned n){
  std::vector<SCG_vertex>  vces(n);
  SCG_edge e;
  
  for(unsigned i =0; i<n; i++)
    vces[i] = add_vertex(g);
  
  for(unsigned i = 0; i<n; i++)
    for(int j = i+1; j<n; j++){
        e = (add_edge(vces[i], vces[j], g)).first;//add_edge returns a pair
	g[e].weight = 1;
    }
}

void build_graph1(SC_graph_type& g, unsigned n)
{
  build_Kn(g, n);
}

int main(int argv, char** argc){
  
  // todo add vertices and edges
  SC_graph_type g;
  build_graph1(g, 4);

  // spectral clust
  Spectral_clust sc(g);
  sc.compute_degrees_and_graph_volume();
}

