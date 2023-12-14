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
#include <SBL/GT/Cluster_engine_spectral_clustering.hpp>


typedef SBL::GT::T_Spectral_clustering<SBL::GT::SC_graph_type> Spectral_clust;

// build the complete graph Kn on n vertices
void build_complete_graph(SBL::GT::SC_graph_type& g, std::vector<SBL::GT::SCG_vertex>& vces, 
			  unsigned first, unsigned last)//vertices in the current copy of Kn
{
  SBL::GT::SCG_edge e;
  
  for(unsigned i = first; i < last; i++)
    for(unsigned j = i+1; j <=last ; j++){
      std::cerr << "e added\n";
      e = (add_edge(vces[i], vces[j], g)).first;//add_edge returns a pair
      g[e].weight = 1;                          // set weight of edge
    }
}

// link n copies of Km
// Nb: no need of coords here: coords will be those of eigenvectors
void build_path_of_complete_graphs(SBL::GT::SC_graph_type& g, unsigned n, unsigned m)
{
  unsigned i;
  SBL::GT::SCG_edge e;
  
  // allocate all n x m vertices
  std::vector<SBL::GT::SCG_vertex>  vces(n*m);  
  for(i =0; i<n*m; i++)
    vces[i] = add_vertex(g); // add vertex
  std::cout << "Built graph with num vertices " << num_vertices(g) << "\n";

  // build the n copies of Km
  // for the i copy: first (resp.) last vertex has index i*m (resp (i+1)*m-1)
  for(i = 0; i<n; i++)
    build_complete_graph(g , vces, i*m, (i+1)*m-1);
  
  // link the copies to make a path of Kn
  for(i = 0; i<n-1; i++){
    e = (add_edge(vces[(i+1)*m-1], vces[(i+1)*m], g)).first;
    g[e].weight = 1;  
  }
  e = (add_edge(vces[n*m-1], vces[0], g)).first;//loop
  g[e].weight = 1;  

  std::cout << "Built graph with num edges " <<  num_edges(g) << "\n";
}

int main(int argv, char** argc){
  
  // todo add vertices and edges
  SBL::GT::SC_graph_type g;
  build_path_of_complete_graphs(g, 3, 5);
  
  
  // spectral clust
  Spectral_clust sc(g);
  sc.run_k_means(3);
}

