#include <SBL/CADS/Disconnectivity_forest_with_persistence_traits.hpp>
#include <SBL/IO/Disconnectivity_forest_embedder.hpp>
#include <SBL/IO/Disconnectivity_forest_drawer_eps.hpp>

typedef SBL::CADS::T_Disconnectivity_forest_with_persistence_traits<int, int> DFT;
typedef DFT::Graph   DF;

typedef SBL::IO::T_Disconnectivity_forest_embedder<DF> Embedder;
typedef SBL::IO::T_Disconnectivity_forest_drawer_eps<Embedder> Drawer;

int main()
{
  DF G;
  DFT::Leaf u4 = DFT::add_new_leaf(4, 0, G);
  DFT::Leaf u2 = DFT::add_new_leaf(2, 1, G);
  DFT::Leaf u3 = DFT::add_new_leaf(3, 3, G);
  DFT::Leaf u0 = DFT::add_new_leaf(0, 4, G);
  DFT::Leaf u1 = DFT::add_new_leaf(1, 4, G);
  DFT::Internal_vertex u23 = DFT::connect_leaves(u2, u3, 4, G).first;
  DFT::Internal_vertex u34 = DFT::connect_leaves(u3, u4, 5, G).first;
  DFT::Internal_vertex u12 = DFT::connect_leaves(u1, u2, 5, G).first;
  DFT::Internal_vertex u01 = DFT::connect_leaves(u0, u1, 6, G).first;


  std::cout << "number of leaves: " << std::distance(DFT::leaves(G).first, DFT::leaves(G).second) << std::endl;
  std::cout << "number of internal vertices: " << std::distance(DFT::internal_vertices(G).first, DFT::internal_vertices(G).second) << std::endl;
  for(unsigned i = 0; i < 8; i++)
    {
      std::cout << "number of connected components at " << i << ": " << DFT::get_number_of_connected_components(i, G) << std::endl;
      for(DFT::Anchors_iterator it = DFT::anchors(i, G).first; it != DFT::anchors(i, G).second; it++)
	{
	  std::cout << "connected component:";
	  for(DFT::Connected_component_iterator jt = DFT::connected_component(i, *it, G).first; jt != DFT::connected_component(i, *it, G).second; jt++)
	    std::cout << " " << G[*jt].data;
	  std::cout << std::endl;
	}
    }

  Embedder embedder(G);
  Drawer   drawer(embedder, 7, std::cerr);
  for(DFT::Internal_vertices_iterator it = DFT::internal_vertices(G).first; it != DFT::internal_vertices(G).second; it++)
    for(DFT::Incident_vertices_iterator jt = DFT::incident_vertices(*it, G).first; jt != DFT::incident_vertices(*it, G).second; jt++)
      drawer(*it, *jt, G);
      
  
  return 0;
}
