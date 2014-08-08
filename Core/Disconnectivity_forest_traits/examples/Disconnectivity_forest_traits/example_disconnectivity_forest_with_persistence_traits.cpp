#include <SBL/CADS/Disconnectivity_forest_with_persistence_traits.hpp>

typedef SBL::CADS::T_Disconnectivity_forest_with_persistence_traits<int, int> DFT;
typedef DFT::Graph   DF;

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
	  for(DFT::Connected_component_leaves_iterator jt = DFT::connected_component_leaves(i, *it, G).first; jt != DFT::connected_component_leaves(i, *it, G).second; jt++)
	    std::cout << " " << G[*jt].data;
	  std::cout << std::endl;
	}
    }

  return 0;
}
