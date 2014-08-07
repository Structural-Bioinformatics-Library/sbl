#include <SBL/CADS/Disconnectivity_forest_with_persistence_traits.hpp>

typedef SBL::CADS::T_Disconnectivity_forest_with_persistence_traits<int> DFT;
typedef DFT::Graph   DF;

int main()
{
  DF G;
  DFT::Leaf u4 = DFT::add_new_leaf(0, G);
  DFT::Leaf u2 = DFT::add_new_leaf(1, G);
  DFT::Leaf u3 = DFT::add_new_leaf(3, G);
  DFT::Leaf u0 = DFT::add_new_leaf(4, G);
  DFT::Leaf u1 = DFT::add_new_leaf(4, G);
  DFT::Connexion w = DFT::connect_leaves(u, v, 2, G).first;
  DFT::leaves_begin(G);
  DFT::connexions_begin(G);

  return 0;
}
