#include <SBL/CADS/Disconnectivity_forest_with_persistence_traits.hpp>
#include <SBL/IO/Disconnectivity_forest_embedder.hpp>
#include <SBL/IO/Disconnectivity_forest_drawer_eps.hpp>
#include <fstream>

typedef SBL::CADS::T_Disconnectivity_forest_with_persistence_traits<double, int> DFT;
typedef DFT::Graph   DF;

typedef SBL::IO::T_Disconnectivity_forest_embedder<DFT> Embedder;
typedef SBL::IO::T_Disconnectivity_forest_drawer_eps<DFT, Embedder> Drawer;

int main(int argc, char**argv)
{
  DF G;

  if(argc == 1)
    return 0;

  std::ifstream in(argv[1]);
  std::multimap<double, std::pair<int, int> > sorted_edges;
  while(!in.eof())
    {
      int x, y;
      double date;
      if(in.eof()) continue;
      in >> x;
      if(in.eof()) continue;
      in >> y;
      if(in.eof()) continue;
      in >> date;
      if(in.eof()) continue;
      sorted_edges.insert(std::make_pair(date, std::make_pair(x, y)));
    }
  in.close();

  std::cout << "number of input edges: " << sorted_edges.size() << std::endl;

  std::map<int, DFT::Vertex> map;
  for(std::multimap<double, std::pair<int, int> >::reverse_iterator it = sorted_edges.rbegin(); it != sorted_edges.rend(); it++)
    //for(std::multimap<double, std::pair<int, int> >::iterator it = sorted_edges.begin(); it != sorted_edges.end(); it++)
    {
      int x = (*it).second.first;
      int y = (*it).second.second;
      double date = (*it).first;
      DFT::Vertex u, v;
      if(map.find(x) == map.end())
	u = map.insert(std::make_pair(x, DFT::add_new_leaf(x, date, G))).first->second;
      else
	u = map[x];
      if(map.find(y) == map.end())
	v = map.insert(std::make_pair(y, DFT::add_new_leaf(y, date, G))).first->second;
      else
	v = map[y];
      DFT::connect_leaves_if_necessary(u, v, date, G);
    }

  if(argc > 2)
    DFT::set_persistence_threshold(atof(argv[2]), G);

  std::cout << "number of persistent connected components: " << std::distance(DFT::leaves(G).first, DFT::leaves(G).second) << std::endl;
  if(argc > 3)
    {
      std::cout << "number of connected components at " << atof(argv[3]) << ": " << DFT::get_number_of_connected_components(atof(argv[3]), G) << std::endl;
      std::cout << "sizes of connected components at " << atof(argv[3]) << ": ";
      std::multiset<unsigned> sizes;
      for(DFT::Anchors_iterator it = DFT::anchors(atof(argv[3]), G).first; it != DFT::anchors(atof(argv[3]), G).second; it++)
	sizes.insert(std::distance(DFT::connected_component(atof(argv[3]), *it, G).first,
				   DFT::connected_component(atof(argv[3]), *it, G).second));
      std::ostream_iterator<unsigned> oi(std::cout , " ");
      std::copy(sizes.rbegin(), sizes.rend(), oi);
      std::cout << std::endl;
      std::ofstream out("connected_components.txt");
      for(DFT::Anchors_iterator it = DFT::anchors(atof(argv[3]), G).first; it != DFT::anchors(atof(argv[3]), G).second; it++)
	{
	  for(DFT::Connected_component_iterator jt = DFT::connected_component(atof(argv[3]), *it, G).first; jt != DFT::connected_component(atof(argv[3]), *it, G).second; jt++)
	    out << " " << DFT::get_data(*jt, G);
	  out << std::endl;
	}
      out.close();
    }

  std::ofstream out("disconnectivity_forest.eps");
  Embedder embedder(G);
  Drawer   drawer(embedder, out);
  for(DFT::Internal_vertices_iterator it = DFT::internal_vertices(G).first; it != DFT::internal_vertices(G).second; it++)
    {
      std::vector<DFT::Vertex> vertices;
      DFT::incident_vertices(*it, G, std::back_inserter(vertices));
      for(unsigned i = 0; i < vertices.size(); i++)
	drawer(*it, vertices[i], G);
    }
      
  out.close();
      
  
  return 0;
}
