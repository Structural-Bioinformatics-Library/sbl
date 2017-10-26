#include <SBL/CADS/Solution_computers.hpp>
#include <SBL/IO/Clustering_loader_with_graph.hpp>

// An individual element of a cluster
struct Cluster_element
{
  unsigned m_element_number;
    
  Cluster_element(){};
    
  Cluster_element(unsigned number) : m_element_number(number) {};
    
  unsigned element_number() {return this->m_element_number; };

  unsigned element_number() const {return this->m_element_number; };
    
  template <class Archive>
  void serialize(Archive &ar, const unsigned BOOST_PFTO int version)
  {
    ar & boost::serialization::make_nvp("element", this->m_element_number);
  };

};

// A cluster type
typedef std::vector<Cluster_element>                                      Cluster;

// A clustering
typedef std::vector<Cluster>                                              Clustering;
    
// Property for the vertices of the graph
struct Vertex_property
{
  //cluster associated with the vertex
  Cluster* cluster;

  //index of the cluster (in the given clustering)
  unsigned cluster_index;
    
  //index of the meta cluster
  int meta_index;

  //part of the graph which this vertex belongs to
  unsigned part;
};

// The weights correspond to the size of the cluster intersections
typedef boost::property<boost::edge_weight_t, int>                        Edge_weight_property;
  
//Weighted graph of intersections 
typedef boost::adjacency_list<boost::vecS, 
                              boost::vecS, 
                              boost::undirectedS,
                              Vertex_property,
                              Edge_weight_property>                       Intersection_graph;

typedef SBL::IO::T_Clustering_loader<Intersection_graph, Clustering>      Clustering_loader;

typedef SBL::CADS::T_MST_Solution_computer<Intersection_graph>            MST_Solution_computer;

typedef SBL::CADS::T_RST_Solution_computer<Intersection_graph>            RST_Solution_computer;

typedef typename MST_Solution_computer::Solution_type                     MST_Solution_type;

typedef typename RST_Solution_computer::Solution_type                     RST_Solution_type;

typedef typename MST_Solution_computer::Meta_clusters_iterator            MST_meta_cluster_iterator;

typedef typename MST_Solution_computer::Clusters_iterator                 MST_cluster_iterator;

typedef typename RST_Solution_computer::Meta_clusters_iterator            RST_meta_cluster_iterator;

typedef typename RST_Solution_computer::Clusters_iterator                 RST_cluster_iterator;

int main(int argc, char *argv[])
{

  if (argc != 3)
    {
      std::cout << "Provide two clusterings for comparison!"<< std::endl;
      std::exit(EXIT_FAILURE);
    }

  // load the clusterings and build the graph (done within the loader class)
  Clustering_loader loader;
  loader.add_file_name(argv[1]);
  loader.add_file_name(argv[2]);
  loader.load(true, std::cout);
  Intersection_graph* g = loader.get_graph();

  // Build the MST solution computer and compute a solution
  MST_Solution_type mst_solution; 
  MST_Solution_computer mst(g);
  unsigned mst_score = mst(3, mst_solution);

  // Build the RST solution computer and compute a solution
  RST_Solution_type rst_solutions;
  RST_Solution_computer rst(g);
  unsigned rst_score = rst(3, rst_solutions);

  std::cout << "MST 3-family matching: \nScore: " << mst_score << std::endl ;
  std::cout << "Meta clusters: " << std::endl;

  //Showcase the iterators
  MST_meta_cluster_iterator mm_it;
  MST_cluster_iterator mc_it;
  for(mm_it = mst.meta_clusters_begin(); mm_it != mst.meta_clusters_end(); mm_it++)
    {
      mc_it = mst.clusters_in_meta_cluster_begin(*mm_it);
      std::cout << *mm_it << " <==> {" << *mc_it;
      mc_it++;
      for(; mc_it != mst.clusters_in_meta_cluster_end(*mm_it); mc_it++)
        std::cout << ", " << *mc_it;
      std::cout << "}" << std::endl;
    }

  std::cout << "RST 3-family matching: \nScore: " << rst_score << std::endl;
  std::cout << "Meta clusters: " << std::endl;

  RST_meta_cluster_iterator rm_it;
  RST_cluster_iterator rc_it;
  for(rm_it = rst.meta_clusters_begin(); rm_it != rst.meta_clusters_end(); rm_it++)
    {
      rc_it = rst.clusters_in_meta_cluster_begin(*rm_it);
      std::cout << *rm_it << " <==> {" << *rc_it;
      rc_it++;
      for(; rc_it != rst.clusters_in_meta_cluster_end(*rm_it); rc_it++)
        std::cout << ", " << *rc_it;
      std::cout << "}" << std::endl;
    }

  return 0;
}
