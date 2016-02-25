#ifndef _NEAREAST_NEIGHBOUR_GRAPH_HPP_
#define _NEAREAST_NEIGHBOUR_GRAPH_HPP_

/**
\file Nearest_neighbours_graph.hpp
\brief This file defines two classes, namely T_NN_graph_traits
and T_Nearest_neighbour_graph
*/

#include<boost/graph/adjacency_list.hpp>
#include<boost/graph/subgraph.hpp>
#include <boost/progress.hpp>
#include <boost/serialization/nvp.hpp>

template <class SampleRep>
class T_NN_graph_traits{


public:
  // typedef DistanceType Distance_type;

    struct EdgePropertiesBase{
      bool flow_tag;
      EdgePropertiesBase():flow_tag(false){}

      EdgePropertiesBase(const EdgePropertiesBase& ep):flow_tag(ep.flow_tag){}

      //Serialization
      
    public:

      friend class access;
      
      template<class Archive>
      void serialize(Archive& ar, const unsigned version)
      {
	ar & boost::serialization::make_nvp("flow_tag", flow_tag);
      }

    };

  // Adding a weight on edges using the edge_weight_t property
    typedef boost::property<boost::edge_weight_t, double, EdgePropertiesBase>                                   Edge_weight_property;

  // Adding a supplemental index for subgraph boost library
    typedef boost::property<boost::edge_name_t, int, Edge_weight_property>                                      Edge_name_property;

  // Adding a supplemental index for subgraph boost library
  typedef boost::property<boost::edge_index_t, double, Edge_name_property>                                      Edge_property;
 
  typedef SampleRep                                                                                      Sample_rep;

  typedef Sample_rep*                                                                                    Sample_rep_ptr;
  
  typedef std::vector<Sample_rep_ptr>                                                                    Sample_rep_ptr_vector;

    
  // Add the ELSample info using the vertex_name_t property


  struct VertexProperties{                                
    Sample_rep_ptr sample;
    VertexProperties():sample(NULL){}

    VertexProperties(const VertexProperties& vp):sample(vp.sample){}
      
  public:

    friend class access;
    template<class Archive> 
    void serialize(Archive& ar, const unsigned version)
    {
      ar & boost::serialization::make_nvp("sample", sample);
    }

    };
  // Graph type
  typedef boost::adjacency_list<boost::vecS, boost::vecS, boost::undirectedS, VertexProperties,Edge_property>                        Graph_base;
  
  typedef boost::subgraph<Graph_base>                                                                           Graph;

  typedef boost::graph_traits<Graph>                                                                            Traits;

  typedef typename Traits::vertex_descriptor                                                             Vertex;

  typedef typename Traits::edge_descriptor                                                               Edge;

  typedef typename std::list<Vertex>                                                                     Vertex_list;

  typedef typename Vertex_list::const_iterator                                                           Vertex_list_const_iterator;

  typedef typename boost::property_map<Graph_base, boost::edge_weight_t>::type                                         Edge_property_map;

  typedef typename Traits::vertex_iterator                                                               Vertex_iterator;

  typedef typename Traits::adjacency_iterator                                                            Adjacency_iterator;

  typedef typename Traits::edge_iterator                                                                 Edge_iterator;

  typedef typename Traits::out_edge_iterator                                                             Out_edge_iterator;



  
};


template <class NNGraphTraits>
class T_Nearest_neighbour_builder{


public:

  typedef NNGraphTraits                                                  NNG_traits;

  // typedef typename NNG_traits::Distance_type                             Distance_type;

  typedef typename NNG_traits::Graph                                     NN_graph;

  typedef typename NNG_traits::Vertex                                    NNG_vertex;

  typedef typename NNG_traits::Edge                                      NNG_edge;

  typedef typename NNG_traits::Vertex_iterator                           NNG_vertex_iterator;

  typedef typename NNG_traits::Adjacency_iterator                        NNG_adjacency_iterator;

  typedef typename NNG_traits::Edge_iterator                             NNG_edge_iterator;

  typedef typename NNG_traits::Out_edge_iterator                         NNG_out_edge_iterator;

  typedef typename NNG_traits::Sample_rep                                Sample_rep;

  typedef typename NNG_traits::Sample_rep_ptr                            Sample_rep_ptr;

  typedef typename NNG_traits::Sample_rep_ptr_vector                     Sample_rep_ptr_vector;


protected:

  Sample_rep_ptr_vector*   m_sample_container;
  
  

public:

  template<class AlgoType, class DistanceType>
  void operator()(NN_graph& nn_graph,Sample_rep_ptr_vector&  sample_container, AlgoType& algo){
    m_sample_container = &sample_container;
    this->template create_NNG<AlgoType, DistanceType>(nn_graph, algo);
  }

private:

  template<class AlgoType, class DistanceType>
  void create_NNG(NN_graph& nn_graph, AlgoType& algo){
    // add the vertices in nng
    create_NNG_vertices(nn_graph);
    
    // instantiate the algo
    // AlgoType algo(m_sample_container->begin(),m_sample_container->end(),DistanceType());
    algo.insert(boost::vertices(nn_graph).first, boost::vertices(nn_graph).second);
    algo.reset();
    // add the edges in the nng
    create_NNG_edges<AlgoType, DistanceType>(algo, nn_graph);

    std::vector<int> component(num_vertices(nn_graph));
    int num = connected_components(nn_graph, &component[0]);
    std::cout << "----Number of connected components in the nn graph: " << num << std::endl;

  }

  void create_NNG_vertices(NN_graph& nn_graph)
  {
    typename  Sample_rep_ptr_vector::const_iterator itb = m_sample_container->begin(), ite = m_sample_container->end();
    for(; itb != ite; itb++){
      
      Sample_rep_ptr sample = *itb;
      
      // store it in the graph
      NNG_vertex v = boost::add_vertex(nn_graph);

      nn_graph[v].sample = sample;
    }
  }

  bool is_edge(NNG_vertex u, NNG_vertex v, NN_graph& nn_graph){

     return (boost::edge(u, v, nn_graph).second || boost::edge(v, u, nn_graph).second);

   }

  template<class AlgoType, class DistanceType>
  void create_NNG_edges(AlgoType& nng_algo, NN_graph& nn_graph)
  {
  
  // iterate over the vertices in NNG
  NNG_vertex_iterator vib,vie;

  tie(vib,vie) = boost::vertices(nn_graph);
  std::cout<<"++Computing the neighborhood graph: "<<std::endl;

  boost::progress_display show_progress(boost::num_vertices(nn_graph));
  for (; vib != vie; vib++){
    ++show_progress;

    NNG_vertex u = *vib;
    Sample_rep_ptr sample = nn_graph[u].sample;
    
    //get the neighbours of a sample
    std::vector<NNG_vertex> neighbours;
    //index of sample is the same than index of its representation in the algo
    nng_algo(u, std::back_inserter(neighbours));
   

      //create the edges 
    for (unsigned i=0; i < neighbours.size(); i++){
      //add the edge

      if (is_edge(u, neighbours[i], nn_graph)) continue;
      NNG_edge e = (boost::add_edge(u, neighbours[i], nn_graph)).first;
      boost::get(boost::edge_weight, nn_graph)[e]= nng_algo.get_distance(u, neighbours[i]);

    } //end iterate neighbours
    
  }//end iterate samples
  std::cout<<"--Computed neighbourhood graph"<<std::endl;

  

} 
public:
  void dump_histogram_of_distances(std::ostream& out, NN_graph& nn_graph){
    
    NNG_vertex_iterator vib = boost::vertices(nn_graph).first, vie = boost::vertices(nn_graph).second;
    for( ; vib != vie; ++vib){

      NNG_adjacency_iterator nib, nie;
      tie(nib, nie) = boost::adjacent_vertices(*vib, nn_graph);
      
          for( ; nib != nie; ++nib){
	    NNG_edge e = boost::edge(*vib,*nib,nn_graph).first;
	    if (*vib < *nib)   out<< boost::get(boost::edge_weight, nn_graph,e)<<std::endl;
	    
	  }
    
    }
  }
  
};
  
#endif
