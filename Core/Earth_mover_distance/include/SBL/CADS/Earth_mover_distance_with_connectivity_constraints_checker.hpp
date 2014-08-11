#ifndef T_EARTH_MOVER_DISTANCE_CONNECTIVITY_CONSTRAINTS_CHECKER_H_
#define T_EARTH_MOVER_DISTANCE_CONNECTIVITY_CONSTRAINTS_CHECKER_H_


template<class Graph, class TransportationPlan, class EMDVertexInfoAccessor>
struct T_Earth_mover_distance_with_connectivity_constraints_checker{

  // Graph and associated types
  typedef boost::graph_traits<Graph>                Graph_traits;
  
  typedef typename Graph_traits::vertex_descriptor Vertex;
  typedef typename Graph_traits::vertex_iterator   Vertices_iterator;

 // are the conditions in the input graph violated?, wrt 2 input graphs; one or two...
  bool operator()(const Graph& g_source, const Graph& g_demand, const Transport_plan& tp, int size_components);

};


//i===============================================================================
template<class Graph, class TransportationPlan, class EMDVertexInfoAccessor>
bool T_Earth_mover_distance_with_connectivity_constraints_checker<Graph, TransportationPlan, EMDVertexInfoAccessor>::
operator()(const Graph& g_source, const Graph& g_demand, const Transport_plan& tp, int size_components)
{
  EMDVertexInfoAccessor info_source, info_demand;
  
  this->info_source.init(&g_source);
  this->info_demand.init(&g_demand);

  
  int number_satisfied_constraints = 0;
  int number_constraints = 0;

  Vertex v_s, v_d;
  std::pair<Vertices_iterator, Vertices_iterator> 
    iters_source = boost::vertices(g_source),
    iters_demand = boost::vertices(g_demand);

  for(Vertices_iterator sib = iters_source.first; sib != iters_source.second; sib++){
    v_s = *sib;
    int i = info_source.get_index(v_s);
    // create the subgraph
    Graph subgraph_demand = g_demand.create_subgraph();
    for(Vertices_iterator dib = iters_demand.first; dib != iters_demand.second; dib++){
      v_d = *dib;
      int j = info_demand.get_index(v_d);
      // add node v_d if v_s sends positive flow to v_d
      if(true) {
	add_vertex(v_d, subgraph_demand);
      }
    }
    // v_s sends flow on a connected component of g_demand ?
    // decompose it into connected components: if there is one component, then the connectivity constraint is satisfied for node v_s (non-satisfied otherwise)
    std::vector<int> component(num_vertices(subgraph_demand));
    int number_components = connected_components(g_demand, &component[0]);
    if(number_components == 1) {
      number_satisfied_constraints = number_satisfied_constraints + 1;
    }
    number_constraints = number_constraints + 1;
  }
  
  
  // if we want to check for components (of sources) of size 2
  if(size_components == 2) {
    Vertex v_s_2;
    std::pair<Vertices_iterator, Vertices_iterator> 
      iters_source_2 = boost::vertices(g_source);
    
    for(Vertices_iterator sib = iters_source.first; sib != iters_source.second; sib++){
      v_s = *sib;
      int i = info_source.get_index(v_s);
      for(Vertices_iterator sib_2 = iters_source_2.first; sib_2 != iters_source_2.second; sib_2++){
	v_s_2 = *sib_2;
	int i_2 = info_source.get_index(v_s_2);
	
	 // create the subgraph
	Graph subgraph_demand = g_demand.create_subgraph();

	for(Vertices_iterator dib = iters_demand.first; dib != iters_demand.second; dib++){
	  v_d = *dib;
	  int j = info_demand.get_index(v_d);
	  // add node v_d if v_s and v_s_2 send positive flow to v_d
	  if(true) {
	    add_vertex(v_d, subgraph_demand);
	  }
	}

	// v_s and v_s_2 send flow on a connected component of g_demand ?
	// decompose it into connected components: if there is one component, then the connectivity constraint is satisfied for node v_s (non-satisfied otherwise)
	std::vector<int> component(num_vertices(subgraph_demand));
	int number_components = connected_components(g_demand, &component[0]);
	if(number_components == 1) {
	  number_satisfied_constraints = number_satisfied_constraints + 1;
	}
	number_constraints = number_constraints + 1;
      }
    }
  }
  
  // percentage of satisfied constraints
  double ratio_constraints = (number_satisfied_constraints + 0.0) / (number_constraints + 0.0);
}


#endif
