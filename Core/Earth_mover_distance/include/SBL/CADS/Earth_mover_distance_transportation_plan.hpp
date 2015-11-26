#ifndef _EARTH_MOVER_DISTANCE_TRANSPORTATION_PLAN_H_
#define _EARTH_MOVER_DISTANCE_TRANSPORTATION_PLAN_H_



//i===============================================================================
// Simple class to record statistics
//i===============================================================================
// xfc: fix names Flow_cost_NT key, Flow_cost_NT value_flow, int num_edges
// xfc: record unit cost: key / value_flow???

template<class Flow_cost_NT>
class T_EMD_CC_stat_triple{
  Flow_cost_NT total_cost;
  double percentage_flow;
  unsigned num_edges;

public:
  T_EMD_CC_stat_triple(Flow_cost_NT m, double p, unsigned n):
    total_cost(m), percentage_flow(p), num_edges(n) {}

  template<class Archive>
  void serialize(Archive & ar, const unsigned int version)
    {
      ar & boost::serialization::make_nvp("total_cost", total_cost);
      ar & boost::serialization::make_nvp("percentage_flow", percentage_flow);
      ar & boost::serialization::make_nvp("num_edges", num_edges);
    }

};

//i===============================================================================
// To record a transporation plan: we record for edges along which flow circulates 
// two pieces of information: the flow, and the unit cost
//
// The VertexInfoAccessor gives access to vertices
// The DistanceBetweenVertices computes the distance for a pair of vertices
//i===============================================================================
template<class VertexInfoAccessor, class DistanceBetweenVertices>
class T_Transportation_plan{

public:
  // Description of vertices
  typedef VertexInfoAccessor                               Vertex_info_accessor;
  typedef typename VertexInfoAccessor::Mass_NT             Mass_NT;
  typedef typename VertexInfoAccessor::Index_NT            Index_NT;
  
   typedef typename VertexInfoAccessor::Vertex_descriptor  Vertex_descriptor;
  typedef typename VertexInfoAccessor::Vertex_iterator     Vertex_iterator;
  
  // Distance between vertices of the Transition graph
  typedef  DistanceBetweenVertices                                    Distance_between_vertices;
  typedef typename Distance_between_vertices::Distance_number_type    Flow_cost_NT;

  // Internal types
  typedef std::pair<Vertex_descriptor, Vertex_descriptor>                         Edge_vv;
  typedef std::map<Edge_vv, Flow_cost_NT>                                         Edge_vv_to_flow;
  typedef std::map<Edge_vv, Flow_cost_NT>                                         Edge_vv_to_cost;

  // creating a tuple t: boost::make_tuple(0, 0, 0, 0.78)                      
  // accessing the 0-th value of the tuple t : get<0>(t);
  //typedef boost::tuples::tuple<int, int, Flow_cost_NT>                            Flow_edge_with_indices;
  
  typedef T_EMD_CC_stat_triple<Flow_cost_NT>                                  EMD_CC_stat_triple;

protected:
  // The transportation plan
  
  std::list<EMD_CC_stat_triple> stat_triples;
  Edge_vv_to_flow edge_to_flow;
  Edge_vv_to_cost edge_to_cost;

  
  typedef std::map<Vertex_descriptor, std::list<Vertex_descriptor>* > Outgoing_edges_map;
  Outgoing_edges_map omap;

public:
  T_Transportation_plan() {}

  // xfc todo: destructor
  ~T_Transportation_plan() {
    typename Outgoing_edges_map::iterator itb = omap.begin(), ite = omap.end();
  }

  Edge_vv_to_flow& get_edge_to_flow_map() {return edge_to_flow;}
  Edge_vv_to_cost& get_edge_to_cost_map() {return edge_to_cost;}

  const Edge_vv_to_flow& get_edge_to_flow_map() const {return edge_to_flow;}
  const Edge_vv_to_cost& get_edge_to_cost_map() const {return edge_to_cost;}
  
  // Record info for eges: either create the entry or update it
  void record_for_edge(Vertex_descriptor u, Vertex_descriptor v, Flow_cost_NT flow, Flow_cost_NT cost){
    
    // check whether the edge is present
    typename Edge_vv_to_flow::iterator itf = edge_to_flow.find ( std::make_pair(u, v) );
    
    if (itf == edge_to_flow.end()){
      edge_to_flow.insert( std::make_pair( std::make_pair(u,v), flow ) );
      edge_to_cost.insert( std::make_pair( std::make_pair(u,v), cost ) );
    } else{
      edge_to_flow[ std::make_pair(u,v) ] = flow;
      edge_to_cost[ std::make_pair(u,v) ] = cost;
    }

    // record this edge in omap
    typename Outgoing_edges_map::iterator oit = omap.find(u);
    std::list<Vertex_descriptor>* l = NULL;
    if (oit == omap.end()){
      l = new std::list<Vertex_descriptor>;
      omap.insert( std::make_pair(u, l) );
    }
    else l = (*oit).second;
    // record 
    l->push_back(v);
  }

  void dump_target_vertices(std::ostream& out) const{
    typename Outgoing_edges_map::const_iterator itb = omap.begin(), ite = omap.end();
    for(; itb != ite; itb++){
      Vertex_descriptor u = (*itb).first;
      std::list<Vertex_descriptor>* pl = (*itb).second;
      out << "Targets for " << u << " : ";
      std::copy (pl->begin(), pl->end(), std::ostream_iterator<int>(out," "));
      out << "\n";
    }
  }

  bool get_target_vertices(Vertex_descriptor u, std::list<Vertex_descriptor>*& l){
    typename Outgoing_edges_map::iterator oit = omap.find(u);
    if (oit == omap.end()) return false;

    l = (*oit).second;
    return true;
  }

  void record_triple( Flow_cost_NT key, Flow_cost_NT value_flow, int num_edges){
      stat_triples.push_back( EMD_CC_stat_triple(key, value_flow, num_edges) );
  }
  
  std::list<EMD_CC_stat_triple>& get_stat_triples() {return stat_triples;}

  void dump(std::ostream& out) const;
};


template<class VertexInfoAccessor, class DistanceBetweenVertices>
void T_Transportation_plan< VertexInfoAccessor,DistanceBetweenVertices>::dump(std::ostream& out) const{
  typename Edge_vv_to_flow::const_iterator itb = edge_to_flow.begin(), ite = edge_to_flow.end();

  for(; itb != ite; itb++){
    Edge_vv e = (*itb).first;
    out << boost::format("Cost of flow along edge: %d %d %f\n") % e.first % e.second % (*itb).second;
  
  }
  
}


#endif
