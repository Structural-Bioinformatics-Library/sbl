#ifndef  _EARTH_MOVER_DISTANCE_WITH_CONNECTIVITY_CONSTRAINTS_H_
#define  _EARTH_MOVER_DISTANCE_WITH_CONNECTIVITY_CONSTRAINTS_H_

// From the Standard Template Library
#include <list>
#include <vector>
#include <string>
#include <numeric> // accumulate
#include <algorithm> // std::min and std::max

// From the Boost Graph Library
#include <boost/format.hpp>
#include <boost/regex.hpp>
#include <boost/format.hpp>

#include <fstream> 
#include <iostream>

#include <boost/graph/adjacency_list.hpp>
#include <boost/graph/graph_traits.hpp>

#include <boost/archive/xml_oarchive.hpp>
#include <boost/archive/xml_iarchive.hpp>
#include <boost/graph/adj_list_serialize.hpp>

#include "Earth_mover_distance_transportation_plan.hpp"

using namespace std;

//i===============================================================================
// IO 
//i===============================================================================

template<class Graph_type>
void load_graph_archive(std::string ifname,  Graph_type& g)
{
  std::ifstream in(ifname.c_str());
  boost::archive::xml_iarchive* xml_in = new boost::archive::xml_iarchive(in);

  *xml_in >> boost::serialization::make_nvp("graph", g);
  delete xml_in;
  in.close();
}


template<class Graph_type>
void dump_graph_archive(Graph_type& g, std::string ofname)
{
  std::ofstream out(ofname.c_str());
  boost::archive::xml_oarchive* xml_out = new boost::archive::xml_oarchive(out);

  *xml_out << boost::serialization::make_nvp("graph", g);
  delete xml_out;
  out.close();
}


//i===============================================================================
// Rep: rep. for a source or a sink
// cost: functor computing the unit cost asssociated with a pair (source, sink)
//i===============================================================================
//todo: remove these: should be initiazed from the constructor

enum Algorithm_type { AT_regular, AT_star};
enum Edge_selection_strategy {ESS_min_cost, ESS_first_found};
enum Recursion_mode {RM_coarse, RM_refined};

  // Local types
  // This type defines the machinery to access the mass / static_mass / index of all vertices of input graphs


//i===============================================================================
// 
//i===============================================================================
template<class Graph, class DistanceBetweenVertices, class EMDVertexInfoAccessor>
class T_Earth_mover_distance_with_connectivity_constraints{
public:
  
  // Graph and associated types

  typedef boost::graph_traits<Graph>                                          Graph_traits;
  
  typedef typename Graph_traits::vertex_descriptor Vertex;
  typedef typename Graph_traits::vertex_iterator   Vertices_iterator;
  typedef typename Graph_traits::adjacency_iterator Adjacent_vertices_iterator;
  
  // Distance between vertices of the Graph
  typedef  DistanceBetweenVertices                                    Distance_between_vertices;
  typedef typename Distance_between_vertices::Distance_number_type    Flow_cost_NT;

public:

  typedef T_Transportation_plan<EMDVertexInfoAccessor, DistanceBetweenVertices>  Transportation_plan;
  typedef typename Transportation_plan::EMD_CC_stat_triple                          EMD_CC_stat_triple;

// The graph type, whose nodes correspond to the sources and sinks
protected:

  // typedef std::pair<int, int> Edge;
  // one row: one vertex of g_source; one colum: one vertex from g_demand
  typedef vector< vector<double> > Flows_matrix_type;
  typedef vector< vector<Flow_cost_NT> > Costs_matrix_type;
  typedef vector< vector<bool> >  Booleans_matrix_type;

  Algorithm_type algorithm_type;
  Edge_selection_strategy edge_selection_strategy;
  Recursion_mode recursion_mode;
  
  std::string fname_source, fname_demand;
  Graph& g_source, &g_demand; // graphs: production and demand
  EMDVertexInfoAccessor info_source, info_demand;
  
  // todo: keep here attributes passed acrosss functions; if not, declare as local
  double total_prod, total_demand;
  Flows_matrix_type flows;
  vector<double> sigmas;
  Booleans_matrix_type booleans;
  Costs_matrix_type costs;
  double sommeDemandesFinalTheorique;
  double sommeDemandes;
  Vertex sommetSource;
  Vertex sommetDemande;
  Flow_cost_NT borneCoutMax;
  int indiceSource; // record at each step the index of the candidate source
  int indiceDemande; // record at each step the index of the candidate demand
  int numberActiveEdges;
  std::map<double,double> Max_cost_to_percentage_map; // 1: max cost; % of associated flow
  std::map<double,double> Total_cost_to_percentage_map; // 1: total cost; % of associated flow
  std::map<double,int> Total_cost_to_num_of_edges_map; // 1: total cost; number of associated edges

  double sum_values_on_vertices(Graph& g, EMDVertexInfoAccessor& accessor); // internal function
  
  // The result
  Transportation_plan tplan;

public:
#warning ("TD. new graph created but not deleted, waiting a cleaner solution")
  T_Earth_mover_distance_with_connectivity_constraints()
    : g_source(* new Graph()), g_demand(* new Graph()) {
    algorithm_type = AT_regular;
    edge_selection_strategy = ESS_min_cost;
    recursion_mode = RM_refined;
  }
  T_Earth_mover_distance_with_connectivity_constraints(Graph& source, Graph& demand)
    : g_source(source), g_demand(demand) {
    algorithm_type = AT_regular;
    edge_selection_strategy = ESS_min_cost;
    recursion_mode = RM_refined;
  }
  
  Graph& get_graph_source() {return g_source;}
  Graph& get_graph_demand() {return g_demand;}
  Transportation_plan& get_transportation_plan() {return tplan;}
  
  // next edge which will receive flow
  void greedy_edge_selection_min_cost();
  void greedy_edge_selection_first_found();
  void updateBoolean_for_candidate_edges();
  void updateBooleanStar_for_candidate_edges();
  //void init_static_masses();
  void init_graph_related_DS(std::ostream& out, unsigned verbose = true);
  void compute_flow_unit_costs();
  void initialize_internal_machinery();
  //void run_greedy_main(bool star, int edge_selection_version);
  void run_greedy_main(Algorithm_type algo_type, Edge_selection_strategy est, Recursion_mode rec_mode, std::ostream& out = std::cout, unsigned verbose = true);
  //void _run_greedy(bool star, int edge_selection_version, Flow_cost_NT cout_inf, Flow_cost_NT cout_sup);
  //void _run_greedy(Algorithm_type algo_type, Edge_selection_strategy est, Flow_cost_NT cout_inf, Flow_cost_NT cout_sup);
  void _run_greedy(Flow_cost_NT cout_inf, Flow_cost_NT cout_sup);

  void load_source_graph(std::string ifname) {load_graph_archive(ifname, g_source);}
  void load_demand_graph(std::string ifname) {load_graph_archive(ifname, g_demand);}

  void set_fname_source(std::string fname) {fname_source = fname;}
  void set_fname_demand(std::string fname) {fname_demand = fname;}

  void dump_source_graph(std::string ofname) {dump_graph_archive(g_source, ofname);}
  void dump_demand_graph(std::string ofname) {dump_graph_archive(g_demand, ofname);}
  
  void dump_transportation_plan(std::ostream& out) {tplan.dump(out);}//xfc: serialize too
  
  // class serialization
  template<class Archive>
  void serialize(Archive & ar, const unsigned int version)
    {
      int num_vces_s = num_vertices(g_source);
      int num_vces_d = num_vertices(g_demand);
      ar & boost::serialization::make_nvp("num-vertices", num_vces_s);
      ar & boost::serialization::make_nvp("num-vertices", num_vces_d);

      ar & boost::serialization::make_nvp("fname-source", fname_source);
      ar & boost::serialization::make_nvp("fname-demand", fname_demand);
      
      std::list<EMD_CC_stat_triple>  stat_triples = tplan.get_stat_triples();
      ar & boost::serialization::make_nvp("stat-triples", stat_triples);

    }

};


// next edge which will receive flow
template<class Graph, class DistanceBetweenVertices, class EMDVertexInfoAccessor>
void T_Earth_mover_distance_with_connectivity_constraints<Graph,DistanceBetweenVertices, EMDVertexInfoAccessor>::
greedy_edge_selection_min_cost()
{
  int auMoinsUnCandidat = 0;
  indiceSource = -1;
  indiceDemande = -1;
  Flow_cost_NT coutCourant = borneCoutMax;
  Vertex v_s, v_d;
  std::pair<Vertices_iterator, Vertices_iterator>
    iters_source = boost::vertices(g_source);
  for(Vertices_iterator it_s = iters_source.first; it_s != iters_source.second; it_s++){
    v_s = *it_s;
    //int i = g_source[v_s].get_index();
    int i = info_source.get_index(v_s);
    std::pair<Vertices_iterator, Vertices_iterator>
      iters_demand = boost::vertices(g_demand);
    for(Vertices_iterator it_d = iters_demand.first; it_d != iters_demand.second; it_d++){
      v_d = *it_d;
      // int j = g_demand[v_d].get_index();
      int j = info_demand.get_index(v_d);
      if(booleans[i][j] == 1 && costs[i][j] < coutCourant &&
	 info_source.get_mass(v_s)>0 && // g_source[v_s].get_mass() > 0 && 
	 info_demand.get_mass(v_d)>0 ){  //g_demand[v_d].get_mass() > 0){
	auMoinsUnCandidat = 1;
	indiceSource = i;
	indiceDemande = j;
	sommetSource = v_s;
	sommetDemande = v_d;
	coutCourant = costs[i][j];
      }
    }
  }
  if(auMoinsUnCandidat == 0) {
    sommeDemandes = 0.0;
  }
}





// next edge which will receive flow
template<class Graph, class DistanceBetweenVertices, class EMDVertexInfoAccessor>
void T_Earth_mover_distance_with_connectivity_constraints<Graph,DistanceBetweenVertices, EMDVertexInfoAccessor>::
greedy_edge_selection_first_found()
{
  int auMoinsUnCandidat = 0;
  indiceSource = -1;
  indiceDemande = -1;
  Flow_cost_NT coutCourant = borneCoutMax;
  Vertex v_s, v_d;
  std::pair<Vertices_iterator, Vertices_iterator>
    iters_source = boost::vertices(g_source);
  for(Vertices_iterator it_s = iters_source.first; it_s != iters_source.second && auMoinsUnCandidat == 0 ; it_s++){
    v_s = *it_s;
    //int i = g_source[v_s].get_index();
    int i = info_source.get_index(v_s);
    std::pair<Vertices_iterator, Vertices_iterator>
      iters_demand = boost::vertices(g_demand);
    for(Vertices_iterator it_d = iters_demand.first; it_d != iters_demand.second && auMoinsUnCandidat == 0 ; it_d++){
      v_d = *it_d;
      //int j = g_demand[v_d].get_index();
      int j = info_demand.get_index(v_d);
      if(booleans[i][j] == 1 && costs[i][j] < coutCourant && 
	 info_source.get_mass(v_s)>0 && // g_source[v_s].get_mass() > 0 && 
	 info_demand.get_mass(v_d)>0){  //g_demand[v_d].get_mass() > 0){
	
	auMoinsUnCandidat = 1;
	indiceSource = i;
	indiceDemande = j;
	sommetSource = v_s;
	sommetDemande = v_d;
	coutCourant = costs[i][j];
      }
    }
  }
  if(auMoinsUnCandidat == 0) {
    sommeDemandes = 0.0;
  }
}




template<class Graph, class DistanceBetweenVertices, class EMDVertexInfoAccessor>
void T_Earth_mover_distance_with_connectivity_constraints<Graph,DistanceBetweenVertices, EMDVertexInfoAccessor>::updateBooleanStar_for_candidate_edges()
{
  Vertex v_s, v_d;
  std::pair<Vertices_iterator, Vertices_iterator> iters_source = boost::vertices(g_source);
  for(Vertices_iterator it_s = iters_source.first; it_s != iters_source.second; it_s++){
    v_s = *it_s;
    //int i = g_source[v_s].get_index();
    int i = info_source.get_index(v_s);
    std::pair<Vertices_iterator, Vertices_iterator>
      iters_demand = boost::vertices(g_demand);
    for(Vertices_iterator it_d  = iters_demand.first; it_d != iters_demand.second; it_d++) {
      v_d = *it_d;
      //int j = g_demand[v_d].get_index();
      // if(g_source[v_s].get_mass() != g_source[v_s].get_mass_static() && 
      // 	 g_demand[v_d].get_mass() != g_demand[v_d].get_mass_static()) {
      int j = info_demand.get_index(v_d);
      if(info_source.get_mass(v_s) != info_source.get_mass_static(v_s) && 
	 info_demand.get_mass(v_d) != info_demand.get_mass_static(v_d)) {


	booleans[i][j] = 0;
      }
    }
  }
}





template<class Graph, class DistanceBetweenVertices, class EMDVertexInfoAccessor>
void T_Earth_mover_distance_with_connectivity_constraints<Graph,DistanceBetweenVertices, EMDVertexInfoAccessor>::updateBoolean_for_candidate_edges()
{
  Vertex v_s, v_d, v_ss, v_dd;
  if(sigmas[indiceSource] - flows[indiceSource][indiceDemande] == 0) {
    std::pair<Vertices_iterator, Vertices_iterator>
      iters_demand = boost::vertices(g_demand);
    for(Vertices_iterator it_d = iters_demand.first; it_d != iters_demand.second; it_d++) {
      v_d = *it_d;
      //int j = g_demand[v_d].get_index();
      int j = info_demand.get_index(v_d);
      booleans[indiceSource][j] = 0;
    }
    std::pair<Adjacent_vertices_iterator, Adjacent_vertices_iterator>
      iters_voisins_demand = boost::adjacent_vertices(sommetDemande, g_demand);
    for(Adjacent_vertices_iterator it_vd = iters_voisins_demand.first; it_vd != iters_voisins_demand.second; it_vd++){
      v_d = *it_vd;
      //int j = g_demand[v_d].get_index();
      int j = info_demand.get_index(v_d);
      booleans[indiceSource][j] = 1;
    }
    std::pair<Adjacent_vertices_iterator, Adjacent_vertices_iterator>
      iters_voisins_source = boost::adjacent_vertices(sommetSource, g_source);
    for(Adjacent_vertices_iterator it_vs = iters_voisins_source.first; it_vs != iters_voisins_source.second; it_vs++){
      v_s = *it_vs;
      //int i = g_source[v_s].get_index();
      int i = info_source.get_index(v_s);
      if(sigmas[i] == 0) {
	std::pair<Vertices_iterator, Vertices_iterator>
	  iters_demand_2 = boost::vertices(g_demand);
	for(Vertices_iterator it_d_2 = iters_demand_2.first; it_d_2 != iters_demand_2.second; it_d_2++) {
	  v_d = *it_d_2;
	  //int j = g_demand[v_d].get_index();
	  int j = info_demand.get_index(v_d);
	  bool pasVoisinDeSommetDemande = true;
	  std::pair<Adjacent_vertices_iterator, Adjacent_vertices_iterator>
	    iters_voisins_demand_2 = boost::adjacent_vertices(sommetDemande, g_demand);
	  for(Adjacent_vertices_iterator it_vd_2 = iters_voisins_demand_2.first; it_vd_2 != iters_voisins_demand_2.second; it_vd_2++){
	      v_dd = *it_vd_2;
	      //int jj = g_demand[v_dd].get_index();
	      int jj = info_demand.get_index(v_dd);
	      if(j == jj) {
		pasVoisinDeSommetDemande = false;
	      }
	    }
	  if(j == indiceDemande) {
	      pasVoisinDeSommetDemande = false;
	  }
	  if(pasVoisinDeSommetDemande) {
	    booleans[i][j] = 0;
	  }
	}
      }
    }
  } else {
    std::pair<Adjacent_vertices_iterator, Adjacent_vertices_iterator>
      iters_voisins_demand_3 = boost::adjacent_vertices(sommetDemande, g_demand);
    for(Adjacent_vertices_iterator it_vd_3 = iters_voisins_demand_3.first; it_vd_3 != iters_voisins_demand_3.second; it_vd_3++) {
      v_d = *it_vd_3;
      //int j = g_demand[v_d].get_index();
      int j = info_demand.get_index(v_d);
      booleans[indiceSource][j] = 1;
    }
      //bool pasVoisinDeSommetDemande = true;
      //std::pair<Adjacent_vertices_iterator, Adjacent_vertices_iterator>
      //	iters_voisins_demand_3 = boost::adjacent_vertices(sommetDemande, g_demand);
      //for(Adjacent_vertices_iterator it_vd_3 = iters_voisins_demand_3.first; it_vd_3 != iters_voisins_demand_3.second; it_vd_3++){
      //v_dd = *it_vd_3;
      //int jj = g_demand[v_dd].get_index();
      //if(j == jj) {
      //  pasVoisinDeSommetDemande = false;
      //	}
      //}
      //if(j == indiceDemande) {
      //	pasVoisinDeSommetDemande = false;
      //}
      //if(pasVoisinDeSommetDemande) {
      //	booleans[indiceSource][j] = 1;
      //}
      //}
    std::pair<Adjacent_vertices_iterator, Adjacent_vertices_iterator>
      iters_voisins_source_2 = boost::adjacent_vertices(sommetSource, g_source);
    for(Adjacent_vertices_iterator it_vs_2 = iters_voisins_source_2.first; it_vs_2 != iters_voisins_source_2.second; it_vs_2++){
      v_s = *it_vs_2;
      //int i = g_source[v_s].get_index();
      int i = info_source.get_index(v_s);
      if(sigmas[i] == 0) {
	std::pair<Adjacent_vertices_iterator, Adjacent_vertices_iterator>
	  iters_voisins_demand_4 = boost::adjacent_vertices(sommetDemande, g_demand);
	for(Adjacent_vertices_iterator it_vd_4 = iters_voisins_demand_4.first; it_vd_4 != iters_voisins_demand_4.second; it_vd_4++){
	  v_d = *it_vd_4;
	  //int j = g_demand[v_d].get_index();
	  int j = info_demand.get_index(v_d);
	  if(booleans[i][j] == 0) {
	    booleans[i][j] = 1;
	    std::pair<Adjacent_vertices_iterator, Adjacent_vertices_iterator>
	      iters_voisins_source_3 = boost::adjacent_vertices(v_s, g_source);
	    for(Adjacent_vertices_iterator it_vs_3 = iters_voisins_source_3.first; it_vs_3 != iters_voisins_source_3.second; it_vs_3++){
	      v_ss = *it_vs_3;
	      //int k = g_source[v_ss].get_index();
	      int k = info_source.get_index(v_ss);
	      if(sigmas[k] > 0 && booleans[k][j] == 0) {
		booleans[i][j] = 0;
	      }
	    }
	  }
	} 
      }
    }
  }
}



template<class Graph, class DistanceBetweenVertices, class EMDVertexInfoAccessor>
void T_Earth_mover_distance_with_connectivity_constraints<Graph,DistanceBetweenVertices, EMDVertexInfoAccessor>::
run_greedy_main(Algorithm_type algo_type, Edge_selection_strategy est, Recursion_mode rec_mode, std::ostream& out, unsigned verbose)
{
  this->algorithm_type = algo_type;
  this->edge_selection_strategy = est;
  this->recursion_mode = rec_mode;
  
  // Summarize of results
  if(verbose)
    out << boost::format("\n+++Running algo %s with edge selection %s\n\n")
      % ((algo_type==AT_regular)?"regular":"star") % ((est==ESS_min_cost)?"one":"two");

  //this->init_static_masses(); //useless since the weight of the inisital vertices do not change
  this->init_graph_related_DS(out, verbose);
  this->compute_flow_unit_costs();
  this->initialize_internal_machinery();

  // Clear the maps
  Max_cost_to_percentage_map.clear();
  Total_cost_to_percentage_map.clear();
  Total_cost_to_num_of_edges_map.clear();
  
  if(verbose)
    out << "Running greedy_main...\n";
  
  _run_greedy(0.0,0.0);
  _run_greedy(borneCoutMax,borneCoutMax);
  _run_greedy(0.0,borneCoutMax);

  double flotMaxAvant = 0.0;
  std::map<double,double>::iterator
    it_flows_begin = Total_cost_to_percentage_map.begin(), 
    it_flows_end = Total_cost_to_percentage_map.end();
  std::map<double,int>::iterator  it_edges = Total_cost_to_num_of_edges_map.begin();
  
  for(; it_flows_begin != it_flows_end; it_flows_begin++, it_edges++){
    Flow_cost_NT key = it_flows_begin->first;
    double value_flows = it_flows_begin->second;
    int num_edges = it_edges->second;
    if(value_flows > flotMaxAvant) {
      if(verbose)
	out << boost::format("(Total cost = %.2f ; Percentage of flow = %.2f ; Number of edges = %d)\n") % 
	key % value_flows % num_edges;
      flotMaxAvant = value_flows;
      
      tplan.record_triple( key, value_flows, num_edges );

    }
  }
}




//run_greedy(bool star, int edge_selection_version, Flow_cost_NT cout_inf, Flow_cost_NT cout_sup) {
template<class Graph, class DistanceBetweenVertices, class EMDVertexInfoAccessor>
void T_Earth_mover_distance_with_connectivity_constraints<Graph,DistanceBetweenVertices, EMDVertexInfoAccessor>::
_run_greedy(Flow_cost_NT cout_inf, Flow_cost_NT cout_sup)
{  
  //PATCH: if the cout inf is larger than cout sup, it is approximation error: do nothing
  if(cout_sup < cout_inf)
    return;

  //  double flotTotal = 0.0;
  Flow_cost_NT flotTotal = 0.0;
  Flow_cost_NT coutTotal = 0.0;
  Flow_cost_NT coutMax = (cout_inf + cout_sup)/2.0;
  //printf("coutMax %f\n", coutMax);
  initialize_internal_machinery();

  //WARNING: I comment out this condition since it forbids to run the
  //two first calls of _run_greedy with cout_inf = cout_sup = 0 and
  //cout_inf = cout_sup = BorneCoutMax. With the next condition, it
  //happens that the two vertices with the maximal mass cannot be
  //compared because their cost is just over coutMax, that was at most
  //BorneCoutMax / 2

  // if(cout_inf < coutMax && coutMax < cout_sup) {


    while(sommeDemandes > 0.0 && coutTotal <= coutMax) {
      // version of the edge selection algorithm
      //NB: sets indiceSource/sommetSource, and indiceDemande/sommetDemande
      if(edge_selection_strategy == ESS_min_cost) greedy_edge_selection_min_cost();
      else                                   greedy_edge_selection_first_found();
      
      //double valeurFlotIndiceSource = g_source[sommetSource].get_mass();
      //double valeurFlotIndiceDemande = g_demand[sommetDemande].get_mass();
      double valeurFlotIndiceSource = info_source.get_mass(sommetSource);
      double valeurFlotIndiceDemande = info_demand.get_mass(sommetDemande);
      if(sommeDemandes > 0.0 && coutTotal + std::min(valeurFlotIndiceSource,valeurFlotIndiceDemande) * costs[indiceSource][indiceDemande] <= coutMax) {
	assert(indiceSource >= 0);
	assert(indiceDemande >= 0);
	sommeDemandes = sommeDemandes - std::min(valeurFlotIndiceSource,valeurFlotIndiceDemande);
	if(flows[indiceSource][indiceDemande] <= 0.0) {
	  numberActiveEdges = numberActiveEdges + 1; // update the number of active edges
	}
	//xfc: move into Transportation_plan?
	flows[indiceSource][indiceDemande] += std::min(valeurFlotIndiceSource,valeurFlotIndiceDemande);
	tplan.record_for_edge(indiceSource, indiceDemande, 	
			      flows[indiceSource][indiceDemande], 
			      costs[indiceSource][indiceDemande]);
	
	info_source.set_mass(sommetSource, 0.0+std::max(valeurFlotIndiceSource-valeurFlotIndiceDemande+0.0,0.0));
	info_demand.set_mass(sommetDemande, 0.0+std::max(valeurFlotIndiceDemande-valeurFlotIndiceSource+0.0,0.0));
	sigmas[indiceSource] = sigmas[indiceSource] + std::min(valeurFlotIndiceSource,valeurFlotIndiceDemande);
	updateBoolean_for_candidate_edges();
	if(algorithm_type == AT_star) {
	  updateBooleanStar_for_candidate_edges(); // if star variant of the algorithm
	}	
	flotTotal = flotTotal + std::min(valeurFlotIndiceSource,valeurFlotIndiceDemande);
	coutTotal = coutTotal + std::min(valeurFlotIndiceSource,valeurFlotIndiceDemande) * costs[indiceSource][indiceDemande];
      } 
      else  sommeDemandes = 0.0;

    }//while sommeDemandes>0 and coutTotal<=coutMax
    Max_cost_to_percentage_map[coutMax] = (100.0 * ((flotTotal + 0.0) / (sommeDemandesFinalTheorique + 0.0)));
    Total_cost_to_percentage_map[coutTotal] = (100.0 * ((flotTotal + 0.0) / (sommeDemandesFinalTheorique + 0.0)));
    Total_cost_to_num_of_edges_map[coutTotal] = numberActiveEdges;
    
    //if cout_sup is not larger than cout_inf, we stop the recursion
    if(cout_sup <= cout_inf)
      return;
    //if coutMax is out of bound, it is approximation error, so stop the recursion
    if(coutMax <= cout_inf || cout_sup <= coutMax)
      return;

    // recursive calls
    if(Max_cost_to_percentage_map[coutMax] >
       Max_cost_to_percentage_map[cout_inf]) {
      _run_greedy(cout_inf,coutMax);
    }
    if(Max_cost_to_percentage_map[coutMax] <
       Max_cost_to_percentage_map[cout_sup]) {
      if (recursion_mode == RM_refined)
	_run_greedy(coutMax, cout_sup);
    }
  // }
}


/*
template<class Graph, class DistanceBetweenVertices, class EMDVertexInfoAccessor>
void T_Earth_mover_distance_with_connectivity_constraints<Graph,DistanceBetweenVertices, EMDVertexInfoAccessor>::init_static_masses(){

  Vertex v_d;
  std::pair<Vertices_iterator, Vertices_iterator> iters_demand = boost::vertices(g_demand);
  for(Vertices_iterator sib = iters_demand.first; sib != iters_demand.second; sib++){
    v_d = *sib;
    // g_demand[v_d].set_mass_static(g_demand[v_d].get_mass());
    info_demand.set_mass_static(v_d, info_demand.get_mass(v_d));
  }

  Vertex v_s;
  std::pair<Vertices_iterator, Vertices_iterator> iters_source = boost::vertices(g_source);
  for(Vertices_iterator sib = iters_source.first; sib != iters_source.second; sib++){
    v_s = *sib;
    // g_source[v_s].set_mass_static(g_source[v_s].get_mass());
    info_source.set_mass_static(v_s, info_source.get_mass(v_s));
  }

}
*/

template<class Graph, class DistanceBetweenVertices, class EMDVertexInfoAccessor>
void T_Earth_mover_distance_with_connectivity_constraints<Graph,DistanceBetweenVertices, EMDVertexInfoAccessor>::init_graph_related_DS(std::ostream& out, unsigned verbose)
{
  // compute total production and demand
  this->info_source.init(&g_source);
  this->info_demand.init(&g_demand);
  total_prod = sum_values_on_vertices(g_source, info_source);
  total_demand = sum_values_on_vertices(g_demand, info_demand);

  if(verbose)
    {
      out << boost::format("g_source: nb of vertices = %d and nb of edges = %d\n") % num_vertices(g_source) % num_edges(g_source);
      out << boost::format("Total production = %.2f\n") % total_prod;
      out << boost::format("g_demand: nb of vertices = %d and nb of edges = %d\n") % num_vertices(g_demand) % num_edges(g_demand);
      out << boost::format("Total demand = %.2f\n") % total_demand;
    }

  // Initialization of (unitary) costs and borneCoutMax
  borneCoutMax = 1.0;
  unsigned int size_s = num_vertices(g_source);
  unsigned int size_d = num_vertices(g_demand);
  costs.resize( size_s );
  for(int i = 0; i < size_s; i++) {
    costs[i].resize(size_d, 1.0);
  }
  
  // Initialization of the flows and demands matrices
  flows.resize( size_s );
  sigmas.resize( size_s );
  booleans.resize( size_s );
  // Initialization of the two matrices, on a per-row basis, and the vector of sigmas
  for (int i=0; i < size_s; i++){
    flows[i].resize(size_d, 0.);
    sigmas[i] = 0.;
    booleans[i].resize(size_d, true);
  }
}




template<class Graph, class DistanceBetweenVertices, class EMDVertexInfoAccessor>
void T_Earth_mover_distance_with_connectivity_constraints<Graph,DistanceBetweenVertices, EMDVertexInfoAccessor>::compute_flow_unit_costs()
{
  Vertex v_s, v_d; // source and demand
  std::pair<Vertices_iterator, Vertices_iterator> 
    iters_source = boost::vertices(g_source),
    iters_demand = boost::vertices(g_demand);
  // cout << "+-+Computing the unit costs on edges of the complete bipartite graph...\n";
  for(Vertices_iterator sib = iters_source.first; sib != iters_source.second; sib++){
    //v_s =  g_source[*sib];
    v_s = *sib;
    for(Vertices_iterator dib = iters_demand.first; dib != iters_demand.second; dib++){
      //v_d =  g_demand[*dib];
      v_d = *dib;
      Flow_cost_NT d = Distance_between_vertices() ( g_source[*sib], g_demand[*dib] );
      //cout << d << " ";

      //costs[v_s.get_index()][v_d.get_index()] = d;
      costs[ info_source.get_index(v_s) ][ info_demand.get_index(v_d) ] = d;
      
      if(d > borneCoutMax) {
	borneCoutMax = d;
      }
    }
  }
  borneCoutMax = borneCoutMax * total_demand;
}




template<class Graph, class DistanceBetweenVertices, class EMDVertexInfoAccessor>
void T_Earth_mover_distance_with_connectivity_constraints<Graph,DistanceBetweenVertices, EMDVertexInfoAccessor>::initialize_internal_machinery()
{
  unsigned int size_s = num_vertices(g_source);
  unsigned int size_d = num_vertices(g_demand);
  
  this->info_source.init(&g_source);
  this->info_demand.init(&g_demand);
  
  for(int i = 0 ; i < size_s ; i++){
    for(int j = 0 ; j < size_d ; j++){
      flows[i][j] = 0.0;
      sigmas[i] = 0.0;
      booleans[i][j] = true;
    }
  }

  sommeDemandes = 0.0;
  Vertex v_d;
  std::pair<Vertices_iterator, Vertices_iterator> iters_demand = boost::vertices(g_demand);
  for(Vertices_iterator sib = iters_demand.first; sib != iters_demand.second; sib++){
    v_d = *sib;

    // g_demand[v_d].set_mass(g_demand[v_d].get_mass_static());
    // sommeDemandes = sommeDemandes + g_demand[v_d].get_mass();
    
    info_demand.set_mass(v_d, info_demand.get_mass_static(v_d));
    sommeDemandes = sommeDemandes + info_demand.get_mass(v_d);
  }
  sommeDemandesFinalTheorique = sommeDemandes;
  numberActiveEdges = 0;
  
  Vertex v_s;
  std::pair<Vertices_iterator, Vertices_iterator> iters_source = boost::vertices(g_source);
  for(Vertices_iterator sib = iters_source.first; sib != iters_source.second; sib++){
    v_s = *sib;
    //g_source[v_s].set_mass(g_source[v_s].get_mass_static());
    info_source.set_mass(v_s, info_source.get_mass_static(v_s));
  }

  indiceSource = -1;
  indiceDemande = -1;
}





// Example function to iterate on the vertices of a graph (sum)
template<class Graph, class DistanceBetweenVertices, class EMDVertexInfoAccessor>
double T_Earth_mover_distance_with_connectivity_constraints<Graph,DistanceBetweenVertices, EMDVertexInfoAccessor>::
sum_values_on_vertices(Graph& g, EMDVertexInfoAccessor& accessor){
  double s = 0.;
  std::pair<Vertices_iterator, Vertices_iterator> iters = boost::vertices(g);
  for(Vertices_iterator itb = iters.first; itb != iters.second; itb++){
    // s = s + g[ *itb ].get_mass();
    Vertex vv = *itb;
    s += accessor.get_mass_static(vv);
  }
  return s;
}


#endif
