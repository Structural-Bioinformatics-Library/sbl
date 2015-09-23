#ifndef  _EARTH_MOVER_DISTANCE_H_
#define  _EARTH_MOVER_DISTANCE_H_


#include <string>
#include <iostream>
#include <list>
#include <vector>
#include <numeric>
#include <algorithm>

#include <fstream>
#include <iostream>

#include <boost/format.hpp>
#include <boost/regex.hpp>

#include <boost/graph/graph_traits.hpp>

#include <boost/archive/xml_oarchive.hpp>
#include <boost/archive/xml_iarchive.hpp>


// CGAL's solver
#include <CGAL/basic.h>
#include <CGAL/QP_models.h>
#include <CGAL/QP_functions.h>


// boost machinery to handle the result by lp_solve
// http://www.boost.org/doc/libs/1_33_1/libs/regex/doc/regex_split.html
#include <boost/algorithm/string.hpp>
#include <boost/regex.hpp>
#include <boost/lexical_cast.hpp>


#include "Earth_mover_distance_transportation_plan.hpp"


// choose exact integral type
#ifdef CGAL_USE_GMP
#include <CGAL/Gmpz.h>
typedef CGAL::Gmpz ET;
#else
#include <CGAL/MP_Float.h>
typedef CGAL::MP_Float ET;
#endif



// http://doc.cgal.org/latest/QP_solver/index.html

// The VertexInfoAccessor gives access to vertices
// The DistanceBetweenVertices computes the distance for a pair of vertices
template<class VertexInfoAccessor, class DistanceBetweenVertices>
class T_Earth_mover_distance{
public:

  // Description of vertices
  typedef VertexInfoAccessor                               Vertex_info_accessor;
  typedef typename VertexInfoAccessor::Mass_NT             Mass_NT;
  typedef typename VertexInfoAccessor::Index_NT            Index_NT;
  
  typedef typename VertexInfoAccessor::Vertex_descriptor   Vertex_descriptor;
  typedef typename VertexInfoAccessor::Vertex_iterator     Vertex_iterator;
  
  // Distance between vertices of the graph
  typedef  DistanceBetweenVertices                                    Distance_between_vertices;
  typedef typename Distance_between_vertices::Distance_number_type    Flow_cost_NT;
  
  Vertex_info_accessor& m_info_source;
  Vertex_info_accessor& m_info_demand;
  Distance_between_vertices m_dist_calc;
  

  typedef T_Transportation_plan<VertexInfoAccessor, DistanceBetweenVertices>  Transportation_plan;
  typedef typename Transportation_plan::EMD_CC_stat_triple                          EMD_CC_stat_triple;
  Transportation_plan tplan;
  
  // program and solution types
  typedef CGAL::Quadratic_program_from_mps<int> Program;
  typedef CGAL::Quadratic_program_solution<ET> Solution;
  typedef CGAL::Quotient<ET> Iterator_Solution;

public:

  T_Earth_mover_distance(Vertex_info_accessor& info_source, 
			 Vertex_info_accessor& info_demand, 
			 Distance_between_vertices& dist_calculator):
    m_info_source(info_source), m_info_demand(info_demand), m_dist_calc(dist_calculator) {}

    
  const Transportation_plan& get_transportation_plan() const {return tplan;}
  Transportation_plan& get_transportation_plan() {return tplan;}
 
  void dump_transportation_plan(std::ostream& out) {tplan.dump(out);}//xfc: serialize too

  // http://en.wikipedia.org/wiki/MPS_%28format%29  : MPS file format for LP
  //void set_LP(std::list<Vertex_info>& source, std::list<Vertex_info>& demand);
  // void compute_flow_unit_costs();
  // void dump_LP_into_MPS_file(std::string ofname, Flow_cost_NT reference_flow, std::ostream& out_stats, unsigned verbose);
  void dump_LP_into_MPS_file(std::string ofname, std::ostream& out_stats = std::cout, unsigned verbose = true);
  void solve_LP(std::string mps_fname, std::ostream& out_stats = std::cout, unsigned verbose = true);
  void process_with_lp_solve(std::string ifname, std::ostream& out_stats = std::cout, unsigned verbose = true);
  
  // class serialization
  template<class Archive>
  void serialize(Archive & ar, const unsigned int version)
    {
      int num_vces_s = num_vertices(m_info_source.get_graph());
      int num_vces_d = num_vertices(m_info_demand.get_graph());
      ar & boost::serialization::make_nvp("num-vertices", num_vces_s);
      ar & boost::serialization::make_nvp("num-vertices", num_vces_d);
      
      std::list<EMD_CC_stat_triple>  stat_triples = tplan.get_stat_triples();
      ar & boost::serialization::make_nvp("stat-triples", stat_triples);

    }
};


//i===============================================================================
// NB: the source and demand nodes are identified by their indices
template<class VertexInfoAccessor, class DistanceBetweenVertices>
void T_Earth_mover_distance<VertexInfoAccessor,DistanceBetweenVertices>::
// dump_LP_into_MPS_file(std::string ofname, Flow_cost_NT reference_flow, std::ostream& out_stats = std::cout, unsigned verbose = true)
dump_LP_into_MPS_file(std::string ofname, std::ostream& out_stats, unsigned verbose)
{
  Vertex_iterator   sib, sie, dib, die; // iterator on the vertices of the source and demand
  double cumulative_mass_source = 0;
  double cumulative_mass_demand = 0;

  sib =  m_info_source.vertices_begin(), sie = m_info_source.vertices_end();
  for( ; sib != sie; sib++)
    cumulative_mass_source += m_info_source.get_mass_static(*sib);

  dib =  m_info_demand.vertices_begin(), die = m_info_demand.vertices_end();
  for( ; dib != die; dib++)
    cumulative_mass_demand+= m_info_demand.get_mass_static(*dib);

  //TODO:

  //This epsilon correction is not anymore used since source can be
  //lower than demand However, do we keep the epsilon correction in
  //cases of precision errors ? (e.g, demand should be equal to
  //source, but errors give source < demand)

  if(cumulative_mass_source < cumulative_mass_demand)
    {
      double epsilon = 2*(cumulative_mass_demand - cumulative_mass_source) / boost::num_vertices(m_info_source.get_graph());
      m_info_source.correct_static_mass_by_epsilon(epsilon);
    }

  if(verbose)
    {
      out_stats << std::setprecision(20);
      out_stats << "cumulative mass source: " << cumulative_mass_source << std::endl;
      out_stats << "cumulative mass demand: " << cumulative_mass_demand<< std::endl;
    }

  //compute the volume of sources and demands: if sources is greater
  //or equal to demands, use simplest version; otherwise use general
  //LP.
  bool is_source_geq_demand = !(cumulative_mass_source < cumulative_mass_demand);
  // if(reference_flow > 0) {
  //   is_source_geq_demand = false;
  // }
  Flow_cost_NT lower_bound_parameter = std::min(cumulative_mass_source, cumulative_mass_demand);
  // Flow_cost_NT upper_bound_parameter = reference_flow + 1.0;

  if(verbose)
    out_stats << "STEP: dumping the mps file for the LP i.e. " << ofname << "\n\n";
  
  Vertex_descriptor v_s, v_d; // source and demand
  std::ofstream out(ofname.c_str());

  out << "NAME TESTPROB" << "\n";

  // MPS section: objective and types for constraints
  //ii-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=
  out << "ROWS" << "\n";
  out << " N COST" << "\n";
  
  // source nodes: inequality for each vertex
  sib =  m_info_source.vertices_begin(), sie = m_info_source.vertices_end();
  for(; sib != sie; sib++){
    v_s = *sib;
    int i = m_info_source.get_index(v_s);
    std::string def_bound_production_constraints = boost::str(boost::format(" L LIM%d") % i);
    out << def_bound_production_constraints << "\n";
  }
  
  dib =  m_info_demand.vertices_begin(), die = m_info_demand.vertices_end();
  for( ; dib != die; dib++){
    v_d = *dib;
    int j = m_info_demand.get_index(v_d);
    if(is_source_geq_demand) {
      // demand nodes: equality for each vertex
      std::string def_bound_demand_constraints = boost::str(boost::format(" E EQN%d") % j);
      out << def_bound_demand_constraints << "\n";
    } else {
      // demand nodes: inequality for each vertex
      std::string def_bound_demand_constraints = boost::str(boost::format(" L LIMB%d") % j);
      out << def_bound_demand_constraints << "\n";
    }
  }

  if(!is_source_geq_demand) {
    std::string def_global_lower_bound = boost::str(boost::format(" G LIMC1"));
    out << def_global_lower_bound << "\n";
    // std::string def_global_upper_bound = boost::str(boost::format(" L LIMD1"));
    // out << def_global_upper_bound << "\n";
  }

  // MPS section: linear terms (objective, constraints)
  //ii-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=
  out << "COLUMNS" << "\n";

  // flow: compute the unit cost for each edge of the bipartite graph;  plug these values
  //  in the functional and the constraints
  sib =  m_info_source.vertices_begin(), sie = m_info_source.vertices_end();
  for(; sib != sie; sib++){
    v_s = *sib;
    int i = m_info_source.get_index(v_s);

    dib =  m_info_demand.vertices_begin(), die = m_info_demand.vertices_end();
    for(; dib != die; dib++){
      v_d = *dib;
      int j = m_info_demand.get_index(v_d);

      // Flow_cost_NT c = Distance_between_vertices() ( g_source[*sib], g_demand[*dib] );
      Flow_cost_NT c = m_dist_calc( *sib, *dib );
      
      // functional
      std::string var_cost = boost::str(boost::format(" source_%d_demand_%d COST %.20f") % i % j % c);
      out << var_cost << "\n";
      
      // constraint on this variable wrt source node
      std::string var_production = boost::str(boost::format(" source_%d_demand_%d LIM%d 1") % i % j % i);
      out << var_production << "\n";

      if(is_source_geq_demand) {
	// constraint on this variable wrt demand node
	std::string var_demand = boost::str(boost::format(" source_%d_demand_%d EQN%d 1") % i % j % j);
	out << var_demand << "\n";
      } else {
	std::string var_demand = boost::str(boost::format(" source_%d_demand_%d LIMB%d 1") % i % j % j);
	out << var_demand << "\n";
	std::string var_general_lower_bound = boost::str(boost::format(" source_%d_demand_%d LIMC1 1") % i % j);
	out << var_general_lower_bound << "\n";
	// std::string var_general_upper_bound = boost::str(boost::format(" source_%d_demand_%d LIMD1 1") % i % j);
	// out << var_general_upper_bound << "\n";
      }
    }
  }
  
  // MPS section: right hand side b (Ax \leq b) and c0 (=0 here)
  //ii-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=

  out << "RHS" << "\n";

  // source nodes: update mass in the constraints
  sib =  m_info_source.vertices_begin(), sie = m_info_source.vertices_end();
  for( ; sib != sie; sib++){
    v_s = *sib;
    int i = m_info_source.get_index(v_s);
    double sou = m_info_source.get_mass_static(v_s);
    std::string bound_production_constraints = boost::str(boost::format(" RHS1 LIM%d %.20f") % i % sou);
    out << bound_production_constraints << "\n";
  }

  // demand nodes: : update mass in the constraints
  dib =  m_info_demand.vertices_begin(), die = m_info_demand.vertices_end();
  for(; dib != die; dib++){
    v_d = *dib;
    int j = m_info_demand.get_index(v_d);
    double dem = m_info_demand.get_mass_static(v_d);
    if(is_source_geq_demand) {
      std::string bound_demand_constraints = boost::str(boost::format(" RHS1 EQN%d %.20f") % j % dem);
      out << bound_demand_constraints << "\n";
    } else {
      std::string bound_demand_constraints = boost::str(boost::format(" RHS1 LIMB%d %.20f") % j % dem);
      out << bound_demand_constraints << "\n";
      std::string lower_bound = boost::str(boost::format(" RHS1 LIMC1 %.20f") % lower_bound_parameter);
      out << lower_bound << "\n";
      // std::string upper_bound = boost::str(boost::format(" RHS1 LIMD1 %.20f") % upper_bound_parameter);
      // out << upper_bound << "\n";
    }
  }

  // MPS section: upper and lower bounds
  //ii-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=
  out << "BOUNDS" << "\n";
  
  // bipartite graph: the flow must be positive
  sib =  m_info_source.vertices_begin(), sie = m_info_source.vertices_end();
  for(; sib != sie; sib++){ 
    v_s = *sib;
    int i = m_info_source.get_index(v_s);

    dib =  m_info_demand.vertices_begin(), die = m_info_demand.vertices_end();
    for(; dib != die; dib++){
      v_d = *dib;
      int j = m_info_demand.get_index(v_d);
      std::string var_lower_bounds = boost::str(boost::format(" LO BND1 source_%d_demand_%d 0") % i % j);
      out << var_lower_bounds << "\n";
    }
  }
  
  out << "ENDATA" << "\n";
  out.close();
}





//i===============================================================================
template<class VertexInfoAccessor, class DistanceBetweenVertices>
void T_Earth_mover_distance<VertexInfoAccessor,DistanceBetweenVertices>::
solve_LP(std::string mps_fname, std::ostream& out_stats, unsigned verbose)
{  
  std::ifstream in(mps_fname.c_str());
  Program qp(in); // read program from file

  if (! qp.is_valid()){
    std::cerr << qp.get_error() << "\n";
  }
  assert (qp.is_valid()); // we should have a valid mps file
  // solve the program, using ET as the exact type
  Solution s = CGAL::solve_quadratic_program(qp, ET());
  // output solution
  if(verbose)
    out_stats << s;

  //http://doc.cgal.org/latest/QP_solver/classCGAL_1_1Quadratic__program__solution.html
  typename Solution::Variable_value_iterator 
    itb = s.variable_values_begin(), ite = ite = s.variable_values_end();
  if(verbose)
    for(; itb != ite; itb++){
      out_stats << *itb;
    }
  // tplan.record_for_edge(,,,);
}

// todo: specific name for lp_solve output
// todo: parse line:
// Value of objective function: 1891.00000000
// todo: add cost in tplan
// todo: harness verbose level for lp_solve
template<class VertexInfoAccessor, class DistanceBetweenVertices>
void T_Earth_mover_distance<VertexInfoAccessor,DistanceBetweenVertices>::
process_with_lp_solve(std::string ifname, std::ostream& out_stats, unsigned verbose){

  boost::regex mps_suffix_re("\\.mps");
  std::string repl = ".res";
  std::string ofname = boost::regex_replace(ifname, mps_suffix_re, repl);
  //std::cout << ofname;
  
  boost::format fm("lp_solve -fmps %s > %s"); fm % ifname % ofname;
  if(verbose)
    out_stats << "STEP: solving the LP with lp_solve..." << std::endl;
  int code = system(fm.str().c_str());
  if(verbose)
    out_stats << "Done with exit code " << code << "\n\n";
  
  // regex to parse a line found in a solution generated by lp_solve:
  // std::string str = "source_12_demand_23               34";
  //boost::regex e("source_(\\d+)_demand_(\\d+)\\s+(\\d+)", boost::regbase::normal | boost::regbase::icase);
  boost::regex e("source_(\\d+)_demand_(\\d+)\\s+(.*)", boost::regbase::normal | boost::regbase::icase);
  
  // result produced by lp_solve
  std::ifstream myfile (ofname.c_str());
  std::string line;
  if (myfile.is_open()){

    if(verbose)
      out_stats << "STEP: parsing the result from lp_solve i.e. " << ofname << "\n\n";
    unsigned nb_edges = 0;
    float cumulative_flow = 0;
    float cumulative_cost = 0;
    while ( getline (myfile,line) ) {
      //std::cout << line << '\n';
      // ATT: matches.len() != matches.size() !!!!
      boost::match_results< std::string::const_iterator > matches;
      if (boost::regex_match(line, matches, e)){

	//for(int i = 0; i < matches.size(); i++) 
	//  std::cout << i << " " << matches[i] << "\n";

	assert( matches.size() == 4 );
	int index_source = boost::lexical_cast<int>(matches[1]);
	int index_demand = boost::lexical_cast<int>(matches[2]);
	std::istringstream iss(matches[3]);
	float flow;
	iss >> flow;
	if (flow>0.){

	  //std::cout << boost::format("Flow along edge %d %d: %.2f\n") % index_source % index_demand % \cumulative_flow;
	  float distance = m_dist_calc( m_info_source.get_vertex_descriptor(index_source), 
					m_info_demand.get_vertex_descriptor(index_demand) );

	  nb_edges++;
	  tplan.record_for_edge(index_source, index_demand, flow, distance);
	  //std::cerr << distance << "\n";
	  
	  //record triples for serialization 
	  cumulative_flow += 100*flow;
	  cumulative_cost += distance*flow;
	  tplan.record_triple(cumulative_cost, cumulative_flow, nb_edges);
	}
       }
    }
    //tplan.dump();
    myfile.close();
    //tplan.dump();

  }
}


#endif
