#ifndef _CRITICAL_POINTS_MATCHER_H_
#define _CRITICAL_POINTS_MATCHER_H_

#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <algorithm>
#include "bipartite_matching.hpp"
#include <boost/graph/adjacency_list.hpp>
#include <boost/serialization/utility.hpp>
#include <boost/archive/xml_oarchive.hpp>
#include <boost/format.hpp>

#include <CGAL/Cartesian_d.h>
 
template <class ELSample>
class T_Graph_traits{
public:
  //weight on edges
  typedef boost::property<boost::edge_weight_t, double>                                                                     EdgeWeightProperty;


  //point_d as vertex property
  typedef boost::property<boost::vertex_name_t, ELSample,
			  boost::property<boost::vertex_index_t, int> >                                                     VertexProperties;
 
 
  // Graph type
  typedef boost::adjacency_list<boost::vecS, boost::vecS,boost::bidirectionalS, VertexProperties, EdgeWeightProperty>       Graph;
  typedef typename boost::graph_traits<Graph>::vertex_descriptor                                                            Vertex;
  typedef typename boost::graph_traits<Graph>::vertex_iterator                                                              Vertex_iterator;

  typedef typename boost::graph_traits<Graph>::edge_descriptor                                                              Edge;

};

/////////////////////////////////////////////////////////////////////////////


/////////////////////////////////////////////////////////////////////////////


template <class ELSample> 
class T_CP_matcher{

  typedef T_Graph_traits<ELSample>                                          Bipartite_graph_traits;
  typedef typename Bipartite_graph_traits::Graph                            Bipartite_graph; 
  typedef typename Bipartite_graph_traits::Vertex                           Bipartite_graph_vertex; 
  typedef typename Bipartite_graph_traits::Vertex_iterator                  Bipartite_graph_vertex_iterator; 

  typedef std::vector<ELSample>                                             EL_sample_vector;    
protected: 
  std::vector<std::pair<int,int> > m_matching;
  std::vector<double> m_distances;
  double m_error;
  Bipartite_graph m_b_graph;

public:
// constructor
  template <class DistanceFunction>
  T_CP_matcher(const EL_sample_vector& container_one, 
	       const EL_sample_vector& container_two,
	       const DistanceFunction& distance){
    this->template compute_pairwise_distances<DistanceFunction>(container_one, container_two);
    // this->template perform_inexact_matching<DistanceFunction>(container_one, container_two);

  }
 public:

  template<class DistanceFunction>
  void compute_pairwise_distances(const EL_sample_vector& container_one, 
				  const EL_sample_vector& container_two){

    DistanceFunction distance;
    unsigned cont_dist_0 = 0;
    typename EL_sample_vector::const_iterator ib_one = container_one.begin() , ie_one = container_one.end();

    m_distances.reserve(container_one.size()*container_two.size());

    std::cout<<"Size of containers of critical points to be compared: "<<container_two.size()<<" & "<<container_one.size()<<std::endl;

    for (; ib_one != ie_one; ib_one++){
      
      typename EL_sample_vector::const_iterator ib_two = container_two.begin() , ie_two = container_two.end();
      
      for (; ib_two != ie_two; ib_two++) {
	double dist = distance(*ib_one,*ib_two);
	//	std::cout<<"Distance: "<<dist<<std::endl;
	if (ib_one->get_ii_wales() == ib_two->get_ii_wales() && ib_one->get_cpt_tag_wales() == ib_two->get_cpt_tag_wales()) {dist = 0; cont_dist_0++;}
      	m_distances.push_back(dist);

      }
    }
    std::cout<<"Exactly matched cpts: "<<cont_dist_0<<std::endl;
    
    assert(m_distances.size() == container_one.size()*container_two.size());
    

  }

  //////////////////////////////////////////////////////////////

  template <class DistanceFunction>
  void perform_inexact_matching(const EL_sample_vector& container_one, 
				const EL_sample_vector& container_two){

    unsigned int nb_vertices =  container_one.size() + container_two.size();


    typename boost::property_map<Bipartite_graph,
      boost::vertex_name_t>::type
      vm= boost::get(boost::vertex_name, m_b_graph);

    typename boost::property_map<Bipartite_graph,
      boost::vertex_index_t>::type
      im= boost::get(boost::vertex_index, m_b_graph);

    typename boost::property_map<Bipartite_graph,
      boost::edge_weight_t>::type
      ew= boost::get(boost::edge_weight, m_b_graph);

    for (unsigned i = 0; i< container_one.size(); i++){
      Bipartite_graph_vertex v = boost::add_vertex(m_b_graph);
      vm[v] = container_one[i];
    }
    for (unsigned j = 0; j< container_two.size(); j++){
      Bipartite_graph_vertex v = boost::add_vertex(m_b_graph);
      vm[v] = container_two[j];
    }

   
    
    for (unsigned i=0; i< container_one.size() ; i++)
      
      for (unsigned j=0; j< container_two.size() ; j++)
	//passing negative weights (!!!!) cause we want the minimum weighted matching not the maximum
	ew[boost::add_edge(i, j + container_one.size(), m_b_graph).first]=  - m_distances[container_two.size()*i + j];
      
    

    //compute the matching
    m_matching  = get_maximum_weight_bipartite_matching(m_b_graph, container_one.size(),

					      boost::get(boost::vertex_index, m_b_graph),
					      boost::get(boost::edge_weight, m_b_graph));
    
  }

  //////////////////////////////////////////////////////////////


  
  void compute_error(unsigned nb_of_points_one, unsigned nb_of_points_two){


    for (unsigned i = 0; i < m_matching.size() ; i++){

      int index = nb_of_points_two * m_matching[i].first + m_matching[i].second - nb_of_points_one;

      m_error = m_error + m_distances[index];
    }
  }

  void write_to_xml_file_paired_cp(const EL_sample_vector& container_one, 
				   const EL_sample_vector& container_two,
				   boost::archive::xml_oarchive* xml, unsigned index){
    boost::format fm("error_%d");
    fm % index;
    boost::format fcpt("paired_sigma_%d");
    fcpt % index;
    unsigned nb_of_points_one = container_one.size(), nb_of_points_two = container_two.size();
    compute_error(nb_of_points_one, nb_of_points_two);
    
    unsigned int dim = container_one[0].dimension();
    *xml << boost::serialization::make_nvp("error_c", m_error);
    unsigned nb_matched_exactly = 0;
    std::cout<<m_error<<std::endl;

    for (unsigned l = 0; l < nb_of_points_one; l++){
      
      int index = nb_of_points_two * m_matching[l].first + m_matching[l].second - nb_of_points_one;

      typename EL_sample_vector::value_type s = container_two[m_matching[l].second - nb_of_points_one];
      typename EL_sample_vector::value_type t = container_one[m_matching[l].first];
      
      if (m_distances[index] == 0) nb_matched_exactly++;
      std::cout<<"critical point: "<<s.get_ii()<<" matched with:"<<t.get_ii()<<std::endl; 

      std::pair<typename EL_sample_vector::value_type,
		typename EL_sample_vector::value_type> pair = std::make_pair(s,t);
      
      *xml <<boost::serialization::make_nvp(fm.str().c_str(),  m_distances[index]);
      *xml <<boost::serialization::make_nvp(fcpt.str().c_str(), pair);

    }

    std::cout<<"Exactly matched cpts: "<<nb_matched_exactly;
    
    boost::format fmat("non_matched_%d");
    fmat % index;
    //for non matched
    Bipartite_graph_vertex_iterator vib = boost::vertices(m_b_graph).first, vie = boost::vertices(m_b_graph).second;
    for(; vib != vie; vib++){
    bool found = false;
    for (unsigned l = 0; l < nb_of_points_one; l++){
      if (m_matching[l].first == *vib ||m_matching[l].second == *vib ) found = true;
    }
    if (!found) *xml <<boost::serialization::make_nvp(fmat.str().c_str(), boost::get(boost::vertex_name, m_b_graph, *vib));

    }

  }

   
 
};
#endif
