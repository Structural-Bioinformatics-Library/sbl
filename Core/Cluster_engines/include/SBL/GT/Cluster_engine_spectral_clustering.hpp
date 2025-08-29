// Copyright (c) 2008-2018 Inria Sophia Antipolis - Méditerranée (France).
// All rights reserved.
//
// This file is part of the STRUCTURAL BIOINFORMATICS LIBRARY (SBL, see http://sbl.inria.fr).
// Inria freely grants, for the duration of the copyright, the worldwide non-exclusive right
// to use this file for non-commercial research purposes only.
// This file remains at your institution and is not published, distributed,
// or otherwise transferred or made available to other than institution employees
// and students involved in research under your supervision.
//
// NO COMMERCIAL USE, EXPLOITATION NOR DISTRIBUTION IS AUTHORIZED BY THIS LICENSE.
// PLEASE CONTACT Inria IF SUCH USE IS DESIRED (sbl-contact@inria.fr).
//
// This file is provided "as is" and user undertakes to use the file on its own and entire liability.
// Any express or implied warranties, including, but not limited to, the implied warranties of merchantability
// and fitness for a particular purpose are disclaimed.
//
// You should have received a copy of the license along with SBL (see LICENSE.txt).
// If not, see <http://sbl.inria.fr/license>
//
// Author(s)     : Frédéric Cazals <frederic.cazals@inria.fr>
//
//

#ifndef _SBL_SPECTRAL_CLUSTERING_HPP_
#define _SBL_SPECTRAL_CLUSTERING_HPP_

#include <boost/graph/graph_traits.hpp>
#include <boost/graph/adjacency_list.hpp>
#include <boost/graph/dijkstra_shortest_paths.hpp>
#include <boost/property_map/property_map.hpp>
#include <boost/format.hpp>

#include <eigen3/Eigen/Core>
#include <eigen3/Eigen/Eigenvalues>

// To use the usual k-means with points on S^d
#include <SBL/GT/Cluster_engine_k_means_center_of_mass.hpp>
#include <SBL/GT/Cluster_engine_k_means.hpp>

// Implementation of the method by Ng, Jordan et al:
// On Spectral Clustering: Analysis and an algorithm, NeurIPS 2001

// An edge weighted graph for which we can compute vertex degrees, and therefore
// the matrices D and W -- whence L and L_normalized

// Steps
// 1. compute symmetryc laplacian
// 2. find lowest eigenvalues and associated eigenvectors
// 3. normalise the top k vectors
// 4. clustering: k-means on S^k as a first attempt
// 5. deliver clusters


using namespace boost;

/* DESIGN ATTEMPT WITH PROPERTY MAPS
//https://valelab4.ucsf.edu/svn/3rdpartypublic/boost/libs/graph/doc/quick_tour.html
// https://www.boost.org/doc/libs/1_55_0/libs/graph/doc/PropertyTag.html
// vertex prop: index of a.a. and generalized degree
typedef boost::property<boost::vertex_index_t, unsigned,
			boost::property<boost::vertex_degree_t, double> >   Vertex_property;
// Edge prop: weight
typedef boost::property<boost::edge_weight_t, double>    Edge_property;

// Graph
typedef boost::adjacency_list <vecS, vecS, undirectedS,  Vertex_property, Edge_property> SC_graph_type;

// property maps for vertices and edges

typedef property_map<SC_graph_type, vertex_index_t>::type   SCG_vertex_index_pmap;
typedef property_map<SC_graph_type, vertex_degree_t>::type SCG_vertex_degree_pmap;
typedef property_map<SC_graph_type, edge_weight_t>::type   SCG_edge_weight_pmap;

HOWEVER, problem with the property vertex_index: impossible to set it: not an lvalue
 // KO FOR THE vertex_index_t PROPERTY
  v1 = add_vertex(g);
  vi_pm[v1] = 0;
  boost::put(vi_pm, v1, 0);

  // OK FOR THE vertex_degree_t PROPERTY
  SCG_vertex_degree_pmap vd_pm = get(vertex_degree_t(), g);
  boost::put(vertex_degree_t(), g, v1, 2);  vd_pm[v1]=2;

=> interplay with the vecS / listS type????
=> switching to bundled properties, which are easier to use
*/

namespace SBL
{
  namespace GT
  {

// Spectral clustering graph type: design with bundled properties
// https://www.boost.org/doc/libs/1_55_0/libs/graph/doc/bundles.html
struct  Vertex_props{
  Vertex_props() : degree(0) {}
  double degree;// sum of weights of incident edges; usual degree if all are unit weights
};
struct  Edge_props{
  Edge_props() : weight(0) {}
  double weight;
};

typedef boost::adjacency_list <boost::vecS,  boost::vecS,  undirectedS,  Vertex_props, Edge_props> SC_graph_type;

typedef graph_traits<SC_graph_type>::vertex_descriptor  SCG_vertex;
typedef graph_traits<SC_graph_type>::edge_descriptor    SCG_edge;

typedef graph_traits<SC_graph_type>::vertex_iterator     SCG_vertex_iterator;
typedef graph_traits<SC_graph_type>::adjacency_iterator  SCG_aadjacency_iterator;
typedef graph_traits<SC_graph_type>::edge_iterator       SCG_edge_iterator;
typedef graph_traits<SC_graph_type>::out_edge_iterator   SCG_out_edge_iterator;

typedef graph_traits<SC_graph_type>::adjacency_iterator SCG_incident_vertices_iterator;
typedef graph_traits<SC_graph_type>::out_edge_iterator  SCG_incident_edges;

// Types for kmeans
//i===============================================================================
// 2 static functions since cannot mix 1 operator + one static function
class Squared_distance_Sd{
  public:
  double operator()(const Eigen::VectorXd& u,  const Eigen::VectorXd v){
    double tmp = u.dot(v), dot = tmp;
    if (tmp<-1)
      dot = -1;
    else if (tmp>1)
      dot = 1;
    return std::acos( dot ) * std::acos( dot );
  }
};

// See "Spherical k_Means++ clustering"
class Cosine_distance_Sd{
  public:
  double operator()(const Eigen::VectorXd& u,  const Eigen::VectorXd v){
    return 1-u.dot(v);
  }
};

class Com_initializer{
public:
  Eigen::VectorXd operator()(unsigned dim){return Eigen::VectorXd::Zero(dim);}
};

// NB: static method : Eigen::VectorXd::Zero(m_current_k);

// The traits class used to run k-means on the sphere S^k
struct K_means_traits_Sd{
  typedef Eigen::VectorXd Point_type;
  typedef Eigen::VectorXd Vector_type;
  typedef Cosine_distance_Sd Cost;
  // Center of mass and its initializer, which depends on the dimension, see above
  typedef Com_initializer                                           Center_of_mass_initializer;
  // Functor to initialize the com
  typedef SBL::GT::T_Cluster_engine_k_means_com_Sd<Eigen::VectorXd, Center_of_mass_initializer> Center_of_mass;

};

// Intantiation of k-means
typedef SBL::GT::T_Cluster_engine_k_means<K_means_traits_Sd>  K_means_Sd;

//i===============================================================================

/**
\sbl_add_package_main_class{Cluster_engines,T_Spectral_clustering, Spectral clustering algorithm from Ng et al at NeurIPS 2001,

    \details Performs kmeans on the normalized rows coding the least eigenvectors of the normalized Laplacian of the graph processed.

    \tparam GraphType The edge weighted graph to which the clustering is applied -- for example SC_graph_type.
}
*/
// Constraints the graph type must provide:
// Vertices: index, weight/degree as property
template <class GraphType>
class T_Spectral_clustering{
public:
  typedef GraphType Graph_type;
  typedef SBL::GT::K_means_scores K_means_scores;

  typedef T_Spectral_clustering<GraphType> Self;


private:
  Graph_type m_graph;
  unsigned m_num_vertices;
  double m_volume; // sum of the (generalized) degree of all verices
  Eigen::MatrixXd m_norm_laplacian;
  Eigen::VectorXd m_eigenvals_sorted;
  Eigen::MatrixXd m_eigenvecs_sorted;
  std::vector< Eigen::VectorXd >  m_unit_vecs_Rk; // points/unit vectors to be clustered
  static bool s_verbose;

private:
  void compute_generalized_degrees_and_graph_volume();
  void compute_symmetric_laplacian();
  void compute_least_k_eigenvalues_vectors();
  void compute_unit_vectors(unsigned k); // row vectros from the sub-matrix of size n x k

public:
  static inline void set_verbose(bool b){ Self::s_verbose = b;}

  // These calculations are common to all clusterings, whatever the value of k
  void preprocess(){
    compute_generalized_degrees_and_graph_volume();
    compute_symmetric_laplacian();
    compute_least_k_eigenvalues_vectors();
  }

  T_Spectral_clustering(Graph_type& g) :
    m_graph(g), m_num_vertices( num_vertices(m_graph) ), m_volume(0.) {
    preprocess();// calculations common to all values of k
  }

  double get_graph_volume() const {return m_volume;}

  // run k-means on the unit sphere S^k
  K_means_scores run_k_means(unsigned k, std::vector<std::size_t>* p_clusters=NULL);

  // estimate best k from the Elbow curve
  unsigned best_k_from_elbow_curve();
  // cluster for all values of k in the range low_k, high_k
  void cluster_for_k_in_range(unsigned low_k, unsigned high_k);
};

//i===============================================================================
// Implementation
//i===============================================================================
template <class GraphType> bool     T_Spectral_clustering<GraphType>::s_verbose = false;

// Compute the generalized degree of each vertex and the volume of the graph
template <class GraphType>
void T_Spectral_clustering<GraphType>::compute_generalized_degrees_and_graph_volume()
{
  SCG_vertex_iterator vi, vi_end;
  for (boost::tie(vi, vi_end) = boost::vertices(m_graph); vi != vi_end; ++vi) {
    // std::cout << "Vertex descriptor #" << *vi  << " degree:" << boost::degree(*vi, m_graph);

    SCG_incident_edges ei, ei_end;
    double v_degree = 0.;
    for (boost::tie(ei, ei_end) = out_edges(*vi, m_graph); ei != ei_end; ++ei){
      v_degree += m_graph[ *ei ].weight;
    }
    // std::cerr  << "vdegree " << v_degree << "\n";
    m_graph[*vi].degree = v_degree;
    m_volume += v_degree;
  }
   // std::cout << "Graph size and volume: " << m_num_vertices << " " << m_volume << "\n";
}

template <class GraphType>
void T_Spectral_clustering<GraphType>::compute_symmetric_laplacian(){
  // First, the usual Laplacian L = D-W
  Eigen::MatrixXd L = Eigen::MatrixXd::Zero(m_num_vertices, m_num_vertices);

  // Diagonal terms; also use the iterations to compute the entries of D^{-1/2}
  std::vector<double> D_sqrt_minus1_vector(m_num_vertices);

  SCG_vertex_iterator vi, vi_end;
  unsigned i=0;
  boost::tie(vi, vi_end) = boost::vertices(m_graph);
  for (; vi != vi_end; ++vi, i++) {
    L(i,i) = m_graph[ *vi ].degree;
    D_sqrt_minus1_vector[i] = 1/sqrt(L(i,i));
  }
  // Off-diagonal terms
  SCG_edge_iterator ei, ei_end;
  SCG_edge e;
  SCG_vertex s, t;
  boost::tie(ei, ei_end) = boost::edges(m_graph);
  for(;  ei != ei_end; ++ei) {
    e = *ei;
    s = source(e, m_graph);
    t = target(e, m_graph);
    L(s, t) = -m_graph[e].weight;
    L(t, s) = -m_graph[e].weight;
  }


  // Next: normalized Laplacian D^{−1/2} L D^{−1/2}
  Eigen::MatrixXd D_sqrt_minus1 = Eigen::MatrixXd::Zero(m_num_vertices, m_num_vertices);
  for(i=0; i<m_num_vertices;i++)
    D_sqrt_minus1(i,i) = D_sqrt_minus1_vector[i];

 // Finally, the Laplacian
 m_norm_laplacian = D_sqrt_minus1 * L * D_sqrt_minus1;

 // std::cout << "Laplacian for # vertices: " << m_num_vertices << "\n" << L << "\n";
 // std::cout << "Normalized Laplacian for # vertices: " <<  m_num_vertices << "\n" << m_norm_laplacian  << "\n";
}

// To obtain sorted eigen values/vectors
// http://eigen.tuxfamily.org/dox/classEigen_1_1SelfAdjointEigenSolver.html
template <class GraphType>
void T_Spectral_clustering<GraphType>::compute_least_k_eigenvalues_vectors()
{
  // https://eigen.tuxfamily.org/dox-devel/classEigen_1_1SelfAdjointEigenSolver.html
  std::cout << "Spectral_clustering::compute_least_k_eigenvals\n";
  Eigen::SelfAdjointEigenSolver< Eigen::MatrixXd > es(m_norm_laplacian);//m_norm_lapacian is symetric
  // See Core/util/Constants.h
  auto res = es.info();
  assert(res == Eigen::Success);
  
  Eigen::MatrixXd D = es.eigenvalues().asDiagonal();
  m_eigenvecs_sorted = es.eigenvectors();
  m_eigenvals_sorted = es.eigenvalues();

  // https://eigen.tuxfamily.org/dox-devel/structEigen_1_1IOFormat.html
  Eigen::IOFormat CommaInitFmt(Eigen::StreamPrecision, Eigen::DontAlignCols, ", ", ", ", "", "", "", "");
  
  if (Self::s_verbose){
  std::cout << m_eigenvals_sorted.format(CommaInitFmt) << "\n";
    // std::cout << m_eigenvecs_sorted << "\n";
  }
}


template <class GraphType>
void T_Spectral_clustering<GraphType>::compute_unit_vectors(unsigned k)
{
  unsigned i, j;

  m_unit_vecs_Rk.resize(m_num_vertices); // resize: reserve + set size to n
  Eigen::VectorXd unit_vec_k(k);

  for(i=0; i<m_num_vertices;i++){
    for(j=0; j < k;j++)
      unit_vec_k(j)   = m_eigenvecs_sorted(i, j); // individual vector in R^k
    unit_vec_k.normalize();
    m_unit_vecs_Rk[i] = unit_vec_k;
  }
}

  // two modes: return the clusters in p_cluster, or dump them into a file
template <class GraphType>
typename T_Spectral_clustering<GraphType>::K_means_scores T_Spectral_clustering<GraphType>::run_k_means(unsigned k, std::vector<std::size_t>* p_clusters){
  compute_unit_vectors(k);

  K_means_Sd km;
  std::vector<std::size_t>* l_clusters = NULL;// for each point: index of its cluster

  // prepare the DS used for the output
  if (p_clusters  == NULL)
    l_clusters = new std::vector<std::size_t>;
  else
    l_clusters = p_clusters;

  km.set_k(k);
  km.set_mode("plusplus");// km.set_mode("random");
  km.set_verbose(Self::s_verbose);
  km(m_unit_vecs_Rk.begin(), m_unit_vecs_Rk.end(), std::back_inserter(*l_clusters));
  km.get_clustering_scores(m_unit_vecs_Rk.begin(), m_unit_vecs_Rk.end());

  // p_cluster is NULL: dump cluster indices into file
  if (p_clusters  == NULL){
    //char clusters_fn[20];
    //sprintf(clusters_fn, "spectral-clust-clusters_k%03d.txt", k);
    //std::ofstream out_clusters(clusters_fn);
    
    boost::format fmt = boost::format("spectral-clust-clusters_k%03d.txt")  % k ;
    std::string clusters_fn = fmt.str();
    std::ofstream out_clusters(clusters_fn.c_str());
    
    km.dump_clusters(l_clusters->begin(), l_clusters->end(), out_clusters);
    out_clusters.close();
  }

  // retrieve centers of masses, and compe the sum of intra clusters variances
  //std::vector<typename K_means_Sd::Center_of_mass> centers;
  //km.get_centers_of_mass(m_unit_vecs_Rk.begin(), m_unit_vecs_Rk.end(), std::back_inserter(centers));
  // char centers_fn[20];
  // sprintf(centers_fn, "centers_%03d.txt", k);
  // std::ofstream out_centers(centers_fn);
  // km.dump_centers(centers.begin(), centers.end(), out_centers);
  // out_centers.close();

  if (p_clusters  == NULL)
    delete l_clusters;

  // stdev of distances to centers + ration of distances to first 2 NN
  return km.get_clustering_scores(m_unit_vecs_Rk.begin(), m_unit_vecs_Rk.end()); // , centers);
}


  }//end namespace GT
}//end namespace SBL


#endif
