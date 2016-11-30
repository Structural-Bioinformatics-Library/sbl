// Copyright (c) 2008-2016 Inria Sophia Antipolis - Méditerranée (France).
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
// Author(s)     : Frédéric Cazals
//                 Tom Dreyfus
// Contact       : sbl-contact@inria.fr
//                
//
#ifndef _SBL_GT_CLUSTER_ENGINE_MORSE_THEORY_BASED_HPP_
#define _SBL_GT_CLUSTER_ENGINE_MORSE_THEORY_BASED_HPP_


/**
   \file Cluster_engine_Morse_theory_based.hpp

   \brief Morse theory based clustering engine.

   \author Frederic Cazals, Tom Dreyfus

   \details 

   <b>Namespace</b>: Modules\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :

 */

#ifndef _STL_VECTOR_
#define _STL_VECTOR_
#include <vector>
#endif

#ifndef _STL_SET_
#define _STL_SET_
#include <set>
#endif

#ifndef _STL_FSTREAM_
#define _STL_FSTREAM_
#include <fstream> 
#endif

#ifndef _STL_IOSTREAM_
#define _STL_IOSTREAM_
#include <iostream> 
#endif

#ifndef _BOOST_GRAPH_ADJACENCY_LIST_HPP_
#define _BOOST_GRAPH_ADJACENCY_LIST_HPP_
#include <boost/graph/adjacency_list.hpp> 
#endif

#ifndef _SBL_GT_NEAREST_NEIGHBORS_GRAPH_BUILDER_HPP_
#include <SBL/GT/Nearest_neighbors_graph_builder.hpp>
#endif

#ifndef _SBL_GT_MORSE_SMALE_WITTEN_CHAIN_COMPLEX_FROM_NNG_BUILDER_HPP_
#include <SBL/GT/Morse_Smale_Witten_chain_complex_from_NNG_builder.hpp>
#endif

#ifndef _SBL_GT_MORSE_THEORY_BASED_ANALYZER_HPP_
#include <SBL/GT/Morse_theory_based_analyzer.hpp>
#endif

#ifndef _BOOST_PROGRAM_OPTIONS_HPP_
#define _BOOST_PROGRAM_OPTIONS_HPP_
#include <boost/program_options.hpp>
#endif

#ifndef _BOOST_GRAPH_CONNECTED_COMPONENTS_HPP_
#define _BOOST_GRAPH_CONNECTED_COMPONENTS_HPP_
#include <boost/graph/connected_components.hpp>
#endif

namespace SBL
{

  namespace GT
  {

    template <class PointType, class DistanceFunction, template <class D> class TNNQuery, template <class G> class TGetDensity>
    class T_Cluster_engine_Morse_theory_based;
           
    /**
       \sbl_add_package_main_class{Cluster_engines, T_Cluster_engine_Morse_theory_based,
       Morse theory based clustering algorithm,
       
       \details 

      \tparam PointType Representation of a geometrical point.

      \tparam NNQuery Nearest neighbors engine.

      \tparam TGetDensity Template functor returning the density of a point in a nearest neighbor graph.

       }
    */
    template <class PointType, class DistanceFunction, template <class D> class TNNQuery, template <class G> class TGetDensity>
    class T_Cluster_engine_Morse_theory_based
    {

      //Types
      
    public:

      typedef T_Cluster_engine_Morse_theory_based<PointType, DistanceFunction, TNNQuery, TGetDensity>  Self;

      typedef PointType                                                 Point;

      typedef boost::adjacency_list<boost::vecS,
				    boost::vecS,
				    boost::undirectedS,
				    Point,
				    boost::property<boost::edge_weight_t, double> >
      Graph;

      class Distance
      {
      public:
	typedef double                            FT;
	typedef typename Graph::vertex_descriptor Point;
      private:
	Graph* m_G;
      public:
	inline Distance(Graph& G) : m_G(&G) {}
	inline Distance(void) : m_G(NULL) {}
	inline FT operator()(const Point& p, const Point& q)const
	{
	  return DistanceFunction()((*this->m_G)[p], (*this->m_G)[q]);
	}
      };
      
      typedef TNNQuery<Distance>                                        NN_query;

      typedef typename Distance::FT                                     FT;
      
      typedef TGetDensity<Graph>                                        Get_density;
      
      typedef SBL::GT::Nearest_neighbors_graph_builder                  NNG_builder;
      
      typedef SBL::GT::T_Morse_Smale_Witten_chain_complex_from_NNG_builder
      <Graph, Get_density>                                              MSW_builder;
      
      typedef typename MSW_builder::Morse_Smale_Witten_chain_complex    MSW_chain_complex;
      
      typedef SBL::GT::T_Morse_theory_based_analyzer<MSW_chain_complex> MTB_analyzer;

      //! \name Attributes
      //! @{

    private:

      static unsigned          s_number_of_neighbors;

      static FT                s_range_of_neighbors;

      static unsigned          s_is_connected;
      
      static FT                s_persistence_threshold;

      Graph*                   m_G;

      Get_density*             m_density;

      MSW_chain_complex*       m_msw;
      
      MTB_analyzer*            m_analyzer;
      
      //! @}
      //! \name Constructors
      //! @{

    public:
      
      inline T_Cluster_engine_Morse_theory_based(void);
      
      //! @}
      //! \name Functor
      //! @{

    public:

      template <class InputIterator, class OutputIterator>
      inline OutputIterator operator()(InputIterator begin, InputIterator end, OutputIterator out);
      
      //! @}
      //! \name Internal Methods
      //! @{

    public:
                 
      template <class InputIterator>
      inline void set_cluster_number(InputIterator begin, InputIterator end, unsigned i, std::vector<int>& clusters)const;
      
      inline bool is_nng_connected(const Graph& G)const;

      //! @}
      //! \name Print
      //! @{

    public:

      // Write clusters and centers to files
      template <class InputIterator>
      inline std::ostream& dump_clusters(InputIterator begin, InputIterator end, std::ostream& out)const;
            
      template <class PointsIterator, class ClustersIterator>
      inline void report(PointsIterator p_begin, PointsIterator p_end, ClustersIterator c_begin, ClustersIterator c_end, const std::string& prefix)const;
      
      //! @}
      //! \name Command line options
      //! @{

    public:
      
      static inline void set_number_of_neighbors(unsigned n);

      template <class OptionsDescription>
      static inline void add_options(OptionsDescription& options);
      
      static inline bool check_options(std::string& message);
      
      static inline std::string get_output_prefix(void);
      
      //! @}
      
    };//end class T_Cluster_engine_Morse_theory_based

    // Implementation

    template <class PointType, class DistanceFunction, template <class D> class TNNQuery, template <class G> class TGetDensity>
    unsigned
    T_Cluster_engine_Morse_theory_based<PointType, DistanceFunction, TNNQuery, TGetDensity>::s_number_of_neighbors = 0;

    template <class PointType, class DistanceFunction, template <class D> class TNNQuery, template <class G> class TGetDensity>
    typename T_Cluster_engine_Morse_theory_based<PointType, DistanceFunction, TNNQuery, TGetDensity>::FT
    T_Cluster_engine_Morse_theory_based<PointType, DistanceFunction, TNNQuery, TGetDensity>::s_range_of_neighbors = 0;

    template <class PointType, class DistanceFunction, template <class D> class TNNQuery, template <class G> class TGetDensity>
    unsigned
    T_Cluster_engine_Morse_theory_based<PointType, DistanceFunction, TNNQuery, TGetDensity>::s_is_connected = 0;
    
    template <class PointType, class DistanceFunction, template <class D> class TNNQuery, template <class G> class TGetDensity>
    typename T_Cluster_engine_Morse_theory_based<PointType, DistanceFunction, TNNQuery, TGetDensity>::FT
    T_Cluster_engine_Morse_theory_based<PointType, DistanceFunction, TNNQuery, TGetDensity>::s_persistence_threshold = -1;

    // Constructor; also runs the calculation
    template <class PointType, class DistanceFunction, template <class D> class TNNQuery, template <class G> class TGetDensity>
    T_Cluster_engine_Morse_theory_based<PointType, DistanceFunction, TNNQuery, TGetDensity>::
    T_Cluster_engine_Morse_theory_based(void)
      : m_G(NULL),
	m_density(NULL),
	m_msw(NULL),
	m_analyzer(NULL)
    {
    }

    // Constructor; also runs the calculation
    template <class PointType, class DistanceFunction, template <class D> class TNNQuery, template <class G> class TGetDensity>
    template <class InputIterator, class OutputIterator>
    OutputIterator
    T_Cluster_engine_Morse_theory_based<PointType, DistanceFunction, TNNQuery, TGetDensity>::
    operator()(InputIterator begin, InputIterator end, OutputIterator out)
    {
      //Building the NNG
      if(this->m_G != NULL)
	delete this->m_G;
      this->m_G = new Graph();

      //First, fil G with vertices, one per point
      NNG_builder nng_builder;
      nng_builder(begin, end, *this->m_G);

      //Then add the edges
      Distance dist(*this->m_G);
      NN_query query(dist);
      //Set the query options
      if(Self::s_number_of_neighbors > 0)
	{
	  query.set_query_type(NN_query::ANN_BY_K);
	  query.set_number_of_neighbors(Self::s_number_of_neighbors);
	}
      else
	{
	  query.set_query_type(NN_query::ANN_BY_RANGE);
	  query.set_range(Self::s_range_of_neighbors);
	}

      //Build the query engine
      query.insert(boost::vertices(*this->m_G).first, boost::vertices(*this->m_G).second);
      //Build the edges of NNG
      nng_builder(query, *this->m_G);

      //If connected option, add edges until it is connected.
      if(Self::s_is_connected > 0)
	{  
	  unsigned start = Self::s_number_of_neighbors;
	  if(start == 0)
	    {
	      for(typename boost::graph_traits<Graph>::vertex_iterator 
		    it = boost::vertices(*this->m_G).first; it != boost::vertices(*this->m_G).second; it++)
		if(start == 0 || boost::out_degree(*it, *this->m_G) < start)
		  start = boost::out_degree(*it, *this->m_G);
	    }
	  
	  query.set_query_type(NN_query::ANN_BY_K);
	  unsigned i = start + 1;
	  while(!this->is_nng_connected(*this->m_G) && i <= Self::s_is_connected)
	    {
	      query.insert(boost::vertices(*this->m_G).first, boost::vertices(*this->m_G).second);
	      query.set_number_of_neighbors(i);
	      for(typename boost::graph_traits<Graph>::vertex_iterator 
		    it = boost::vertices(*this->m_G).first; it != boost::vertices(*this->m_G).second; it++)
		nng_builder(*it, query, *this->m_G);
	    }
	  i++;
	}//end while

	  
      MSW_builder msw_builder;
      if(this->m_msw != NULL)
	delete this->m_msw;
      this->m_msw = new MSW_chain_complex();
      if(this->m_density != NULL)
	delete this->m_density;
      this->m_density = new Get_density(*this->m_G);
      msw_builder(*this->m_G, *this->m_msw, *this->m_density);

      //Use the analyzer for simplifying the MSW CC
      if(this->m_analyzer != NULL)
	delete this->m_analyzer;
      this->m_analyzer = new MTB_analyzer(*this->m_msw);      
      if(Self::s_persistence_threshold >= 0)
	this->m_analyzer->simplify(Self::s_persistence_threshold);
      
      std::vector<int> clusters(std::distance(begin, end), -1);

      //Get all the points in the basins and attribute an index
      //correspondign to the basin.
      unsigned i = 0;
      std::map<typename MSW_chain_complex::Critical_vertex, unsigned> indices;
      for(typename MSW_chain_complex::Critical_vertices_of_same_index_iterator it = this->m_msw->critical_vertices_begin(0); it != this->m_msw->critical_vertices_end(0); it++, i++)
	{
	  clusters[this->m_msw->get_critical_point(*it)] = i;
	  typename MSW_chain_complex::Stable_manifold& sm = this->m_msw->get_stable_manifold(*it);
	  this->set_cluster_number(sm.begin(), sm.end(), i, clusters);
	  indices[*it] = i;
	}

      //Do not forget the saddles and their stable manifold ! Add them
      //to their lowest incident basin.
      for(typename MSW_chain_complex::Critical_vertices_of_same_index_iterator it = this->m_msw->critical_vertices_begin(1); it != this->m_msw->critical_vertices_end(1); it++)
	{
	  typename MSW_chain_complex::Stable_manifold& sm = this->m_msw->get_stable_manifold(*it);
	  typename MSW_chain_complex::Critical_vertex min = *it;
	  for(typename MSW_chain_complex::Cofaces_iterator jt = this->m_msw->cofaces_begin(*it); jt != this->m_msw->cofaces_end(*it); jt++)
	    if(min == *it || this->m_msw->get_Morse_function_value(*jt) < this->m_msw->get_Morse_function_value(min))
	      min = *jt;
	  
	  clusters[this->m_msw->get_critical_point(*it)] = indices[min];
	  this->set_cluster_number(sm.begin(), sm.end(), indices[min], clusters);
	}
	
      return std::copy(clusters.begin(), clusters.end(), out);
    }

    template <class PointType, class DistanceFunction, template <class D> class TNNQuery, template <class G> class TGetDensity>
    template <class InputIterator>
    void
    T_Cluster_engine_Morse_theory_based<PointType, DistanceFunction, TNNQuery, TGetDensity>::
    set_cluster_number(InputIterator begin, InputIterator end, unsigned i, std::vector<int>& clusters)const
    {
      for(InputIterator it = begin; it != end; it++)
	clusters[*it] = i;
    }

    template <class PointType, class DistanceFunction, template <class D> class TNNQuery, template <class G> class TGetDensity>
    bool
    T_Cluster_engine_Morse_theory_based<PointType, DistanceFunction, TNNQuery, TGetDensity>::
    is_nng_connected(const Graph& G)const
    {
      std::vector<int> component(boost::num_vertices(G));
      return boost::connected_components(G, &component[0]) == 1;
    }  

    // Write clusters and centers to files
    template <class PointType, class DistanceFunction, template <class D> class TNNQuery, template <class G> class TGetDensity>
    template <class InputIterator>
    std::ostream&
    T_Cluster_engine_Morse_theory_based<PointType, DistanceFunction, TNNQuery, TGetDensity>::
    dump_clusters(InputIterator begin, InputIterator end, std::ostream& out)const
    {
      std::size_t i = 0;
      for(InputIterator it = begin; it != end; it++, i++)
	out << *it << std::endl;

      return out;
    }
    
    template <class PointType, class DistanceFunction, template <class D> class TNNQuery, template <class G> class TGetDensity>
    template <class PointsIterator, class ClustersIterator>
    void
    T_Cluster_engine_Morse_theory_based<PointType, DistanceFunction, TNNQuery, TGetDensity>::
    report(PointsIterator p_begin, PointsIterator p_end, ClustersIterator c_begin, ClustersIterator c_end, const std::string& prefix)const
    {
      std::string out_filename = prefix + "_persistence_diagram.txt";
      std::ofstream out(out_filename.c_str());
      //First plot the infinite persistent minima
      //add infinity
      std::vector<typename boost::graph_traits<typename MTB_analyzer::Disconnectivity_forest>::vertex_descriptor> minima;
      this->m_analyzer->get_infinite_persistent_critical_vertices(std::back_inserter(minima));
      for(unsigned i = 0; i < minima.size(); i++)
	{
	  out << this->m_analyzer->get_point(minima[i])
	      << " -inf "
	      << -this->m_analyzer->get_Morse_function_value(minima[i])
	      << std::endl;
	}
	
      //Then plot the other minima by decreasing persistence
      for(typename MTB_analyzer::Persistence_diagram::const_reverse_iterator it = this->m_analyzer->get_persistence_diagram().rbegin();  
	  it != this->m_analyzer->get_persistence_diagram().rend(); it++)
	out << this->m_analyzer->get_point((*it).first)
	    << " "
	    << -this->m_analyzer->get_Morse_function_value((*it).first)
	    << " "
	    << -this->m_analyzer->get_Morse_function_value((*it).second)  
	    << std::endl;
      out.close();

      //Plot the graph as txt file
      std::string points_filename = prefix + "_msw_points.txt";
      std::ofstream pout(points_filename.c_str());
      std::string centers_filename = prefix + "_centers.txt";
      std::ofstream ceout(centers_filename.c_str());
      std::string weights_filename = prefix + "_msw_weights.txt";
      std::ofstream wout(weights_filename.c_str());
      std::map<typename MSW_chain_complex::Critical_vertex, unsigned> indices;
      unsigned i = 0;
      for(typename MSW_chain_complex::Critical_vertices_iterator
	    it = this->m_msw->critical_vertices_begin();
	  it != this->m_msw->critical_vertices_end();
	  it++, i++)
	{
	  pout << (*this->m_G)[this->m_msw->get_critical_point(*it)] << std::endl;
	  if(this->m_msw->get_Morse_index(*it) == 0)
	    ceout << (*this->m_G)[this->m_msw->get_critical_point(*it)] << std::endl;
	  wout << (this->m_msw->get_stable_manifold(*it).size() + 1) << std::endl;
	  indices.insert(std::make_pair(*it, i));
	}
      pout.close();
      wout.close();
      ceout.close();
      
      std::string edges_filename = prefix + "_msw_edges.txt";
      std::ofstream eout(edges_filename.c_str());
      for(typename MSW_chain_complex::Directed_acyclic_graph::Edges_iterator
	    it = this->m_msw->get_directed_acyclic_graph().edges_begin();
	  it != this->m_msw->get_directed_acyclic_graph().edges_end();
	  it++)
	{
	  eout << indices[this->m_msw->get_directed_acyclic_graph().get_parent(*it)]
	       << " "
	       << indices[this->m_msw->get_directed_acyclic_graph().get_child(*it)]
	       << std::endl;
	}
      eout.close();

      
    }
      

    template <class PointType, class DistanceFunction, template <class D> class TNNQuery, template <class G> class TGetDensity>
    void
    T_Cluster_engine_Morse_theory_based<PointType, DistanceFunction, TNNQuery, TGetDensity>::
    set_number_of_neighbors(unsigned n)
    {
      Self::s_number_of_neighbors = n;
    }
    
    template <class PointType, class DistanceFunction, template <class D> class TNNQuery, template <class G> class TGetDensity>
    template <class OptionsDescription>
    void
    T_Cluster_engine_Morse_theory_based<PointType, DistanceFunction, TNNQuery, TGetDensity>::
    add_options(OptionsDescription& options)
    {
      options.add_options()
	("num-neighbors", boost::program_options::value<unsigned>(&Self::s_number_of_neighbors),"Target number  of neighbors for each vertex.")
	("distance-range", boost::program_options::value<FT>(&Self::s_range_of_neighbors),"Distance range specification.")
	("nng-connected", boost::program_options::value<unsigned>(&Self::s_is_connected),"Attempt connecting the NNG by iteratively increasing the number of neighbors; halt if NNG is connected, or if the prescribed num of neighbors is reached.")
	("persistence-threshold", boost::program_options::value<FT>(&Self::s_persistence_threshold)->default_value(-1, "-1"),"Persistence threshold (default -1, i.e no persistence).");

    }

    template <class PointType, class DistanceFunction, template <class D> class TNNQuery, template <class G> class TGetDensity>
    bool
    T_Cluster_engine_Morse_theory_based<PointType, DistanceFunction, TNNQuery, TGetDensity>::
    check_options(std::string& message)
    {
      std::ostringstream oss;
      if(Self::s_number_of_neighbors > 0 && Self::s_range_of_neighbors > 0)
	{
	  message = "Error: select only one method: by number or by range";
	  return false;
	}
      if(Self::s_range_of_neighbors < 0)
	{
	  message = "Error: range should be a positive value";
	  return false;
	}
      
      return true;
    }

    template <class PointType, class DistanceFunction, template <class D> class TNNQuery, template <class G> class TGetDensity>
    std::string
    T_Cluster_engine_Morse_theory_based<PointType, DistanceFunction, TNNQuery, TGetDensity>::
    get_output_prefix(void)
    {
      std::string prefix = "";
      
      if(Self::s_number_of_neighbors > 0)
	{
	  std::ostringstream nb_oss;
	  nb_oss << Self::s_number_of_neighbors;
	  prefix += "_number_neighbors_" + nb_oss.str() + "_";
	}
      if(Self::s_range_of_neighbors > 0)
	{
	  std::ostringstream nb_oss;
	  nb_oss << Self::s_range_of_neighbors;
	  prefix += "_range_neighbors_" + nb_oss.str() + "_";
	}
      if(Self::s_is_connected > 0)
	{
	  std::ostringstream nb_oss;
	  nb_oss << Self::s_is_connected;
	  prefix += "_nng_connected_" + nb_oss.str() + "_";
	}
      if(Self::s_persistence_threshold >= 0)
	{
	  std::ostringstream threshold_oss;
	  threshold_oss << Self::s_persistence_threshold;
	  std::string threshold = threshold_oss.str();
	  std::size_t i = threshold.find_first_of('.');
	  if(i != std::string::npos)
	    threshold = threshold.replace(i, 1, "dot");
	  prefix += "_persistence_" + threshold + "_";
	}
      
      return prefix;
    }

  }//end namespace GT
  
}//end namespace SBL

#endif
