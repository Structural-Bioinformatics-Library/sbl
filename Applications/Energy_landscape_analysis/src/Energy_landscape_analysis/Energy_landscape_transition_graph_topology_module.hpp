// Copyright (c) 2008-2014 Inria Sophia Antipolis - Méditerranée (France).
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
//                 Tom Dreyfus <tom.dreyfus@inria.fr>
//                 Christine Roth <christine.roth@inria.fr>
//                
//

#ifndef _ENERGY_LANDSCAPE_TRANSITION_GRAPH_TOPOLOGY_MODULE_HPP_
#define _ENERGY_LANDSCAPE_TRANSITION_GRAPH_TOPOLOGY_MODULE_HPP_

/**
   \file Energy_landscape_transition_graph_topology_module.hpp

   \brief Module analyzingthe topology of a transition graph.

   \author Frederic Cazals and Tom Dreyfus and Christine Roth

*/

#ifndef _SBL_MODULES_MODULE_BASE_HPP_
#include <SBL/Modules/Module_base.hpp>
#endif

#ifndef _SBL_GT_BETTI_NUMBERS_1_HPP_
#include <SBL/GT/Betti_numbers_1.hpp>
#endif

#ifndef _BOOST_ARCHIVE_XML_OARCHIVE_HPP_
#define _BOOST_ARCHIVE_XML_OARCHIVE_HPP_
#include <boost/archive/xml_oarchive.hpp>
#endif


#ifndef _BOOST_GRAPH_CONNECTED_COMPONENTS_HPP_
#define _BOOST_GRAPH_CONNECTED_COMPONENTS_HPP_
#include <boost/graph/connected_components.hpp>
#endif

#ifndef _BOOST_PROGRESS_HPP_
#define _BOOST_PROGRESS_HPP_
#include <boost/timer/progress_display.hpp>
#endif

namespace SBL
{
  namespace Modules
  {

    //List of classes
    template<class ModuleTraits>
    class T_Energy_landscape_transition_graph_topology_module;

    /**
       \sbl_add_package_internal_class{Energy_landscape_analysis, 

       \class T_Energy_landscape_transition_graph_topology_module

       \brief Module analyzingthe topology of a transition graph

       \details Module analyzingthe topology of a transition graph

       \tparam ModuleTraits Traits class defining the type Transition_graph_traits defining types related to the transition graph\, and the type Distance defining a functor returning the distance between two conformations.
       }

    */
    template<class ModuleTraits>
    class T_Energy_landscape_transition_graph_topology_module: public SBL::Modules::Module_base
    {

    public:

      typedef T_Energy_landscape_transition_graph_topology_module<ModuleTraits>        Self;

      typedef SBL::Modules::Module_base                                                Base;

      typedef typename ModuleTraits::Transition_graph_traits                           Transition_graph_traits;

      typedef typename ModuleTraits::Distance                                          Distance;
  
    private:

      typedef typename Transition_graph_traits::Graph                                  Transition_graph;

      typedef SBL::GT::T_Betti_numbers_1<Transition_graph>                             Get_Betti_numbers_1;

      typedef typename Get_Betti_numbers_1::result_type                                Betti_numbers_1;

      typedef typename Distance::FT                                                    FT;

      //! \name Attributes
      //! @{

    private:

      //Input Graph
      Transition_graph*            m_G;
  
      Betti_numbers_1              m_betti_numbers_total;

      std::vector<unsigned>        m_nb_cycles_per_ccs;

      FT                           m_min_dist;

      FT                           m_med_dist;

      FT                           m_max_dist; 

      std::vector<unsigned>        m_nb_edges_per_vertex;

      std::map<unsigned, unsigned> m_nb_bananas_per_minimum;

      unsigned                     m_nb_bananas_in_largest_cc;

      unsigned                     m_nb_vertices;

      unsigned                     m_nb_edges;                   

      std::vector<FT>              m_weights;

      //! @}
      //! \name Constructors / Destructors
      //! @{

    public:

      // Third, re-implement the required functions, which are virtual in the base class

      //Construction by initializing the Base class: there is no argument given to
      //the constructor of the base class, meaning that there is no command line option associated to this module
      inline T_Energy_landscape_transition_graph_topology_module(void);

      inline T_Energy_landscape_transition_graph_topology_module(const Self& other);

      //! @}
      //! \name Input Accessors
      //! @{
    
    public:
  
      inline Transition_graph*& get_transition_graph(void);

      //! @}
      //! \name Mandatory Requirements
      //! @{
    
    public:

      //! \copydoc SBL::Modules::Module_base::run
      inline void run(unsigned verbose, std::ostream& out) override;

      //! \copydoc SBL::Modules::Module_base::is_runnable
      inline bool is_runnable(void) const override;

      //! \copydoc SBL::Modules::Module_base::statistics
      inline void statistics(std::ostream& out) override;

      //! \copydoc SBL::Modules::Module_base::clone
      inline Self* clone(void)const;

      //! \copydoc SBL::Modules::Module_base::get_name
      inline std::string get_name(void) const override;

      //! @}
      //! \name Optional Requirements
      //! @{    
    
    public:

      //Reimplement the report method of the base class
      inline void report(const std::string& prefix) override;

      //! @}

    };//end class T_Energy_landscape_transition_graph_topology_module

    //Implementation
  
    template<class ModuleTraits>
    T_Energy_landscape_transition_graph_topology_module<ModuleTraits>::
    T_Energy_landscape_transition_graph_topology_module(void)  
      : m_G(NULL),
	m_min_dist(0),
	m_med_dist(0),
	m_max_dist(0),
	m_nb_edges_per_vertex(),
	m_nb_bananas_per_minimum(),
	m_nb_bananas_in_largest_cc(0),
	m_nb_vertices(0),
	m_nb_edges(0),
	m_weights()
    {
    }
  
    template<class ModuleTraits>
    T_Energy_landscape_transition_graph_topology_module<ModuleTraits>::
    T_Energy_landscape_transition_graph_topology_module(const Self& other)  
      : m_G(NULL),
	m_min_dist(0),
	m_med_dist(0),
	m_max_dist(0),
	m_nb_edges_per_vertex(),
	m_nb_bananas_per_minimum(),
	m_nb_bananas_in_largest_cc(0),
	m_nb_vertices(0),
	m_nb_edges(0),
	m_weights()
    {
    }
  
    template<class ModuleTraits>
    typename T_Energy_landscape_transition_graph_topology_module<ModuleTraits>::Transition_graph*&
    T_Energy_landscape_transition_graph_topology_module<ModuleTraits>::
    get_transition_graph(void)
    {
      return this->m_G;
    }
  
    template<class ModuleTraits>
    void
    T_Energy_landscape_transition_graph_topology_module<ModuleTraits>::
    run(unsigned verbose, std::ostream& out)
    {
      this->m_nb_cycles_per_ccs.clear();
      this->m_nb_edges_per_vertex.clear();
      this->m_nb_bananas_per_minimum.clear();
      this->m_nb_bananas_in_largest_cc = 0;
      this->m_nb_vertices = 0;
      this->m_nb_edges = 0;
      this->m_min_dist = 0;
      this->m_med_dist = 0;
      this->m_max_dist = 0;
      this->m_weights.clear();

      this->m_nb_vertices = boost::num_vertices(*this->m_G);
      this->m_nb_edges    = boost::num_edges(*this->m_G);
      for(typename boost::graph_traits<Transition_graph>::vertex_iterator it = boost::vertices(*this->m_G).first; it != boost::vertices(*this->m_G).second; it++)
	{
	  this->m_nb_edges_per_vertex.push_back(boost::out_degree(*it, *this->m_G));
	  this->m_weights.push_back(Transition_graph_traits::get_weight(*this->m_G, *it));
	}
      std::sort(this->m_nb_edges_per_vertex.begin(), this->m_nb_edges_per_vertex.end());
      std::sort(this->m_weights.begin(), this->m_weights.end());
	  
      //distances works
      std::vector<FT> distances;

      if(verbose)
	{
	  out << "Computing the distances..." << std::endl;
	  boost::timer::progress_display show_progress_distances(boost::num_edges(*this->m_G), out); 
	  for(typename boost::graph_traits<Transition_graph>::edge_iterator it = boost::edges(*this->m_G).first; it != boost::edges(*this->m_G).second; it++)
	    {
	      distances.push_back(Distance()((*this->m_G)[boost::source(*it, *this->m_G)],
					     (*this->m_G)[boost::target(*it, *this->m_G)]));
	      ++show_progress_distances;
	    }
	}
      else
	for(typename boost::graph_traits<Transition_graph>::edge_iterator it = boost::edges(*this->m_G).first; it != boost::edges(*this->m_G).second; it++)
	  distances.push_back(Distance()((*this->m_G)[boost::source(*it, *this->m_G)], (*this->m_G)[boost::target(*it, *this->m_G)]));

      if(verbose)
	out << "Sorting the distances..." << std::endl;
      std::sort(distances.begin(), distances.end());
      assert(!distances.empty());
      this->m_min_dist = distances.front();
      this->m_med_dist = distances[distances.size()/2];
      this->m_max_dist = distances.back();
      
      if(verbose)
	out << "Computing number of connected components and cycles..." << std::endl;

      //Betti works
      this->m_betti_numbers_total = Get_Betti_numbers_1()(*this->m_G);

      if(boost::get<0>(this->m_betti_numbers_total) == 1)
	return;

      // Sequel: case of multiple connected components:
      // * one subgraph defined for each
      // * analysis on a per connected component case
      if(verbose) out << "Creating connected components..." << std::endl;

      std::vector<int> components(boost::num_vertices(*this->m_G));
      boost::connected_components(*this->m_G, &components[0]);

      std::vector<Transition_graph> subgraphs(boost::get<0>(this->m_betti_numbers_total));
      
      std::vector<int> map_vertex_to_subgraph(boost::num_vertices(*this->m_G), -1);
      unsigned largest_cc = components[0];

      // vertices assigned to subgraphs
      for(unsigned i = 0; i < components.size(); i++){
	  map_vertex_to_subgraph[i] = boost::add_vertex(subgraphs[components[i] ]);
	  if(boost::num_vertices(subgraphs[components[i]]) > boost::num_vertices(subgraphs[largest_cc]))
	    largest_cc = components[i];
	}

      // edges assigned to subgraphs
      for(typename boost::graph_traits<Transition_graph>::edge_iterator it = boost::edges(*this->m_G).first; it != boost::edges(*this->m_G).second; it++){
	  assert(map_vertex_to_subgraph[boost::source(*it, *this->m_G)] >= 0);
	  assert(map_vertex_to_subgraph[boost::target(*it, *this->m_G)] >= 0);
	  assert(components[boost::source(*it, *this->m_G)] == components[boost::target(*it, *this->m_G)]);
	  boost::add_edge(map_vertex_to_subgraph[boost::source(*it, *this->m_G)],
			  map_vertex_to_subgraph[boost::target(*it, *this->m_G)],
			  subgraphs[components[boost::source(*it, *this->m_G)] ]);
	}
	
      if(verbose){
	  out << "Computing cycles per connected component" << std::endl;
	  boost::timer::progress_display show_progress_cycles(subgraphs.size(), out); 

	  for(unsigned i = 0; i < subgraphs.size(); i++){
	      Betti_numbers_1 betti = Get_Betti_numbers_1()(subgraphs[i]);
	      assert(boost::get<0>(betti) == 1);
	      this->m_nb_cycles_per_ccs.push_back(boost::get<1>(betti));
	      ++show_progress_cycles;
	    }
	}
      else
	for(unsigned i = 0; i < components.size(); i++)
	  {
	    Betti_numbers_1 betti = Get_Betti_numbers_1()(subgraphs[i]);
	    assert(boost::get<0>(betti) == 1);
	    this->m_nb_cycles_per_ccs.push_back(boost::get<1>(betti));
	  }

      if(verbose)
	out << "Computing number of loops..." << std::endl;

      for(typename Transition_graph_traits::Transition_states_iterator it = Transition_graph_traits::transition_states(*this->m_G).first;
	  it != Transition_graph_traits::transition_states(*this->m_G).second; it++){
	// cycle detected if the two minima attached to this saddle are identical -- same index
        if(Transition_graph_traits::minima(*it, *this->m_G).first == Transition_graph_traits::minima(*it, *this->m_G).second) {
	  // insert min into map, with value 1
	  if(this->m_nb_bananas_per_minimum.find(Transition_graph_traits::minima(*it, *this->m_G).first) == this->m_nb_bananas_per_minimum.end()) {
	   this->m_nb_bananas_per_minimum.insert(std::make_pair(Transition_graph_traits::minima(*it, *this->m_G).first, 1));
    }
	  // increment num of loops for this min
	  else {
	    this->m_nb_bananas_per_minimum[Transition_graph_traits::minima(*it, *this->m_G).first]++;
    }
    }
	if(components[Transition_graph_traits::minima(*it, *this->m_G).first] == largest_cc)
	  this->m_nb_bananas_in_largest_cc++;
      }

    }
  
    template<class ModuleTraits>
    bool
    T_Energy_landscape_transition_graph_topology_module<ModuleTraits>::
    is_runnable(void)const
    {
      return this->m_G != NULL;
    }
  
    template<class ModuleTraits>
    void
    T_Energy_landscape_transition_graph_topology_module<ModuleTraits>::
    statistics(std::ostream& out)
    {
      
      out << "Transition Graph topology and paths statistics..." << std::endl;
      
      double mean = 0;
      for(unsigned i = 0; i < this->m_nb_vertices; i++)
	mean += this->m_nb_edges_per_vertex[i];
      mean /= this->m_nb_vertices;
      out << "Number of vertices: " << this->m_nb_vertices << std::endl;
      out << "Number of edges: " << this->m_nb_edges << std::endl;
      out << "Number of edges per vertex (min, median, mean, max): "
	  << this->m_nb_edges_per_vertex.front() << " "  
	  << this->m_nb_edges_per_vertex[this->m_nb_edges_per_vertex.size()/2] << " "  
	  << mean << " "  
	  << this->m_nb_edges_per_vertex.back() << " "  << std::endl;

      mean = 0;
      for(unsigned i = 0; i < this->m_nb_vertices; i++)
	mean += this->m_weights[i];
      mean /= this->m_nb_vertices;
      out << "Weights over vertices (min, median, mean, max): "
	  << this->m_weights.front() << " "  
	  << this->m_weights[this->m_weights.size()/2] << " "  
	  << mean << " "  
	  << this->m_weights.back() << " "  << std::endl;


      out << "Number of connected components: " << boost::get<0>(this->m_betti_numbers_total) << std::endl;
      out << "Number of cycles i.e. Betti_1: " << boost::get<1>(this->m_betti_numbers_total) << std::endl;
      if(boost::get<0>(this->m_betti_numbers_total) > 1)
	{
	  int max_cycles = 0;
	  out << "Number of cycles per connected component:";
	  for(unsigned i = 0; i < boost::get<0>(this->m_betti_numbers_total); i++)
	    {
	      out << " " << this->m_nb_cycles_per_ccs[i];
	      if(max_cycles < this->m_nb_cycles_per_ccs[i])
		max_cycles = this->m_nb_cycles_per_ccs[i];
	    }
	  out << std::endl;
	  out << "Number of cycles in largest connected component: " << max_cycles << std::endl;
	}

      unsigned nb_bananas = 0;
      for(typename std::map<unsigned, unsigned>::const_iterator 
	    it = this->m_nb_bananas_per_minimum.begin(); it != this->m_nb_bananas_per_minimum.end(); it++)
	nb_bananas += (*it).second;

      out << "Number of loops over one minimum: " << nb_bananas << std::endl;
      out << "Number of minima with loops: " << this->m_nb_bananas_per_minimum.size() << std::endl;
      out << "Number of loops over one minimum in largest connected component: " << this->m_nb_bananas_in_largest_cc << std::endl;

      out << "Distances between samples (min / median / max): " << this->m_min_dist << " "  << this->m_med_dist << " "  << this->m_max_dist << std::endl;
    }
  
    template<class ModuleTraits>
    T_Energy_landscape_transition_graph_topology_module<ModuleTraits>*
    T_Energy_landscape_transition_graph_topology_module<ModuleTraits>::
    clone(void)const
    {
      return new Self(*this);
    }
    
    template<class ModuleTraits>
    std::string
    T_Energy_landscape_transition_graph_topology_module<ModuleTraits>::
    get_name(void)const
    {
      return "Energy_landscape_analysis";
    }
  
    template<class ModuleTraits>
    void
    T_Energy_landscape_transition_graph_topology_module<ModuleTraits>::
    report(const std::string& prefix)
    {
      
      std::ofstream out((prefix + "_topology.xml").c_str());
      boost::archive::xml_oarchive* ar = new boost::archive::xml_oarchive(out);
      
      double mean = 0;
      for(unsigned i = 0; i < this->m_nb_vertices; i++)
	mean += this->m_nb_edges_per_vertex[i];
      mean /= this->m_nb_vertices;
      *ar << boost::serialization::make_nvp("number_of_vertices", this->m_nb_vertices);
      *ar << boost::serialization::make_nvp("number_of_edges", this->m_nb_edges);
      *ar << boost::serialization::make_nvp("min_edges_per_vertex", this->m_nb_edges_per_vertex.front());
      *ar << boost::serialization::make_nvp("max_edges_per_vertex", this->m_nb_edges_per_vertex.back());
      *ar << boost::serialization::make_nvp("median_edges_per_vertex", this->m_nb_edges_per_vertex[this->m_nb_edges_per_vertex.size()]);
      *ar << boost::serialization::make_nvp("mean_edges_per_vertex", mean); 

      std::list<FT> weights(this->m_weights.begin(), this->m_weights.end());
      *ar << boost::serialization::make_nvp("weights", weights); 
      
      *ar << boost::serialization::make_nvp("number_of_connected_components", boost::get<0>(this->m_betti_numbers_total));
      *ar << boost::serialization::make_nvp("number_of_cycles", boost::get<1>(this->m_betti_numbers_total));
      std::list<unsigned> cycles_per_ccs(this->m_nb_cycles_per_ccs.begin(), this->m_nb_cycles_per_ccs.end());
      *ar << boost::serialization::make_nvp("number_of_cycles_per_connected_component", cycles_per_ccs);

      *ar << boost::serialization::make_nvp("min_distances", this->m_min_dist);
      *ar << boost::serialization::make_nvp("max_distances", this->m_max_dist);
      *ar << boost::serialization::make_nvp("median_distances", this->m_med_dist);

      delete ar;
      out.close();
    }

    
  }//end namespace Modules
  
}//end namespace SBL



#endif
