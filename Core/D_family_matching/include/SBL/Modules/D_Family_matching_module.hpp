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
//                 Romain Tetley <romain.tetley@inria.fr>
//                
//                
#ifndef _SBL_MODULES_D_FAMILY_MATCHING_MODULE_HPP_
#define _SBL_MODULES_D_FAMILY_MATCHING_MODULE_HPP_

/**
   \file D_Family_matching_module.hpp

   \brief Module for computing the so called D-Family matching of two clusterings.

   \author Frederic Cazals, Tom Dreyfus and Romain Tetley

   \details 

   <b>Namespace</b>: Modules\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :

 */

#ifndef _SBL_MODULES_MODULE_BASE_HPP_
#include <SBL/Modules/Module_base.hpp>
#endif

#ifndef _BOOST_ARCHIVE_XML_OARCHIVE_HPP_
#define _BOOST_ARCHIVE_XML_OARCHIVE_HPP_
#include <boost/archive/xml_oarchive.hpp>
#endif

#ifndef _BOOST_ARCHIVE_XML_IARCHIVE_HPP_
#define _BOOST_ARCHIVE_XML_IARCHIVE_HPP_
#include <boost/archive/xml_iarchive.hpp>
#endif

#ifndef _BOOST_SERIALIZATION_VECTOR_HPP_
#define _BOOST_SERIALIZATION_VECTOR_HPP_
#include <boost/serialization/vector.hpp>
#endif

#ifndef _BOOST_GRAPH_VISITORS_HPP_
#define _BOOST_GRAPH_VISITORS_HPP_
#include <boost/graph/visitors.hpp>
#endif

#ifndef _BOOST_GRAPH_BREADTH_FIRST_SEARCH_HPP_
#define _BOOST_GRAPH_BREADTH_FIRST_SEARCH_HPP_
#include <boost/graph/breadth_first_search.hpp>
#endif

#ifndef _BOOST_GRAPH_CONNECTED_COMPONENTS_HPP_
#define _BOOST_GRAPH_CONNECTED_COMPONENTS_HPP_
#include <boost/graph/connected_components.hpp>
#endif

#ifndef _LIMITS_
#define _LIMITS_
#include <limits>       // std::numeric_limits
#endif

namespace SBL
{
  namespace Modules
  {

    //List of classes
    template <class ModuleTraits, template<class G = typename ModuleTraits::Graph> class TSolutionComputer>
    class T_D_Family_matching_module;


    template <class ModuleTraits, template<class G = typename ModuleTraits::Graph> class TSolutionComputer>
    class T_D_Family_matching_module : public SBL::Modules::Module_base
    {

    public:

      typedef T_D_Family_matching_module<ModuleTraits, TSolutionComputer>     Self;

      typedef SBL::Modules::Module_base                                       Base;

      typedef typename ModuleTraits::Graph                                    Graph;

      //! The algorithm used to compute a solution to the problem
      typedef TSolutionComputer<Graph>                                        Solution_computer;
  
      typedef typename boost::graph_traits<Graph>::vertex_descriptor          Graph_vertex;

      //! A part of the bipartite graph
      typedef typename std::vector<Graph_vertex>                              Graph_part;

      typedef typename ModuleTraits::Edge_weight_property                     Edge_weight_property;

      typedef typename ModuleTraits::Cluster_writer                           Cluster_writer;

      typedef typename ModuleTraits::Edge_weight_writer                       Edge_weight_writer;

      typedef typename boost::property_map<Graph, boost::edge_weight_t>::type Edge_weight_map;
  
      typedef typename Solution_computer::Solution_type                       Solution_type;
  
    private:

      // A bipartite graph modeling an instance of the problem
      Graph*                 m_graph;

      //! A black box to compute the solution
      Solution_computer*     m_computer;

      //! The score of the solution
      unsigned               m_solution_score;

      //! The diameter of the original graph
      unsigned               m_graph_diameter;

      //! The number of connected components of the orignal graph
      unsigned               m_num_connected_components;

      //! Vector containing statistics for all the solutions computed (only relevant in some cases)
      Solution_type          m_d_solutions;

      //! The maximum degree allowed in each meta-cluster component
      static unsigned        s_D;


    public:

      T_D_Family_matching_module(void);

      T_D_Family_matching_module(const Self& other);
  
      inline Self* clone(void)const;
  
      //! \copydoc SBL::Modules::Module_base::run
      inline void run(unsigned verbose, std::ostream& out);

      //! \copydoc SBL::Modules::Module_base::is_runnable
      inline bool is_runnable() const;

      //! \copydoc SBL::Module_base::Module_base::add_options
      inline boost::program_options::options_description add_options(void)const;

      //! \copydoc SBL::Module_base::Module_base::check_options
      inline bool check_options(std::string& message)const;

      //! \copydoc SBL::Modules::Module_base::statistics
      inline void statistics(std::ostream& out){std::cout << "Statistics: to be implemented" << std::endl; };

      inline std::string get_name(void) const {return "D_Family_matching"; };

      //! Serialize
      template <class Archive>
      inline void serialize(Archive& ar, const unsigned BOOST_PFTO int version);

      //! Print solution graph
      inline void print_graph(std::ofstream& out);

      inline Graph*& get_graph();

      inline void write_meta_cluster_mapping(std::ofstream& out, unsigned clustering_index); 

    private:

      inline void update_d_solutions(unsigned D, unsigned score);

      inline void find_D_family_matching();

  
      inline void compute_graph_statistics();
    
    };//end class T_D_Family_matching_module

    //Implementation

    template <class ModuleTraits, template<class G = typename ModuleTraits::Graph> class TSolutionComputer>
    unsigned T_D_Family_matching_module<ModuleTraits, TSolutionComputer>::s_D = 1;

    //! \cond INTERNAL_PUBLIC_METHODS

    template <class ModuleTraits, template<class G = typename ModuleTraits::Graph> class TSolutionComputer>
    T_D_Family_matching_module<ModuleTraits, TSolutionComputer>::
    T_D_Family_matching_module(void)
      : Base()
    {
    }

    template <class ModuleTraits, template<class G = typename ModuleTraits::Graph> class TSolutionComputer>
    T_D_Family_matching_module<ModuleTraits, TSolutionComputer>::
    T_D_Family_matching_module(const Self& other)
      : Base(other)
    {
    }


    template <class ModuleTraits, template<class G = typename ModuleTraits::Graph> class TSolutionComputer>
    T_D_Family_matching_module<ModuleTraits, TSolutionComputer>*
    T_D_Family_matching_module<ModuleTraits, TSolutionComputer>::
    clone(void)const
    {
      return new Self(*this);
    };

    template <class ModuleTraits, template<class G = typename ModuleTraits::Graph> class TSolutionComputer>
    bool
    T_D_Family_matching_module<ModuleTraits, TSolutionComputer>::
    is_runnable() const
    {
      return boost::num_vertices(*this->m_graph) > 0;
    };


    template <class ModuleTraits, template<class G = typename ModuleTraits::Graph> class TSolutionComputer>
    void
    T_D_Family_matching_module<ModuleTraits, TSolutionComputer>::
    run(unsigned verbose, std::ostream& out)
    {
 
      this->compute_graph_statistics();

      std::cout << "Starting search" << std::endl;
      this->find_D_family_matching();
    }

    template <class ModuleTraits, template<class G = typename ModuleTraits::Graph> class TSolutionComputer>
    typename T_D_Family_matching_module<ModuleTraits, TSolutionComputer>::Graph*&
    T_D_Family_matching_module<ModuleTraits, TSolutionComputer>::
    get_graph()
    {
      return this->m_graph;
    };


    template <class ModuleTraits, template<class G = typename ModuleTraits::Graph> class TSolutionComputer>
    void
    T_D_Family_matching_module<ModuleTraits, TSolutionComputer>::
    compute_graph_statistics()
    {
      std::vector<Graph_vertex> p(boost::num_vertices(*this->m_graph));
      std::vector<unsigned> w(boost::num_edges(*this->m_graph), 1);
      typename boost::graph_traits <Graph>::vertex_iterator vi, vend;
      unsigned diameter = 0;     
    
      for (boost::tie(vi, vend) = boost::vertices(*this->m_graph); vi != vend; ++vi) {
        typename boost::graph_traits<Graph>::vertices_size_type d[boost::num_vertices(*this->m_graph)];
        std::fill_n(d, boost::num_vertices(*this->m_graph), 0);
    
        boost::breadth_first_search
          (*this->m_graph, *vi,
           boost::visitor(boost::make_bfs_visitor
                          (boost::record_distances
                           (d, boost::on_tree_edge())
                           )
                          )
           );
    
        for(unsigned i = 0; i < boost::num_vertices(*this->m_graph); i++)
          {
            if (d[i] > diameter) diameter = d[i];
          }
    
      }
  
      this->m_graph_diameter = diameter;

      std::vector<unsigned> components(boost::num_vertices(*this->m_graph));
      unsigned num = boost::connected_components(*this->m_graph, &components[0]);

      this->m_num_connected_components = num;
    };

    template <class ModuleTraits, template<class G = typename ModuleTraits::Graph> class TSolutionComputer>
    boost::program_options::options_description 
    T_D_Family_matching_module<ModuleTraits, TSolutionComputer>::
    add_options(void)const
    {
      boost::program_options::options_description options("K-Family matching module");
      options.add(this->m_computer->add_options());
      options.add_options()
    
        ("diameter-constraint",
         boost::program_options::value<unsigned>(&this->s_D)->default_value(3),
         "Maximum diameter allowed in a meta-cluster component.")
        ;

      return options;
    };


    template <class ModuleTraits, template<class G = typename ModuleTraits::Graph> class TSolutionComputer>
    bool
    T_D_Family_matching_module<ModuleTraits, TSolutionComputer>::
    check_options(std::string& message)const
    {
      if (this->s_D < 1)
        {
          message = "The diameter must be striclty greater than 0.";
          return false;
        }
      return true;
    };

    template <class ModuleTraits, template<class G = typename ModuleTraits::Graph> class TSolutionComputer>
    void
    T_D_Family_matching_module<ModuleTraits, TSolutionComputer>::
    find_D_family_matching()
    {
      this->m_computer = new Solution_computer(this->m_graph);
      unsigned score = (*this->m_computer)(this->s_D, this->m_d_solutions);
      std::cout << "Score: " << score << std::endl;
    };

    template <class ModuleTraits, template<class G = typename ModuleTraits::Graph> class TSolutionComputer>
    template <class Archive>
    void 
    T_D_Family_matching_module<ModuleTraits, TSolutionComputer>::
    serialize(Archive& ar, const unsigned BOOST_PFTO int version)
    {
      ar & boost::serialization::make_nvp("graph_diameter", this->m_graph_diameter);
      ar & boost::serialization::make_nvp("num_connected_components", this->m_num_connected_components);
      ar & boost::serialization::make_nvp("solution", this->m_d_solutions);
    }

    template <class ModuleTraits, template<class G = typename ModuleTraits::Graph> class TSolutionComputer>
    void
    T_D_Family_matching_module<ModuleTraits, TSolutionComputer>::
    print_graph(std::ofstream& out)
    {
  
      Cluster_writer vpw(*this->m_graph);
      Edge_weight_writer eww(*this->m_graph);
      boost::write_graphviz(out, *this->m_graph, vpw, eww);   
    }

    template <class ModuleTraits, template<class G = typename ModuleTraits::Graph> class TSolutionComputer>
    void
    T_D_Family_matching_module<ModuleTraits, TSolutionComputer>::
    write_meta_cluster_mapping(std::ofstream& out, unsigned clustering_index)
    {
      typename boost::graph_traits <Graph>::vertex_iterator vi, vend;
          
      for (boost::tie(vi, vend) = boost::vertices(*this->m_graph); vi != vend; ++vi)
        {
          if((*this->m_graph)[*vi].part != clustering_index) continue;
 
          int meta_index = (*this->m_graph)[*vi].meta_index;
          unsigned cluster_index = (*this->m_graph)[*vi].cluster_index;
          out << cluster_index << "\t" << meta_index << std::endl;
        }
    }

  }//end namespace Modules
}//end namespace SBL
#endif
