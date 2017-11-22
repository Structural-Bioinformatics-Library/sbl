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
#ifndef _SBL_MODULES_D_FAMILY_MATCHING_FOR_CONFORMATIONS_MODULE_HPP_
#define _SBL_MODULES_D_FAMILY_MATCHING_FOR_CONFORMATIONS_MODULE_HPP_

/**
   \file RST_MST_D_Family_matching_module.hpp

   \brief Module for computing the so called D-Family matching of two parts of a protein
   in two different conformations.

   \author Frederic Cazals, Tom Dreyfus and Romain Tetley

   \details 

   <b>Namespace</b>: Modules\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :

 */

#ifndef _SBL_MODULES_RST_MST_D_FAMILY_MATCHING_MODULE_HPP_
#include <SBL/Modules/RST_MST_D_Family_matching_module.hpp>
#endif

namespace SBL
{
  namespace Modules
  {

    //List of classes
    template <class ModuleTraits>
    class T_D_Family_matching_for_conformations_module;


    template <class ModuleTraits>
    class T_D_Family_matching_for_conformations_module : public SBL::Modules::T_RST_MST_D_Family_matching_module<ModuleTraits>

    {

    public:

      typedef T_D_Family_matching_for_conformations_module<ModuleTraits>                   Self;

      typedef SBL::Modules::T_RST_MST_D_Family_matching_module<ModuleTraits>               Base;

      typedef typename ModuleTraits::Intersection_graph                                    Intersection_graph;

      typedef typename boost::graph_traits<Intersection_graph>::vertex_descriptor          Intersection_graph_vertex;

      typedef typename ModuleTraits::Cluster_writer                                        Cluster_writer;

      typedef typename ModuleTraits::Edge_weight_writer                                    Edge_weight_writer;

      typedef typename ModuleTraits::Structure                                             Structure;

      typedef typename boost::property_map<Intersection_graph, boost::edge_weight_t>::type Edge_weight_map;

      typedef std::pair<Structure, Structure>                                              Comparable_pair;

      typedef std::vector<Comparable_pair>                                                 Comparable_structures; 
  
    private:

      //Persistence of the sublevel sets
      std::pair<double, double> m_persistence_one; 
      std::pair<double, double> m_persistence_two; 

      //Structures to be compared (by first aligning them)
      Comparable_structures m_comparable_structures; 

      //Number of meta-clusters
      unsigned m_num_meta_clusters;

    public:

      T_D_Family_matching_for_conformations_module(void);

      T_D_Family_matching_for_conformations_module(const Self& other);

      //! \copydoc SBL::Modules::Module_base::run
      inline void run(unsigned verbose, std::ostream& out);

      inline void statistics(std::ostream& out){std::cout << "Found " << this->m_num_meta_clusters << " meta-clusters" << std::endl; };

      inline std::string get_name(void) const {return "D_Family_matching_for_conformations"; };

      inline void set_persistence_one(std::pair<double, double> persistence) {this->m_persistence_one = persistence; };

      inline void set_persistence_two(std::pair<double, double> persistence) {this->m_persistence_two = persistence; };

      inline std::pair<double, double> get_persistence_one(void) const {return this->m_persistence_one; };

      inline std::pair<double, double> get_persistence_two(void) const {return this->m_persistence_two; };

      inline unsigned get_num_meta_clusters(void) const {return this->m_num_meta_clusters; }

      //! Serialize
      template <class Archive>
      inline void serialize(Archive& ar, const unsigned BOOST_PFTO int version);

      inline Comparable_structures& get_comparable_structures() {return this->m_comparable_structures; };

    private:

      inline void update_comparable_structures(void);

    };//end class T_D_Family_matching_for_conformations_module

    //Implementation

    template <class ModuleTraits>
    T_D_Family_matching_for_conformations_module<ModuleTraits>::
    T_D_Family_matching_for_conformations_module(void)
      : Base()
    {
    }

    template <class ModuleTraits>
    T_D_Family_matching_for_conformations_module<ModuleTraits>::
    T_D_Family_matching_for_conformations_module(const Self& other)
      : Base(other)
    {
    }

    template <class ModuleTraits>
    void
    T_D_Family_matching_for_conformations_module<ModuleTraits>::
    run(unsigned verbose, std::ostream& out)
    {
      if(this->m_persistence_one.first == 2 & this->m_persistence_one.second == 126)
        {
          std::ofstream g_out("debug.dot");
          this->print_graph(g_out);
          g_out.close();
        }
      if(boost::num_edges(*this->get_graph()) > 0)
        {
          Base::run(verbose, out);
          this->m_num_meta_clusters = Base::get_num_meta_clusters();
          this->update_comparable_structures();
          if(this->m_persistence_one.first == 2 & this->m_persistence_one.second == 126)
            {
              std::ofstream g_out("debug2.out");
              this->print_graph(g_out);
              g_out.close();
            }

          // std::ofstream g_out("debug.out");
          // this->print_graph(g_out);
          // g_out.close();
        }
      else
        this->m_num_meta_clusters = 0;
    }

    template <class ModuleTraits>
    void
    T_D_Family_matching_for_conformations_module<ModuleTraits>::
    update_comparable_structures(void)
    {
      Intersection_graph* g = this->get_graph();

      //XRT: At the moment meta-clusters indices start at 1. Check why and maybe change
      for(unsigned j = 1; j < this->m_num_meta_clusters+1; j++)
        {
          typename boost::graph_traits <Intersection_graph>::vertex_iterator vi, vend;
          
          Structure s_one, s_two;

          for (boost::tie(vi, vend) = boost::vertices(*g); vi != vend; ++vi)
            {

              if((*g)[*vi].meta_index == j)
                if((*g)[*vi].part == 1) //The part of the meta-cluster which is in the first structure
                  std::copy((*g)[*vi].structure.begin(), (*g)[*vi].structure.end(), std::back_inserter(s_one));
                else // The part of the meta-cluster which is in the second cluster
                  std::copy((*g)[*vi].structure.begin(), (*g)[*vi].structure.end(), std::back_inserter(s_two));
            }

          if(!(s_one.empty() | s_two.empty()))
            this->m_comparable_structures.push_back(std::make_pair(s_one, s_two));
            
        }


    }


  }//end namespace Modules
}//end namespace SBL
#endif
