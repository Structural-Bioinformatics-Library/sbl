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

#ifndef _CONFORMATIONAL_ENSEMBLE_MST_MODULE_HPP_
#define _CONFORMATIONAL_ENSEMBLE_MST_MODULE_HPP_

/**
   \file Conformational_ensemble_MST_module.hpp

   \brief Module for computing the MST of an input NNG.

   \author Frederic Cazals and Tom Dreyfus and Christine Roth

*/

#ifndef _SBL_MODULES_MODULE_BASE_HPP_
#include <SBL/Modules/Module_base.hpp>
#endif

#ifndef _BOOST_GRAPH_ADJACENCY_LIST_HPP_
#define _BOOST_GRAPH_ADJACENCY_LIST_HPP_
#include <boost/graph/adjacency_list.hpp>
#endif

#ifndef _BOOST_GRAPH_KRUSKAL_MIN_SPANNING_TREE_HPP_
#define _BOOST_GRAPH_KRUSKAL_MIN_SPANNING_TREE_HPP_
#include <boost/graph/kruskal_min_spanning_tree.hpp>
#endif

#ifndef _BOOST_SERIALIZATION_NVP_HPP_
#define _BOOST_SERIALIZATION_NVP_HPP_
#include <boost/serialization/nvp.hpp>
#endif

namespace SBL
{
  namespace Modules
  {

    //List of classes
    template<class ModuleTraits>
    class T_Conformational_ensemble_MST_module;


    /**
       \sbl_add_package_internal_class{Conformational_ensemble_analysis, 

       \class T_Conformational_ensemble_MST_module

       \brief Module for computing the MST of an input NNG

       \details Module for computing the MST of an input NNG

       \tparam ModuleTraits Traits class defining the type Nearest_neighbors_graph from which is computed the MST.
       }

    */
    template<class ModuleTraits>
    class T_Conformational_ensemble_MST_module : public SBL::Modules::Module_base
    {

    public:

      typedef T_Conformational_ensemble_MST_module<ModuleTraits>                       Self;

      typedef SBL::Modules::Module_base                                                Base;

      typedef typename ModuleTraits::Nearest_neighbors_graph                           Nearest_neighbors_graph;
  
    private:

      typedef typename boost::graph_traits<Nearest_neighbors_graph>::vertex_descriptor Vertex;

      typedef typename boost::graph_traits<Nearest_neighbors_graph>::edge_descriptor   Edge;

      struct Is_less_edge;

      typedef std::multiset<Edge, Is_less_edge>                                        Spanning_tree;

      //Attributes
      //! \name Attributes
      //! @{

    private:
  
      //Output type: the spanning tree of the nng
      Spanning_tree*             m_spanning_tree;

      Nearest_neighbors_graph*   m_G;

    public:

      // Third, re-implement the required functions, which are virtual in the base class

      //Construction by initializing the Base class: there is no argument given to
      //the constructor of the base class, meaning that there is no command line option associated to this module
      inline T_Conformational_ensemble_MST_module(void);

      inline T_Conformational_ensemble_MST_module(const Self& other);

      inline ~T_Conformational_ensemble_MST_module(void);

      //! @}
      //! \name Input Accessors
      //! @{
    
    public:

      inline Nearest_neighbors_graph*& get_nearest_neighbors_graph(void);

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
      //! \name Serialization
      //! @{
    
    public:

      template <class Archive>inline void serialize(Archive& ar, const unsigned BOOST_PFTO int version);

      //! @}

    };//end T_Conformational_ensemble_MST_module

    //Implementation

    template<class ModuleTraits>
    struct T_Conformational_ensemble_MST_module<ModuleTraits>::
      Is_less_edge
    {
      Nearest_neighbors_graph* graph_ptr;
      inline Is_less_edge(Nearest_neighbors_graph* graph = NULL)
	: graph_ptr(graph)
      {
	assert(graph != NULL);
      }
      inline bool operator()(const Edge& e, const Edge& f)const
      {
	return boost::get(boost::edge_weight, *this->graph_ptr, e) < boost::get(boost::edge_weight, *this->graph_ptr, f);
      } 
    };//end struct Is_less_edge
  
    template<class ModuleTraits>
    T_Conformational_ensemble_MST_module<ModuleTraits>::
    T_Conformational_ensemble_MST_module(void)  
      : Base(), 
	m_spanning_tree(NULL), 
	m_G(NULL)
    {
    }
  
    template<class ModuleTraits>
    T_Conformational_ensemble_MST_module<ModuleTraits>::
    T_Conformational_ensemble_MST_module(const Self& other)  
      : Base(), 
	m_spanning_tree(NULL), 
	m_G(NULL)
    {
    }
  
    template<class ModuleTraits>
    T_Conformational_ensemble_MST_module<ModuleTraits>::
    ~T_Conformational_ensemble_MST_module(void)
    {
      if(this->m_spanning_tree != NULL)
	delete this->m_spanning_tree;
    }

    template<class ModuleTraits>
    typename T_Conformational_ensemble_MST_module<ModuleTraits>::Nearest_neighbors_graph*&
    T_Conformational_ensemble_MST_module<ModuleTraits>::
    get_nearest_neighbors_graph(void)
    {
      return this->m_G;
    }  

    template<class ModuleTraits>
    void
    T_Conformational_ensemble_MST_module<ModuleTraits>::
    run(unsigned verbose, std::ostream& out)
    {
      if(this->m_spanning_tree != NULL)
	delete this->m_spanning_tree;
      this->m_spanning_tree = new Spanning_tree(this->m_G);
      
      boost::kruskal_minimum_spanning_tree(*this->m_G, std::inserter(*this->m_spanning_tree, this->m_spanning_tree->begin()));
    }

    template<class ModuleTraits>
    bool
    T_Conformational_ensemble_MST_module<ModuleTraits>::
    is_runnable(void)const
    {
      return this->m_G != NULL;
    }

    template<class ModuleTraits>
    T_Conformational_ensemble_MST_module<ModuleTraits>*
    T_Conformational_ensemble_MST_module<ModuleTraits>::
    clone(void)const
    {
      return new Self(*this);
    }

    template<class ModuleTraits>
    std::string
    T_Conformational_ensemble_MST_module<ModuleTraits>::
    get_name(void)const
    {
      return "Conformational_ensemble_analysis";
    }
  
    template<class ModuleTraits>
    void
    T_Conformational_ensemble_MST_module<ModuleTraits>::
    statistics(std::ostream& out)
    {
      if(this->m_spanning_tree == NULL || this->m_spanning_tree->size() == 0)
	return;
      
      out << "Statistics over the MST of NNG" << std::endl;

      typename Spanning_tree::const_iterator it = this->m_spanning_tree->begin();
      std::advance(it, this->m_spanning_tree->size()/2);
      out<< "Min LRMSD over edges of the MST is: " << boost::get(boost::edge_weight, *this->m_G, *this->m_spanning_tree->begin()) << std::endl;
      out<< "Median LRMSD over edges of the MST is: " << boost::get(boost::edge_weight, *this->m_G, *it) << std::endl;
      out << "Max LRMSD over edges of the MST is: " << boost::get(boost::edge_weight, *this->m_G, *this->m_spanning_tree->rbegin()) << std::endl;
    }

    template<class ModuleTraits>
    template <class Archive>
    inline void 
    T_Conformational_ensemble_MST_module<ModuleTraits>:: serialize(Archive& ar, const unsigned BOOST_PFTO int version)
    {
      if(this->m_spanning_tree == NULL || this->m_spanning_tree->size() == 0)
	return;
      typename Spanning_tree::const_iterator it = this->m_spanning_tree->begin();
      std::advance(it, this->m_spanning_tree->size()/2);
      
      double min = boost::get(boost::edge_weight, *this->m_G, *this->m_spanning_tree->begin());
      double median =  boost::get(boost::edge_weight, *this->m_G, *it);
      double max = boost::get(boost::edge_weight, *this->m_G, *this->m_spanning_tree->rbegin());
      
      ar & boost::serialization::make_nvp("min", min);
      ar & boost::serialization::make_nvp("max", max);
      ar & boost::serialization::make_nvp("median",median);
    
    }


  }//end namespace Modules
  
}//end namespace SBL



#endif
