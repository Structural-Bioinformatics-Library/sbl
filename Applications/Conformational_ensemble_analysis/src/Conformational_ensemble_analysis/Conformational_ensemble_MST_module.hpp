#ifndef _SBL_MODULES_CONFORMATIONAL_ENSEMBLE_MST_MODULE_HPP_
#define _SBL_MODULES_CONFORMATIONAL_ENSEMBLE_MST_MODULE_HPP_

#include <SBL/Modules/Module_base.hpp>

#include <boost/graph/adjacency_list.hpp>

#include <boost/graph/kruskal_min_spanning_tree.hpp>

#include <boost/serialization/nvp.hpp>

namespace SBL
{
  namespace Modules
  {

    //List of classes
    template<class ModuleInput, class ModuleTraits>
    class T_Conformational_ensemble_MST_module;

    template<class ModuleInput, class ModuleTraits>
    class T_Conformational_ensemble_MST_module: public SBL::Modules::Module_base
    {

    public:

      typedef SBL::Modules::Module_base                                                Base;

      typedef typename ModuleTraits::Nearest_neighbors_graph                           Nearest_neighbors_graph;
  
    private:

      typedef typename boost::graph_traits<Nearest_neighbors_graph>::vertex_descriptor Vertex;

      typedef typename boost::graph_traits<Nearest_neighbors_graph>::edge_descriptor   Edge;

      struct Is_less_edge;

      typedef std::multiset<Edge, Is_less_edge>                                        Spanning_tree;

      //Attributes

    private:
  
      //Output type: the spanning tree of the nng
      Spanning_tree*             m_spanning_tree;

      Nearest_neighbors_graph*   m_G;

      bool                       m_mst;

    public:

      // Third, re-implement the required functions, which are virtual in the base class

      //Construction by initializing the Base class: there is no argument given to
      //the constructor of the base class, meaning that there is no command line option associated to this module
      inline T_Conformational_ensemble_MST_module(void);

      inline ~T_Conformational_ensemble_MST_module(void);

      inline std::string get_output_prefix(void)const;

      //Reimplement the run method of the base class: the input argument has to be cast to the input type of this module.
      inline void run(SBL::Modules::Module_input& input, bool verbose, std::ostream& out);

      //Reimplement the statistics method of the base class
      inline void statistics(std::ostream& out);

      //Serialization
      template <class Archive>inline void serialize(Archive& ar, const unsigned BOOST_PFTO int version);
    };//end T_Conformational_ensemble_MST_module

    //Implementation

    template<class ModuleInput, class ModuleTraits>
    struct T_Conformational_ensemble_MST_module<ModuleInput, ModuleTraits>::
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
  
    template<class ModuleInput, class ModuleTraits>
    T_Conformational_ensemble_MST_module<ModuleInput, ModuleTraits>::
    T_Conformational_ensemble_MST_module(void)  
      : Base("Minimal Spanning Tree"), 
	m_spanning_tree(NULL), 
	m_G(NULL),
	m_mst(false)
    {
      Base::get_options()->add_options()
	("mst", boost::program_options::value<bool>(&this->m_mst)->default_value(false)->implicit_value(true), "Compute the Minimal Spanning Tree of the NNG, if any.");
    }
  
    template<class ModuleInput, class ModuleTraits>
    T_Conformational_ensemble_MST_module<ModuleInput, ModuleTraits>::
    ~T_Conformational_ensemble_MST_module(void)
    {
      if(this->m_spanning_tree != NULL)
	delete this->m_spanning_tree;
    }
    
    template<class ModuleInput, class ModuleTraits>
    std::string
    T_Conformational_ensemble_MST_module<ModuleInput, ModuleTraits>::
    get_output_prefix(void)const
    {
      if(this->m_mst)
	return "_mst_";
      else
	return "";
    }    
  
    template<class ModuleInput, class ModuleTraits>
    void
    T_Conformational_ensemble_MST_module<ModuleInput, ModuleTraits>::
    run(SBL::Modules::Module_input& input, bool verbose, std::ostream& out)
    {
      if(!this->m_mst)
	return;

      this->m_G = &((ModuleInput&)input).get_nearest_neighbors_graph();
      if(this->m_spanning_tree != NULL)
	delete this->m_spanning_tree;
      this->m_spanning_tree = new Spanning_tree(this->m_G);
      
      boost::kruskal_minimum_spanning_tree(*this->m_G, std::inserter(*this->m_spanning_tree, this->m_spanning_tree->begin()));
    }
  
    template<class ModuleInput, class ModuleTraits>
    void
    T_Conformational_ensemble_MST_module<ModuleInput, ModuleTraits>::
    statistics(std::ostream& out)
    {
      if(!this->m_mst || this->m_spanning_tree == NULL)
	return;
      
      out << "Statistics over the MST of NNG" << std::endl;

      typename Spanning_tree::const_iterator it = this->m_spanning_tree->begin();
      std::advance(it, this->m_spanning_tree->size()/2);
      out<< "Min LRMSD over edges of the MST is: " << boost::get(boost::edge_weight, *this->m_G, *this->m_spanning_tree->rbegin()) << std::endl;
      out<< "Median LRMSD over edges of the MST is: " << boost::get(boost::edge_weight, *this->m_G, *it) << std::endl;
      out << "Max LRMSD over edges of the MST is: " << boost::get(boost::edge_weight, *this->m_G, *this->m_spanning_tree->begin()) << std::endl;
    }

    
    template<class ModuleInput, class ModuleTraits>
    template <class Archive>
    inline void 
    T_Conformational_ensemble_MST_module<ModuleInput,ModuleTraits>:: serialize(Archive& ar, const unsigned BOOST_PFTO int version)
    {
      if(!this->m_mst || this->m_spanning_tree == NULL)
	return;
      typename Spanning_tree::const_iterator it = this->m_spanning_tree->begin();
      std::advance(it, this->m_spanning_tree->size()/2);
      
      double min = boost::get(boost::edge_weight, *this->m_G, *this->m_spanning_tree->rbegin());
      double median =  boost::get(boost::edge_weight, *this->m_G, *it);
      double max = boost::get(boost::edge_weight, *this->m_G, *this->m_spanning_tree->begin());
      
      ar & boost::serialization::make_nvp("min", min);
      ar & boost::serialization::make_nvp("max", max);
      ar & boost::serialization::make_nvp("median",median);
    
    }


  }//end namespace Modules
  
}//end namespace SBL



#endif
