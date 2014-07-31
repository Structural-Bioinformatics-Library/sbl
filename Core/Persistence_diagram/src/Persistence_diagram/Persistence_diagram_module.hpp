#ifndef _PERSISTENCE_DIAGRAM_MODULE_HPP_
#define _PERSISTENCE_DIAGRAM_MODULE_HPP_

/**
   \file Persistence_diagram_module.hpp

   \brief Application's module for building the incremental persistence diagram from a collection of weighted edges

   \author Tom Dreyfus
 */

#ifndef _STL_FSTREAM_
#define _STL_FSTREAM_
#include <fstream>
#endif

#ifndef _BOOST_PROGRAM_OPTIONS_HPP_
#define _BOOST_PROGRAM_OPTIONS_HPP_
#include <boost/program_options.hpp>
#endif

#ifndef _SBL_GT_PERSISTENCE_DIAGRAM_FOR_CONNECTED_COMPONENTS_HPP_
#include <SBL/GT/Persistence_diagram_for_connected_components.hpp>
#endif

#ifndef _SBL_IO_PERSISTENCE_DIAGRAM_DRAWER_EPS_HPP_
#include <SBL/IO/Persistence_diagram_drawer_eps.hpp>
#endif

#ifndef _SBL_IO_DISCONNECTIVITY_TREE_DRAWER_DOT_HPP_
#include <SBL/IO/Disconnectivity_tree_drawer_dot.hpp>
#endif

#ifndef _SBL_MODULES_MODULE_BASE_HPP_
#include <SBL/Modules/Module_base.hpp>
#endif

namespace SBL
{

  namespace Modules
  {

    //List of classes
    template <class ModuleInput, class ModuleTraits> class T_Persistence_diagram_module;

    /**
       \addPackageComponent{Persistence_diagram, T_Persistence_diagram_module,
       Application's module for building the alpha-complex of a molecular model.,

       \tparam ModuleTraits Traits class for the module (see \refUserManual{Persistence_diagram} user's manual).

       \tparam ModuleInput should define weighted_edges_begin and weighted_edges_end
       }
    */
    template <class ModuleInput, class ModuleTraits>
    class T_Persistence_diagram_module : public SBL::Modules::Module_base
    {

      //Types

    public:

      typedef T_Persistence_diagram_module<ModuleInput, ModuleTraits> Self;

      typedef SBL::Modules::Module_base                                                           Base;

      //! @}
      //! \name Traits Requirements
      //! @{

    public:

      //! Type of the weight
      typedef typename ModuleTraits::FT              FT;

      //! Type of the index
      typedef typename ModuleTraits::Index_type      Index_type;

      typedef typename ModuleTraits::Edge            Edge;
      
      //! @}
      //! \name Internal Types
      //! @{

    private:

      typedef SBL::CADS::T_Union_find_contains_with_map<Index_type>                   Union_find;

      typedef SBL::GT::T_Persistence_diagram_for_connected_components<FT, true, Union_find> Persistence_diagram_increasing;

      typedef SBL::GT::T_Persistence_diagram_for_connected_components<FT, false, Union_find> Persistence_diagram_decreasing;

      struct Persistence_diagram
      {
	Persistence_diagram_increasing increasing;
	Persistence_diagram_decreasing decreasing;
      };

      //! \name Attributes
      //! @{

    private:

      //! Output diagram
      Persistence_diagram                          m_persistence_diagram;

      std::vector<unsigned>                        m_cc_sizes;

      bool                                         m_superlevelset_mode;

      //! @}
      //! \name Constructors
      //! @{
    
    public:
  
      //! Constructs the module.
      inline T_Persistence_diagram_module(void);
  
      //! Constructs the module.
      inline T_Persistence_diagram_module(const Self& other);

      //! \cond INTERNAL_PUBLIC_METHODS \brief Destructs the alpha-complex.
      inline ~T_Persistence_diagram_module(void);
      //! \endcond

      //! @}
      //! \name Accessors
      //! @{
    
    public:

      //! Const access to the diagram.
      inline const Persistence_diagram& get_persistence_diagram(void)const;

      //! Access to the diagram.
      inline Persistence_diagram& get_persistence_diagram(void);

      //! @}
      //! \name Requirements
      //! @{
    
    public:

      inline std::string get_output_prefix(void)const;

      //! Report high-level statistics on the built alpha-complex.
      inline void statistics(std::ostream& out);

      //! Report the alpha-complex in an output file.
      inline void report(const std::string& prefix);

      template <class InputIterator1, class InputIterator2, class PersistenceDiagram>
      inline void run(InputIterator1 begin1, InputIterator1 end1, InputIterator2 begin2, InputIterator2 end2, PersistenceDiagram& diagram);

      inline void run(Module_input& input, bool verbose, std::ostream& out);

      //! @}

    };//end class T_Persistence_diagram_module
  
    //Implementation

    template <class ModuleInput, class ModuleTraits>
    T_Persistence_diagram_module<ModuleInput, ModuleTraits>::
    T_Persistence_diagram_module(void)
      : Base("Persistence Diagram")
    {
      Base::get_options()->add_options()
	("superlevelset-mode", boost::program_options::value<bool>(&this->m_superlevelset_mode)->default_value(false)->implicit_value(true),"Reverse the order of weights over the edges.");
    }

    template <class ModuleInput, class ModuleTraits>
    T_Persistence_diagram_module<ModuleInput, ModuleTraits>::
    T_Persistence_diagram_module(const Self& other)
      : Base()
    {
    }
  
    //! \cond INTERNAL_PUBLIC_METHODS
    template <class ModuleInput, class ModuleTraits>
    T_Persistence_diagram_module<ModuleInput, ModuleTraits>::
    ~T_Persistence_diagram_module(void)
    {
    }
    //! \endcond

    template <class ModuleInput, class ModuleTraits>
    const typename T_Persistence_diagram_module<ModuleInput, ModuleTraits>::Persistence_diagram&
    T_Persistence_diagram_module<ModuleInput, ModuleTraits>::
    get_persistence_diagram(void)const
    {
      return this->m_persistence_diagram;
    }

    template <class ModuleInput, class ModuleTraits>
    typename T_Persistence_diagram_module<ModuleInput, ModuleTraits>::Persistence_diagram&
    T_Persistence_diagram_module<ModuleInput, ModuleTraits>::
    get_persistence_diagram(void)
    {
      return this->m_persistence_diagram;
    }

    template <class ModuleInput, class ModuleTraits>
    std::string
    T_Persistence_diagram_module<ModuleInput, ModuleTraits>::
    get_output_prefix(void)const
    {
      if(this->m_superlevelset_mode)
	return "_superlevelset_mode_";
    }

    template <class ModuleInput, class ModuleTraits>
    template <class InputIterator1, class InputIterator2, class PersistenceDiagram>
    void
    T_Persistence_diagram_module<ModuleInput, ModuleTraits>::
    run(InputIterator1 begin1, InputIterator1 end1, InputIterator2 begin2, InputIterator2 end2, PersistenceDiagram& diagram)
    {
      diagram.clear();
      this->m_cc_sizes.clear();
      for(InputIterator1 it1 = begin1; it1 != end1; it1++)
	{
	  diagram.make_new_connected_component((*it1).second, (*it1).first);
	  this->m_cc_sizes.push_back(diagram.get_number_of_anchors());
	}

      for(InputIterator2 it2 = begin2; it2 != end2; it2++)
	{
	  if(!diagram.is_existing((*it2).second.first))
	    diagram.make_new_connected_component((*it2).second.first, (*it2).first);
	    
	  if(!diagram.is_existing((*it2).second.second))
	    diagram.make_new_connected_component((*it2).second.second, (*it2).first);
	  
	  diagram.merge_connected_components((*it2).second.first, (*it2).second.second, (*it2).first);

	  this->m_cc_sizes.push_back(diagram.get_number_of_anchors());
	}
    }

    template <class ModuleInput, class ModuleTraits>
    void
    T_Persistence_diagram_module<ModuleInput, ModuleTraits>::
    run(Module_input& input, bool verbose, std::ostream& out)
    {

      ModuleInput& input_spe = (ModuleInput&)input;    
      std::multimap<FT, Edge> sorted_edges;
      std::copy(input_spe.union_events_begin(), input_spe.union_events_end(), std::inserter(sorted_edges, sorted_edges.begin()));
      std::multimap<FT, Index_type> sorted_vertices;
      std::copy(input_spe.new_events_begin(), input_spe.new_events_end(), std::inserter(sorted_vertices, sorted_vertices.begin()));
      if(this->m_superlevelset_mode)
	this->run(sorted_vertices.rbegin(), sorted_vertices.rend(), sorted_edges.rbegin(), sorted_edges.rend(), this->m_persistence_diagram.decreasing);
      else
	this->run(sorted_vertices.begin(), sorted_vertices.end(), sorted_edges.begin(), sorted_edges.end(), this->m_persistence_diagram.increasing);
    }

    template <class ModuleInput, class ModuleTraits>
    void
    T_Persistence_diagram_module<ModuleInput, ModuleTraits>::
    statistics(std::ostream& out)
    {
      if(this->m_superlevelset_mode)
	out << "-- " << this->m_persistence_diagram.decreasing.get_number_of_anchors() << " connected components" << std::endl;
      else
	out << "-- " << this->m_persistence_diagram.increasing.get_number_of_anchors() << " connected components" << std::endl;

    }

    template <class ModuleInput, class ModuleTraits>
    void
    T_Persistence_diagram_module<ModuleInput, ModuleTraits>::
    report(const std::string& prefix)
    {

      std::vector<std::pair<FT, FT> > persistences;
      if(this->m_superlevelset_mode)
	this->m_persistence_diagram.decreasing.get_finite_persistence_intervals(std::back_inserter(persistences));
      else
	this->m_persistence_diagram.increasing.get_finite_persistence_intervals(std::back_inserter(persistences));

      SBL::IO::Persistence_diagram_drawer_eps drawer;
      std::ofstream out((prefix + "_persistences.eps").c_str());
      drawer(persistences.begin(), persistences.end(), out);
      out.close();

      std::ofstream out2((prefix + "_persistences.txt").c_str());
      std::copy(persistences.begin(), persistences.end(),std::ostream_iterator<std::pair<FT, FT> >(out2, "\n"));
      out2.close();

      std::ofstream out3((prefix + "_connected_components_sizes.txt").c_str());
      std::copy(this->m_cc_sizes.begin(), this->m_cc_sizes.end(),std::ostream_iterator<unsigned>(out3, "\n"));
      out3.close();

      //report the disconnectivity tree
      SBL::IO::Disconnectivity_tree_drawer_dot drawer_dt;
      std::ofstream out4((prefix + "_disconnectivity_tree.dot").c_str());
      if(this->m_superlevelset_mode)
	drawer_dt(this->m_persistence_diagram.decreasing.get_disconnectivity_tree(), out4);
      else
	drawer_dt(this->m_persistence_diagram.increasing.get_disconnectivity_tree(), out4);
      out4.close();

      std::vector<typename Union_find::Vertex*> anchors;
      if(this->m_superlevelset_mode)
	this->m_persistence_diagram.decreasing.get_persistent_anchors(std::back_inserter(anchors));
      else
	this->m_persistence_diagram.increasing.get_persistent_anchors(std::back_inserter(anchors));

      std::ofstream out5((prefix + "_connected_components.txt").c_str());
      for(unsigned i = 0; i < anchors.size(); i++)
	{
	  std::vector<typename Union_find::Vertex*> connected_component;
	  if(this->m_superlevelset_mode)
	    this->m_persistence_diagram.decreasing.get_connected_component(anchors[i], std::back_inserter(connected_component));
	  else
	    this->m_persistence_diagram.increasing.get_connected_component(anchors[i], std::back_inserter(connected_component));
	  
	  for(unsigned j = 0; j < connected_component.size(); j++)
	    out5 << connected_component[j]->data() << " " << anchors[i]->data() << std::endl;
	}
      out5.close();

    }

  }//end namespace Modules

}//end namespace SBL

#endif
