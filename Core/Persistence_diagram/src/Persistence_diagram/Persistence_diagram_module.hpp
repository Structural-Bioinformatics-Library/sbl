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

      typedef SBL::GT::T_Persistence_diagram_for_connected_components<FT, Union_find> Persistence_diagram;

      //! \name Attributes
      //! @{

    private:

      //! Output diagram
      Persistence_diagram                          m_persistence_diagram;

      std::vector<unsigned>                        m_cc_sizes;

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

      inline void run(Module_input& input, bool verbose, std::ostream& out);

      //! @}

    };//end class T_Persistence_diagram_module
  
    //Implementation

    template <class ModuleInput, class ModuleTraits>
    T_Persistence_diagram_module<ModuleInput, ModuleTraits>::
    T_Persistence_diagram_module(void)
      : Base("Persistence Diagram")
    {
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
      if(Base::get_options() == NULL)
	return "";
      else
	return "";
    }

    template <class ModuleInput, class ModuleTraits>
    void
    T_Persistence_diagram_module<ModuleInput, ModuleTraits>::
    run(Module_input& input, bool verbose, std::ostream& out)
    {
      this->m_persistence_diagram.clear();
      this->m_cc_sizes.clear();

      ModuleInput& input_spe = (ModuleInput&)input;
      

      std::multimap<FT, Edge> sorted_edges;
      std::copy(input_spe.weighted_edges_begin(), input_spe.weighted_edges_end(), std::inserter(sorted_edges, sorted_edges.begin()));

      for(typename std::multimap<FT, Edge>::const_iterator it = sorted_edges.begin(); it != sorted_edges.end(); it++)
	{
	  if(!this->m_persistence_diagram.is_existing((*it).second.first))
	    {
	      std::cout << "new cc with: " << (*it).second.first << std::endl;
	      this->m_persistence_diagram.make_new_connected_component((*it).second.first, (*it).first);
	    }

	  if(!this->m_persistence_diagram.is_existing((*it).second.second))
	    {
	      std::cout << "new cc with: " << (*it).second.second << std::endl;
	      this->m_persistence_diagram.make_new_connected_component((*it).second.second, (*it).first);
	    }

	  this->m_persistence_diagram.merge_connected_components((*it).second.first, (*it).second.second, (*it).first);
	  std::cout << "merge ccs: " << (*it).second.first << " " << (*it).second.second << std::endl;


	  this->m_cc_sizes.push_back(this->m_persistence_diagram.get_number_of_anchors());
	}
    }

    template <class ModuleInput, class ModuleTraits>
    void
    T_Persistence_diagram_module<ModuleInput, ModuleTraits>::
    statistics(std::ostream& out)
    {

    }

    template <class ModuleInput, class ModuleTraits>
    void
    T_Persistence_diagram_module<ModuleInput, ModuleTraits>::
    report(const std::string& prefix)
    {

      std::vector<std::pair<FT, FT> > persistences;
      this->m_persistence_diagram.get_finite_persistence_intervals
	(std::back_inserter(persistences));

      SBL::IO::Persistence_diagram_drawer_eps drawer;
      std::ofstream out((prefix + "_persistences.eps").c_str());
      drawer(persistences.begin(), persistences.end(), out);
      out.close();

      std::ofstream out3((prefix + "_persistences.txt").c_str());
      std::copy(persistences.begin(), persistences.end(),std::ostream_iterator<std::pair<FT, FT> >(out3, "\n"));
      out3.close();

      std::ofstream out2((prefix + "_connected_components_sizes.txt").c_str());
      std::copy(this->m_cc_sizes.begin(), this->m_cc_sizes.end(),std::ostream_iterator<unsigned>(out2, "\n"));
      out2.close();
    }

  }//end namespace Modules

}//end namespace SBL

#endif
