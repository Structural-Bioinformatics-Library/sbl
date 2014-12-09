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
//                
//                
#ifndef _SBL_MODULES_MORSE_SMALE_WITTEN_CHAIN_COMPLEX_MODULE_HPP_
#define _SBL_MODULES_MORSE_SMALE_WITTEN_CHAIN_COMPLEX_MODULE_HPP_

/**
   \file Morse_Smale_Witten_chain_complex_module.hpp

   \brief Generic manager for reading arguments of the program and running the calculations.

   \author Tom Dreyfus
 */

#ifndef _STL_IOSTREAM_
#define _STL_IOSTREAM_
#include <iostream>
#endif


#ifndef _STL_FSTREAM_
#define _STL_FSTREAM_
#include <fstream>
#endif

#ifndef _SBL_GT_MORSE_SMALE_WITTEN_CHAIN_COMPLEX_FROM_NNG_BUILDER_HPP_
#include <SBL/GT/Morse_Smale_Witten_chain_complex_from_NNG_builder.hpp>
#endif

#ifndef _SBL_MODULES_MODULE_BASE_HPP_
#include <SBL/Modules/Module_base.hpp>
#endif

#ifndef _SBL_IO_MORSE_THEORY_BASED_COALESCENCE_FOREST_EMBEDDER_HPP_
#include <SBL/IO/Morse_theory_based_coalescence_forest_embedder.hpp>
#endif

#ifndef _SBL_IO_MORSE_THEORY_BASED_COALESCENCE_FOREST_DRAWER_EPS_HPP_
#include <SBL/IO/Morse_theory_based_coalescence_forest_drawer_eps.hpp>
#endif

#ifndef _BOOST_ARCHIVE_XML_OARCHIVE_HPP_
#define _BOOST_ARCHIVE_XML_OARCHIVE_HPP_
#include <boost/archive/xml_oarchive.hpp>
#endif

#ifndef _BOOST_ARCHIVE_XML_IARCHIVE_HPP_
#define _BOOST_ARCHIVE_XML_IARCHIVE_HPP_
#include <boost/archive/xml_iarchive.hpp>
#endif

#ifndef _BOOST_SERIALIZATION_LIST_HPP_
#define _BOOST_SERIALIZATION_LIST_HPP_
#include <boost/serialization/list.hpp>
#endif

namespace SBL
{
  
  namespace Modules
  {
    
    //List of classes
    template <class ModuleTraits, bool MaximumTag> class T_Morse_Smale_Witten_chain_complex_module;


    /**
       \addPackageComponent{Morse_theory_based_watershed_transform, T_Morse_Smale_Witten_chain_complex_module,    
       Generic manager for reading arguments of the program and run the calculations,

       \tparam ModuleTraits Model of a traits class
       defining the types used in the manager (see
       T_Conformational_clustering_traits).

       TODO: a faire revivire: la persistence (uniquement dans la
       version MSW), le nb_trees et le delta_height

       }
    */
    template <class ModuleTraits, bool MaximumTag = false>
    class T_Morse_Smale_Witten_chain_complex_module : public SBL::Modules::Module_base
    {

      //Types

    public:

      typedef T_Morse_Smale_Witten_chain_complex_module<ModuleTraits, MaximumTag>                    Self;

      typedef SBL::Modules::Module_base                                                              Base;

      //! \name Traits Requirements
      //! @{

    public:

      typedef typename ModuleTraits::Nearest_neighbors_graph                                         Nearest_neighbors_graph;

      typedef typename ModuleTraits::Height_function                                                 Height_function;

      //! @}
      //! \name Other Types
      //! @{

    public:

      typedef typename Height_function::Point                                                        Graph_vertex;

      class Height_function_reversed : public Height_function
      {
      public:
	typename Height_function::FT operator()(const typename Height_function::Point& p)const
	{
	  return -Height_function::operator()(p);
	}
      };

      typedef SBL::GT::T_Morse_Smale_Witten_chain_complex_from_NNG_builder<Nearest_neighbors_graph,
									   Height_function>          MSW_chain_complex_builder;

      typedef typename MSW_chain_complex_builder::Morse_Smale_Witten_chain_complex                   MSW_chain_complex;
 
      typedef SBL::GT::T_Morse_Smale_Witten_chain_complex_from_NNG_builder<Nearest_neighbors_graph,
									   Height_function_reversed> MSW_chain_complex_reversed_builder;

      typedef typename MSW_chain_complex_reversed_builder::Morse_Smale_Witten_chain_complex          MSW_chain_complex_reversed;

      typedef typename MSW_chain_complex::Coalescence_forest                                         Coalescence_forest;

      typedef std::list<std::list<Graph_vertex> >                                                    Vertex_set_partition;

    private:

      class Height_function_for_embedder : public Height_function
      {
      public:
	MSW_chain_complex* MSW;
	typename Height_function::FT operator()(const typename MSW_chain_complex::Critical_vertex& u)const
	{
	  return MSW->get_height(u);
	}
      };

      class Height_function_reversed_for_embedder : public Height_function_reversed
      {
      public:
	MSW_chain_complex_reversed* MSW;
	typename Height_function::FT operator()(const typename MSW_chain_complex_reversed::Critical_vertex& u)const
	{
	  return -MSW->get_height(u);
	}
      };

      typedef SBL::IO::T_Morse_theory_based_coalescence_forest_embedder<Coalescence_forest, 
									Height_function_for_embedder>          Embedder;

      typedef SBL::IO::T_Morse_theory_based_coalescence_forest_embedder<Coalescence_forest, 
									Height_function_reversed_for_embedder> Embedder_reversed;

      typedef SBL::IO::T_Morse_theory_based_coalescence_forest_drawer_eps<Coalescence_forest,
									  Embedder>                 Drawer;

      typedef SBL::IO::T_Morse_theory_based_coalescence_forest_drawer_eps<Coalescence_forest,
									  Embedder_reversed>        Drawer_reversed;

      //! \name Attributes
      //! @{

    private:

      //! Input graph
      Nearest_neighbors_graph*                        m_graph;

      //! Input height function (not mandatory if default constructible)
      Height_function*                                m_get_height;

      //! Input file for the MSW to load if any
      std::string                                     m_MSW_filename;

      //! Output MSW chain complex
      MSW_chain_complex*                              m_MSW;
      
      //! Output MSW chain complex reversed
      MSW_chain_complex_reversed*                     m_MSW_reversed;

      //! Output partition of vertices regarding to sublevelsets.
      Vertex_set_partition                            m_sublevelset_partition;

      //! Output partition of vertices regarding to stable manifolds.
      Vertex_set_partition                            m_stable_manifold_partition;

      //! Output persistence diagram
      std::vector<std::pair<typename MSW_chain_complex::Critical_vertex,
			    typename MSW_chain_complex::Critical_vertex> > m_persistence_diagram;

      //! Output coalescence forest.
      Coalescence_forest*                             m_coalescence_forest;

      //! Parameter for setting the persistence threshold.
      double                                          m_persistence_threshold;

      //! Parameter for setting the sublevelset threshold.
      double                                          m_sublevelset_threshold;

      //! Parameter for not poping graphic windows during the execution of the module.
      bool                                            m_no_popup;

      //! Parameter for reporting the clusters in different files.
      bool                                            m_report_full_basins;

      //! Parameter for adjusting the number of trees to show on the forest.
      unsigned                                        m_show_trees;

      //! \cond INTERNAL_PUBLIC_METHODS
  
      //! @}
      //! \name Constructors / Destructors
      //! @{
    
    public:

      //! Constructs the module with default parameters, and no input / output..
      inline T_Morse_Smale_Witten_chain_complex_module(void);

      //! Constructs the module by cloning the parameters but not the input / output.
      inline T_Morse_Smale_Witten_chain_complex_module(const Self& other);

      //! Destructs the internal (if any) functors.
      inline ~T_Morse_Smale_Witten_chain_complex_module(void);

      //! \endcond

      //! @}
      //! \name Input Accessors
      //! @{
    
    public:

      inline Nearest_neighbors_graph*& get_nearest_neighbors_graph(void);

      inline Height_function*& get_height_function_functor(void);

      //! @}
      //! \name Output Accessors
      //! @{
    
    public:

      inline const Vertex_set_partition& get_sublevelset_partition(void)const;

      inline Vertex_set_partition& get_sublevelset_partition(void);

      inline const Vertex_set_partition& get_stable_manifold_partition(void)const;

      inline Vertex_set_partition& get_stable_manifold_partition(void);

      inline const Coalescence_forest& get_coalescence_forest(void)const;

      inline Coalescence_forest& get_coalescence_forest(void);

      //! @}
      //! \name Mandatory Requirements
      //! @{
    
    public:

      //! \copydoc SBL::Modules::Module_base::run
      inline void run(bool verbose, std::ostream& out);

      //! \copydoc SBL::Modules::Module_base::is_runnable
      inline bool is_runnable(void)const;

      //! \copydoc SBL::Modules::Module_base::statistics
      inline void statistics(std::ostream& out);

      //! \copydoc SBL::Modules::Module_base::clone
      inline Self* clone(void)const;

      //! \copydoc SBL::Modules::Module_base::get_name
      inline std::string get_name(void)const;

      //! @}
      //! \name Optional Requirements
      //! @{
    
    public:

      //! \copydoc SBL::Modules::Module_base::get_options(void)const
      inline const boost::program_options::options_description* get_options(void)const;

      //! \copydoc SBL::Modules::Module_base::get_options(void)
      inline boost::program_options::options_description*& get_options(void);

      //! \copydoc SBL::Modules::Module_base::check_options
      inline bool check_options(std::string& message)const;

      //! \copydoc SBL::Modules::Module_base::get_output_prefix
      inline std::string get_output_prefix(void)const;

      //! \copydoc SBL::Modules::Module_base::report
      inline void report(const std::string& prefix);

      //! @}
      //! \name Internal Methods
      //! @{

    private:

      template <class MSWChainComplex>
      inline void build_stable_manifold_partition(MSWChainComplex& MSW);

      template <class MSWChainComplex>
      inline void load_MSW(MSWChainComplex*& MSW);

      template <class MSWChainComplex>
      inline void cut_coalescence_forest(MSWChainComplex& MSW);

      //! Print the persistence diagram into a txt file, and run gnuplot for showing it.
      inline void show_persistence_diagram(const std::string& prefix, bool show);

      //! Print the coalescence forest into a eps file, and run xpdf for showing it.
      inline void show_coalescence_forest(const std::string& prefix, bool show);

      //! @}

    };//end class T_Morse_Smale_Witten_chain_complex_module

    //Implementation

    template <class ModuleTraits, bool MaximumTag>
    T_Morse_Smale_Witten_chain_complex_module<ModuleTraits, MaximumTag>::
    T_Morse_Smale_Witten_chain_complex_module(void)
      : Base(MaximumTag ? "Watershed Transform for Maxima" : "Watershed Transform for Minima"),
	m_graph(NULL),
	m_get_height(NULL),
	m_MSW_filename(""),
	m_MSW(NULL),
	m_MSW_reversed(NULL),
	m_coalescence_forest(NULL),
	m_persistence_threshold(-1),
	m_sublevelset_threshold(0),
	m_no_popup(false),
	m_report_full_basins(false),
	m_show_trees(0)
    {
      Base::get_options()->add_options()
	("persistence-threshold", boost::program_options::value<double>(&this->m_persistence_threshold)->default_value(-1),"Persistence threshold (default -1, i.e no persistence).")
	("sublevelset-threshold", boost::program_options::value<double>(&this->m_sublevelset_threshold)->default_value(0),"Sublevelset threshold (default 0, i.e no sublevelset).")
	("no-popup", boost::program_options::value<bool>(&this->m_no_popup)->default_value(false)->implicit_value(true),"Prevent the graphical display of the persistence diagram and the disconnectivity forest.")
	("show-trees", boost::program_options::value<unsigned>(&this->m_show_trees)->default_value(0),"Show only the n trees with the largest number of leaves in the disconnecitivty forest (default: show the whole forest).")
	("split-basins", boost::program_options::value<bool>(&this->m_report_full_basins)->default_value(false)->implicit_value(true),"Report each persistent basin into a separate plain text file (default is: a single serialized xml file).")
	("MSW-filename", boost::program_options::value<std::string>(&this->m_MSW_filename)->default_value(""),"Load the MSW chain complex instead of computing it.");
    }

    template <class ModuleTraits, bool MaximumTag>
    T_Morse_Smale_Witten_chain_complex_module<ModuleTraits, MaximumTag>::
    T_Morse_Smale_Witten_chain_complex_module(const Self& other)
      : Base(),
	m_graph(NULL),
	m_get_height(NULL),
	m_MSW_filename(""),
	m_MSW(NULL),
	m_MSW_reversed(NULL),
	m_coalescence_forest(NULL),
	m_persistence_threshold(other.m_persistence_threshold),
	m_sublevelset_threshold(other.m_sublevelset_threshold),
	m_no_popup(other.m_no_popup),
	m_report_full_basins(other.m_report_full_basins),
	m_show_trees(other.m_show_trees)
    {
    }

    template <class ModuleTraits, bool MaximumTag>
    T_Morse_Smale_Witten_chain_complex_module<ModuleTraits, MaximumTag>::
    ~T_Morse_Smale_Witten_chain_complex_module(void)
    {
      // if(this->m_coalescence_forest != NULL)
      // 	delete this->m_coalescence_forest;
      this->m_coalescence_forest = NULL;
      this->m_graph = NULL;
      this->m_get_height = NULL;
      if(this->m_MSW != NULL)
	delete this->m_MSW;
      this->m_MSW = NULL;
      if(this->m_MSW_reversed != NULL)
	delete this->m_MSW_reversed;
      this->m_MSW_reversed = NULL;
    }

    template <class ModuleTraits, bool MaximumTag>
    typename T_Morse_Smale_Witten_chain_complex_module<ModuleTraits, MaximumTag>::Nearest_neighbors_graph*&
    T_Morse_Smale_Witten_chain_complex_module<ModuleTraits, MaximumTag>::
    get_nearest_neighbors_graph(void)
    {
      return this->m_graph;
    }

    template <class ModuleTraits, bool MaximumTag>
    typename T_Morse_Smale_Witten_chain_complex_module<ModuleTraits, MaximumTag>::Height_function*&
    T_Morse_Smale_Witten_chain_complex_module<ModuleTraits, MaximumTag>::
    get_height_function_functor(void)
    {
      return this->m_get_height;
    }

    template <class ModuleTraits, bool MaximumTag>
    typename T_Morse_Smale_Witten_chain_complex_module<ModuleTraits, MaximumTag>::Vertex_set_partition&
    T_Morse_Smale_Witten_chain_complex_module<ModuleTraits, MaximumTag>::
    get_sublevelset_partition(void)
    {
      return this->m_sublevelset_partition;
    }

    template <class ModuleTraits, bool MaximumTag>
    const typename T_Morse_Smale_Witten_chain_complex_module<ModuleTraits, MaximumTag>::Vertex_set_partition&
    T_Morse_Smale_Witten_chain_complex_module<ModuleTraits, MaximumTag>::
    get_sublevelset_partition(void)const
    {
      return this->m_sublevelset_partition;
    }

    template <class ModuleTraits, bool MaximumTag>
    typename T_Morse_Smale_Witten_chain_complex_module<ModuleTraits, MaximumTag>::Vertex_set_partition&
    T_Morse_Smale_Witten_chain_complex_module<ModuleTraits, MaximumTag>::
    get_stable_manifold_partition(void)
    {
      return this->m_stable_manifold_partition;
    }

    template <class ModuleTraits, bool MaximumTag>
    const typename T_Morse_Smale_Witten_chain_complex_module<ModuleTraits, MaximumTag>::Vertex_set_partition&
    T_Morse_Smale_Witten_chain_complex_module<ModuleTraits, MaximumTag>::
    get_stable_manifold_partition(void)const
    {
      return this->m_stable_manifold_partition;
    }

    template <class ModuleTraits, bool MaximumTag>
    typename T_Morse_Smale_Witten_chain_complex_module<ModuleTraits, MaximumTag>::Coalescence_forest&
    T_Morse_Smale_Witten_chain_complex_module<ModuleTraits, MaximumTag>::
    get_coalescence_forest(void)
    {
      assert(this->m_coalescence_forest != NULL);
      return *this->m_coalescence_forest;
    }

    template <class ModuleTraits, bool MaximumTag>
    const typename T_Morse_Smale_Witten_chain_complex_module<ModuleTraits, MaximumTag>::Coalescence_forest&
    T_Morse_Smale_Witten_chain_complex_module<ModuleTraits, MaximumTag>::
    get_coalescence_forest(void)const
    {
      assert(this->m_coalescence_forest != NULL);
      return *this->m_coalescence_forest;
    }

    template <class ModuleTraits, bool MaximumTag>
    void
    T_Morse_Smale_Witten_chain_complex_module<ModuleTraits, MaximumTag>::
    run(bool verbose, std::ostream& out)
    {
      assert(this->m_graph != NULL);
      assert(this->m_get_height != NULL);

      if(MaximumTag)
	{
	  if(this->m_MSW_filename.compare("") != 0)
	    {
	      this->m_MSW_reversed = new MSW_chain_complex_reversed(*(Height_function_reversed*)this->m_get_height);
	      this->load_MSW(this->m_MSW_reversed);
	    }
	  else
	    {
	      this->m_MSW_reversed = new MSW_chain_complex_reversed(*(Height_function_reversed*)this->m_get_height);
	      MSW_chain_complex_reversed_builder builder;
	      builder(*this->m_graph, *this->m_MSW_reversed, *(Height_function_reversed*)this->m_get_height);
	    }
	  if(this->m_persistence_threshold >= 0)
	    this->m_MSW_reversed->cancel_pairs(this->m_persistence_threshold);
	  if(this->m_sublevelset_threshold != 0)
	    this->m_MSW_reversed->get_sublevelsets(this->m_sublevelset_threshold, std::back_inserter(this->m_sublevelset_partition));
	  if(this->m_coalescence_forest != NULL)
	    delete this->m_coalescence_forest;
	  this->m_coalescence_forest = new Coalescence_forest();
	  if(this->m_sublevelset_threshold != 0)
	    this->m_MSW_reversed->build_coalescence_forest(this->get_coalescence_forest(), this->m_sublevelset_threshold);
	  else
	    this->m_MSW_reversed->build_coalescence_forest(this->get_coalescence_forest());
	  if(this->m_show_trees > 0)
	    this->cut_coalescence_forest(*this->m_MSW_reversed);
	  this->build_stable_manifold_partition(*this->m_MSW_reversed);
	  this->m_MSW_reversed->get_persistence_diagram(std::back_inserter(this->m_persistence_diagram));
	}
      else
	{
	  if(this->m_MSW_filename.compare("") != 0)
	    {
	      this->m_MSW = new MSW_chain_complex(*this->m_get_height);
	      this->load_MSW(this->m_MSW);
	    }
	  else
	    {
	      this->m_MSW = new MSW_chain_complex(*this->m_get_height);
	      MSW_chain_complex_builder builder;
	      builder(*this->m_graph, *this->m_MSW, *this->m_get_height);
	    }
	  if(this->m_persistence_threshold >= 0)
	    this->m_MSW->cancel_pairs(this->m_persistence_threshold);
	  if(this->m_sublevelset_threshold != 0)
	    this->m_MSW->get_sublevelsets(this->m_sublevelset_threshold, std::back_inserter(this->m_sublevelset_partition));
	  if(this->m_coalescence_forest != NULL)
	    delete this->m_coalescence_forest;
	  this->m_coalescence_forest = new Coalescence_forest();
	  if(this->m_sublevelset_threshold != 0)
	    this->m_MSW->build_coalescence_forest(this->get_coalescence_forest(), this->m_sublevelset_threshold);
	  else
	    this->m_MSW->build_coalescence_forest(this->get_coalescence_forest());
	  if(this->m_show_trees > 0)
	    this->cut_coalescence_forest(*this->m_MSW);
	  this->build_stable_manifold_partition(*this->m_MSW);
	  this->m_MSW->get_persistence_diagram(std::back_inserter(this->m_persistence_diagram));
	}

    }

    template <class ModuleTraits, bool MaximumTag>
    bool
    T_Morse_Smale_Witten_chain_complex_module<ModuleTraits, MaximumTag>::
    is_runnable(void)const
    {
      return this->m_graph != NULL && this->m_get_height != NULL;
    }

    template <class ModuleTraits, bool MaximumTag>
    void
    T_Morse_Smale_Witten_chain_complex_module<ModuleTraits, MaximumTag>::
    statistics(std::ostream& out)
    {
      if(MaximumTag)
	{
	  out << "Number of critical vertices of index 0: " << this->m_MSW_reversed->get_number_of_critical_vertices(0) << std::endl;
	  out << "Number of critical vertices of index 1: " << this->m_MSW_reversed->get_number_of_critical_vertices(1) << std::endl;
	}
      else
	{
	  out << "Number of critical vertices of index 0: " << this->m_MSW->get_number_of_critical_vertices(0) << std::endl;
	  out << "Number of critical vertices of index 1: " << this->m_MSW->get_number_of_critical_vertices(1) << std::endl;
	}
      if(this->m_sublevelset_threshold != 0)
	{
	  out << "Number of clusters for sublevelset partition: " << this->m_sublevelset_partition.size() << std::endl;
	  out << "Size of clusters for sublevelset partition:";
	  for(typename Vertex_set_partition::const_iterator it = this->m_sublevelset_partition.begin(); it != this->m_sublevelset_partition.end(); it++)
	    out << " " << (*it).size();
	  out << std::endl;
	}
      out << "Number of clusters for stable manifold partition: " << this->m_stable_manifold_partition.size() << std::endl;
      out << "Size of clusters for stable manifold partition:";
      for(typename Vertex_set_partition::const_iterator it = this->m_stable_manifold_partition.begin(); it != this->m_stable_manifold_partition.end(); it++)
	out << " " << (*it).size();
      out << std::endl;

      if(!this->m_no_popup)
	{
	  this->show_persistence_diagram("tmp_", true);
	  this->show_coalescence_forest("tmp_", true);
	}
    }

    template <class ModuleTraits, bool MaximumTag>
    T_Morse_Smale_Witten_chain_complex_module<ModuleTraits, MaximumTag>*
    T_Morse_Smale_Witten_chain_complex_module<ModuleTraits, MaximumTag>::
    clone(void)const
    {
      return new Self(*this);
    }

    template <class ModuleTraits, bool MaximumTag>
    std::string
    T_Morse_Smale_Witten_chain_complex_module<ModuleTraits, MaximumTag>::
    get_name(void)const
    {
      return "SBL::Modules::T_Morse_Smale_Witten_chain_complex_module";
    }

    template <class ModuleTraits, bool MaximumTag>
    const boost::program_options::options_description*
    T_Morse_Smale_Witten_chain_complex_module<ModuleTraits, MaximumTag>::
    get_options(void)const
    {
      return Base::get_options();
    }

    template <class ModuleTraits, bool MaximumTag>
    boost::program_options::options_description*&
    T_Morse_Smale_Witten_chain_complex_module<ModuleTraits, MaximumTag>::
    get_options(void)
    {
      return Base::get_options();
    }

    template <class ModuleTraits, bool MaximumTag>
    bool 
    T_Morse_Smale_Witten_chain_complex_module<ModuleTraits, MaximumTag>::
    check_options(std::string& message)const
    {
      return Base::check_options(message);
    }

    template <class ModuleTraits, bool MaximumTag>
    std::string
    T_Morse_Smale_Witten_chain_complex_module<ModuleTraits, MaximumTag>::
    get_output_prefix(void)const
    {
      std::string prefix = "";
      
      if(this->m_sublevelset_threshold != 0)
	{
	  std::ostringstream threshold_oss;
	  threshold_oss << this->m_sublevelset_threshold;
	  std::string threshold = threshold_oss.str();
	  int i = threshold.find_first_of('.');
	  if(i != std::string::npos)
	    threshold = threshold.replace(i, 1, "_dot_");
	  prefix += "_sublevelset_" + threshold + "_";
	}
      
      if(this->m_persistence_threshold >= 0)
	{
	  std::ostringstream threshold_oss;
	  threshold_oss << this->m_persistence_threshold;
	  std::string threshold = threshold_oss.str();
	  int i = threshold.find_first_of('.');
	  if(i != std::string::npos)
	    threshold = threshold.replace(i, 1, "_dot_");
	  prefix += "_persistence_" + threshold + "_";
	}
      return prefix;
    }

    template <class ModuleTraits, bool MaximumTag>
    void
    T_Morse_Smale_Witten_chain_complex_module<ModuleTraits, MaximumTag>::
    report(const std::string& prefix)
    {
      this->show_persistence_diagram(prefix, false);
      this->show_coalescence_forest(prefix, false);

      //Report the stable manifold partition
      if(this->m_report_full_basins)
	{
	  for(typename Vertex_set_partition::const_iterator it = this->m_stable_manifold_partition.begin(); it != this->m_stable_manifold_partition.end(); it++)
	    {
	      std::ostringstream filename;
	      filename << prefix << "_stable_manifold_cluster_" << (*it).front() << ".txt";
	      std::ofstream out(filename.str().c_str());
	      
	      for(typename std::list<Graph_vertex>::const_iterator jt = (*it).begin(); jt != (*it).end(); jt++)
		out << *jt << std::endl;
	      out.close();
	    }
	}
      else
	{
	  std::string filename = prefix + "_stable_manifold_clusters.xml";
	  std::ofstream out(filename.c_str());
	  boost::archive::xml_oarchive* xml = new boost::archive::xml_oarchive(out);
	  *xml << boost::serialization::make_nvp("number_of_clusters", this->m_stable_manifold_partition);
	  delete xml;
	  out.close();
	}

      //Report sublevelset partition, if any
      if(this->m_sublevelset_threshold != 0)
	{
	  if(this->m_report_full_basins)
	    {
	      for(typename Vertex_set_partition::const_iterator it = this->m_sublevelset_partition.begin(); it != this->m_sublevelset_partition.end(); it++)
		{
		  std::ostringstream filename;
		  filename << prefix << "_sublevelset_cluster_" << (*it).front() << ".txt";
		  std::ofstream out(filename.str().c_str());
	      
		  for(typename std::list<Graph_vertex>::const_iterator jt = (*it).begin(); jt != (*it).end(); jt++)
		    out << *jt << std::endl;
		  out.close();
		}
	    }
	  else
	    {
	      std::string filename = prefix + "_sublevelset_clusters.xml";
	      std::ofstream out(filename.c_str());
	      boost::archive::xml_oarchive* xml = new boost::archive::xml_oarchive(out);
	      *xml << boost::serialization::make_nvp("number_of_clusters", this->m_sublevelset_partition);
	      delete xml;
	      out.close();
	    }
	}

      //Report the MSW chain complex
      std::string filename = prefix + "_MSW_chain_complex.xml";
      std::ofstream out(filename.c_str());
      boost::archive::xml_oarchive* xml = new boost::archive::xml_oarchive(out);
      if(MaximumTag)
	*xml << boost::serialization::make_nvp("MSW_chain_complex", *this->m_MSW_reversed);
      else
	*xml << boost::serialization::make_nvp("MSW_chain_complex", *this->m_MSW);

      delete xml;
      out.close();
    }

    template <class ModuleTraits, bool MaximumTag>
    template <class MSWChainComplex>
    void
    T_Morse_Smale_Witten_chain_complex_module<ModuleTraits, MaximumTag>::
    build_stable_manifold_partition(MSWChainComplex& MSW)
    {

      for(typename boost::graph_traits<Coalescence_forest>::vertex_iterator
	    it = boost::vertices(this->get_coalescence_forest()).first; it != boost::vertices(this->get_coalescence_forest()).second; it++)
	if(boost::out_degree(*it, this->get_coalescence_forest()) == 0)
	  {
	    this->m_stable_manifold_partition.push_back(std::list<Graph_vertex>());
	    this->m_stable_manifold_partition.back().push_back(MSW.get_critical_point(this->get_coalescence_forest()[*it]));
	    std::copy(MSW.get_stable_manifold(this->get_coalescence_forest()[*it]).begin(), MSW.get_stable_manifold(this->get_coalescence_forest()[*it]).end(), 
		      std::back_inserter(this->m_stable_manifold_partition.back()));

	    for(typename MSWChainComplex::Cofaces_iterator
		  jt = MSW.cofaces_begin(this->get_coalescence_forest()[*it]); jt != MSW.cofaces_end(this->get_coalescence_forest()[*it]); jt++)
	      {
		bool is_lowest_minimum = true;
		for(typename MSWChainComplex::Faces_iterator
		      kt = MSW.faces_begin(*jt); kt != MSW.faces_end(*jt) && is_lowest_minimum; kt++)
		  if(MSW.get_lower_bound_of_stable_manifold(*kt) < MSW.get_lower_bound_of_stable_manifold(this->get_coalescence_forest()[*it]))
		    is_lowest_minimum = false;
		if(is_lowest_minimum)
		  this->m_stable_manifold_partition.back().push_back(MSW.get_critical_point(*jt));
	      }
	  }
    }

    template <class ModuleTraits, bool MaximumTag>
    template <class MSWChainComplex>
    void
    T_Morse_Smale_Witten_chain_complex_module<ModuleTraits, MaximumTag>::
    load_MSW(MSWChainComplex*& MSW)
    {
      std::ifstream in(this->m_MSW_filename.c_str());
      boost::archive::xml_iarchive* xml = new boost::archive::xml_iarchive(in);
      *xml >> boost::serialization::make_nvp("MSW_chain_complex", *MSW);
      delete xml;
      in.close();
    }

    template <class ModuleTraits, bool MaximumTag>
    template <class MSWChainComplex>
    void
    T_Morse_Smale_Witten_chain_complex_module<ModuleTraits, MaximumTag>::
    cut_coalescence_forest(MSWChainComplex& MSW)
    {
      //computes the number of points per tree of the forest.
      std::map<typename boost::graph_traits<Coalescence_forest>::vertex_descriptor, unsigned> roots_to_size;
      for(typename boost::graph_traits<Coalescence_forest>::vertex_iterator
	    it = boost::vertices(this->get_coalescence_forest()).first; it != boost::vertices(this->get_coalescence_forest()).second; it++)
	{
	  typename boost::graph_traits<Coalescence_forest>::vertex_descriptor root = *it;
	  while(boost::in_degree(root, this->get_coalescence_forest()) > 0)
	    root = boost::source(*boost::in_edges(root, this->get_coalescence_forest()).first, this->get_coalescence_forest());
	  if(roots_to_size.find(root) == roots_to_size.end())
	    {
	      roots_to_size.insert(std::make_pair(root, MSW.get_stable_manifold(this->get_coalescence_forest()[root]).size() + 1));
	      if(root != *it)
		roots_to_size.insert(std::make_pair(root, MSW.get_stable_manifold(this->get_coalescence_forest()[*it]).size() + 1));
	    }
	  else
	    roots_to_size[root] += MSW.get_stable_manifold(this->get_coalescence_forest()[*it]).size() + 1;
	}

      //sorts the trees by increasing number of points.
      std::multimap<unsigned, typename boost::graph_traits<Coalescence_forest>::vertex_descriptor> sorted_roots;
      for(typename std::map<typename boost::graph_traits<Coalescence_forest>::vertex_descriptor, unsigned>::const_iterator
	    it = roots_to_size.begin(); it != roots_to_size.end(); it++)
	sorted_roots.insert(std::make_pair(it->second, it->first));

      //builds a temporary forest that will contain at most show_trees
      //trees (at most due to the case show_trees larger than number
      //of trees)
      unsigned n = 0;
      Coalescence_forest temp_forest;
      for(typename std::multimap<unsigned, typename boost::graph_traits<Coalescence_forest>::vertex_descriptor>::const_reverse_iterator
	    it = sorted_roots.rbegin(); it != sorted_roots.rend() && n < this->m_show_trees; it++, n++)
	{
	  typename boost::graph_traits<Coalescence_forest>::vertex_descriptor 
	    u = boost::add_vertex(this->get_coalescence_forest()[(*it).second], temp_forest);
	  std::map<typename boost::graph_traits<Coalescence_forest>::vertex_descriptor, 
		   typename boost::graph_traits<Coalescence_forest>::vertex_descriptor> vertices_map;
	  vertices_map.insert(std::make_pair((*it).second, u));

	  //visit the tree recursevely from the root to the leaves.
	  std::stack<typename boost::graph_traits<Coalescence_forest>::vertex_descriptor> tree;
	  tree.push((*it).second);
	  while(!tree.empty())
	    {
	      typename boost::graph_traits<Coalescence_forest>::vertex_descriptor v = tree.top();
	      tree.pop();
	      for(typename boost::graph_traits<Coalescence_forest>::adjacency_iterator
		    jt = boost::adjacent_vertices(v, this->get_coalescence_forest()).first; 
		  jt != boost::adjacent_vertices(v, this->get_coalescence_forest()).second; jt++)
		{
		  typename boost::graph_traits<Coalescence_forest>::vertex_descriptor 
		    w = boost::add_vertex(this->get_coalescence_forest()[*jt], temp_forest);
		  boost::add_edge(vertices_map[v], w, temp_forest);
		  vertices_map.insert(std::make_pair(*jt, w));
		  tree.push(*jt);		  
		}
	    }
	}

      //clear the coalescence forest and rebuilds it.
      this->get_coalescence_forest().clear();
      std::map<typename boost::graph_traits<Coalescence_forest>::vertex_descriptor, 
	       typename boost::graph_traits<Coalescence_forest>::vertex_descriptor> vertices_map;
      for(typename boost::graph_traits<Coalescence_forest>::vertex_iterator
	    it = boost::vertices(temp_forest).first; it != boost::vertices(temp_forest).second; it++)
	vertices_map.insert(std::make_pair(*it, boost::add_vertex(temp_forest[*it], this->get_coalescence_forest())));
      for(typename boost::graph_traits<Coalescence_forest>::edge_iterator
	    it = boost::edges(temp_forest).first; it != boost::edges(temp_forest).second; it++)
	boost::add_edge(vertices_map[boost::source(*it, temp_forest)],
			vertices_map[boost::target(*it, temp_forest)], this->get_coalescence_forest());
    }

    template <class ModuleTraits, bool MaximumTag>
    void
    T_Morse_Smale_Witten_chain_complex_module<ModuleTraits, MaximumTag>::
    show_persistence_diagram(const std::string& prefix, bool show)
    {
      std::vector<std::pair<typename Height_function::FT, typename Height_function::FT> > intervals;
      for(unsigned i = 0; i < this->m_persistence_diagram.size(); i++)
	if(MaximumTag)
	  intervals.push_back(std::make_pair((*this->m_get_height)(this->m_MSW_reversed->get_critical_point(this->m_persistence_diagram[i].first)), 
					     (*this->m_get_height)(this->m_MSW_reversed->get_critical_point(this->m_persistence_diagram[i].second))));
	else
	  intervals.push_back(std::make_pair((*this->m_get_height)(this->m_MSW->get_critical_point(this->m_persistence_diagram[i].first)), 
					     (*this->m_get_height)(this->m_MSW->get_critical_point(this->m_persistence_diagram[i].second))));
	  
      std::string out_filename = prefix + "_persistence_diagram.txt";
      std::ofstream out(out_filename.c_str());
      for(unsigned i = 0; i < intervals.size(); i++)
	out << intervals[i].first << " " << intervals[i].second << std::endl;
      out.close();

      if(show && intervals.size() < 2)
	{
	  std::cerr << "Warning: less than two persistence intervals in the diagram, no diagram will be shown" << std::endl;
	  return;
	}

      std::string out_filename_plot = prefix + "_persistence_diagram.plot";
      std::ofstream out_plot(out_filename_plot.c_str());
      if(show)
	{
	  out_plot << "set nokey" << std::endl;
	  out_plot << "set terminal pdf" << std::endl;
	  out_plot << "set output \"" << prefix << "_persistence_diagram.pdf\"" << std::endl;
	  out_plot << "plot \"" << out_filename << "\" notitle" << std::endl;
	  out_plot << "set terminal pdf" << std::endl;
	  out_plot << "set output \"" << prefix << "_persistence_diagram.pdf\"" << std::endl;
	  out_plot << "minr = GPVAL_DATA_X_MIN" << std::endl;
	  out_plot << "if(GPVAL_DATA_X_MIN > GPVAL_DATA_Y_MIN) minr = GPVAL_DATA_Y_MIN" << std::endl;
	  out_plot << "maxr = GPVAL_DATA_X_MAX" << std::endl;
	  out_plot << "if(GPVAL_DATA_X_MAX < GPVAL_DATA_Y_MAX) maxr = GPVAL_DATA_Y_MAX" << std::endl;
	  out_plot << "set xrange [minr : maxr]" << std::endl;
	  out_plot << "set yrange [minr : maxr]" << std::endl;
	  out_plot << "replot x with lines notitle" << std::endl;
	  out_plot.close();
	  std::string cmd = "gnuplot -persist '" + out_filename_plot + "'; xpdf " + prefix + "_persistence_diagram.pdf&";
	  std::system(cmd.c_str());
	}
      else
	{
	  out_plot << "set nokey" << std::endl;
	  out_plot << "set terminal pdf" << std::endl;
	  out_plot << "set output '/dev/null'" << std::endl;
	  out_plot << "plot \"" << out_filename << "\" notitle" << std::endl;
	  out_plot << "minr = GPVAL_DATA_X_MIN" << std::endl;
	  out_plot << "if(GPVAL_DATA_X_MIN > GPVAL_DATA_Y_MIN) minr = GPVAL_DATA_Y_MIN" << std::endl;
	  out_plot << "maxr = GPVAL_DATA_X_MAX" << std::endl;
	  out_plot << "if(GPVAL_DATA_X_MAX < GPVAL_DATA_Y_MAX) maxr = GPVAL_DATA_Y_MAX" << std::endl;
	  out_plot << "set xrange [minr : maxr]" << std::endl;
	  out_plot << "set yrange [minr : maxr]" << std::endl;	  
	  out_plot << "set terminal pdf" << std::endl;
	  out_plot << "set output \"" << prefix << "_persistence_diagram.pdf\"" << std::endl;
	  out_plot << "replot x with lines notitle" << std::endl;
	  out_plot.close();
	  std::string cmd = "gnuplot '" + out_filename_plot + "'" ;
	  std::system(cmd.c_str());
	}
    }

    template <class ModuleTraits, bool MaximumTag>
    void T_Morse_Smale_Witten_chain_complex_module<ModuleTraits, MaximumTag>::
    show_coalescence_forest(const std::string& prefix, bool show)
    {
      std::ofstream out((prefix + "_coalescence_forest.eps").c_str());
      
      if(MaximumTag)
	{ 
	  Height_function_reversed_for_embedder get_height;
	  get_height.MSW = this->m_MSW_reversed;
	  Embedder_reversed embedder(this->get_coalescence_forest(), &get_height);
	  Drawer_reversed   drawer(embedder, out);
	  for(typename boost::graph_traits<Coalescence_forest>::edge_iterator
		it = boost::edges(this->get_coalescence_forest()).first; it != boost::edges(this->get_coalescence_forest()).second; it++)
	    drawer(boost::source(*it, this->get_coalescence_forest()), boost::target(*it, this->get_coalescence_forest()), this->get_coalescence_forest());
	}
      else
	{
	  Height_function_for_embedder get_height;
	  get_height.MSW = this->m_MSW;
	  Embedder embedder(this->get_coalescence_forest(), &get_height);
	  Drawer   drawer(embedder, out);
	  for(typename boost::graph_traits<Coalescence_forest>::edge_iterator
		it = boost::edges(this->get_coalescence_forest()).first; it != boost::edges(this->get_coalescence_forest()).second; it++)
	    drawer(boost::source(*it, this->get_coalescence_forest()), boost::target(*it, this->get_coalescence_forest()), this->get_coalescence_forest());
	}
	      
      out.close();

      if(show)
	{
	  std::string cmd = "ps2pdf " + prefix + "_coalescence_forest.eps; xpdf " + prefix + "_coalescence_forest.pdf&" ;
	  std::system(cmd.c_str());
	}
    }

  }//end Modules

}//end SBL
  

#endif
