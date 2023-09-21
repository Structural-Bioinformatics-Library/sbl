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
#ifndef _SBL_MODULES_MORSE_THEORY_BASED_ANALYZER_MODULE_HPP_
#define _SBL_MODULES_MORSE_THEORY_BASED_ANALYZER_MODULE_HPP_

/**
   \file Morse_theory_based_analyzer_module.hpp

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

#ifndef _SBL_GT_MORSE_SMALE_WITTEN_CHAIN_COMPLEX_HPP_
#include <SBL/GT/Morse_Smale_Witten_chain_complex.hpp>
#endif

#ifndef _SBL_GT_MORSE_SMALE_WITTEN_CHAIN_COMPLEX_FROM_WEIGHTED_GRAPH_BUILDER_HPP_
#include <SBL/GT/Morse_Smale_Witten_chain_complex_from_weighted_graph_builder.hpp>
#endif

#ifndef _SBL_GT_MORSE_SMALE_WITTEN_CHAIN_COMPLEX_FROM_NNG_BUILDER_HPP_
#include <SBL/GT/Morse_Smale_Witten_chain_complex_from_NNG_builder.hpp>
#endif

#ifndef _SBL_GT_MORSE_THEORY_BASED_ANALYZER_HPP_
#include <SBL/GT/Morse_theory_based_analyzer.hpp>
#endif

#ifndef _SBL_GT_BETTI_NUMBERS_1_HPP_
#include <SBL/GT/Betti_numbers_1.hpp>
#endif

#ifndef _SBL_MODULES_MODULE_BASE_HPP_
#include <SBL/Modules/Module_base.hpp>
#endif

#ifndef _SBL_IO_DISCONNECTIVITY_FOREST_EMBEDDER_HPP_
#include <SBL/IO/Disconnectivity_forest_embedder.hpp>
#endif

#ifndef _SBL_IO_DISCONNECTIVITY_FOREST_VIEWER_EPS_HPP_
#include <SBL/IO/Disconnectivity_forest_viewer_eps.hpp>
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
    template <class ModuleTraits, class MorseSmaleWittenChainComplex>  class T_Morse_theory_based_analyzer_module;
    template <class ModuleTraits>                                      class T_Morse_theory_based_analyzer_for_NNG_module;
    template <class ModuleTraits, class GraphType, class GetWeight>    class T_Morse_theory_based_analyzer_for_vertex_weighted_graph_module;
    template <class ModuleTraits, class GraphType, class GetWeight>    class T_Morse_theory_based_analyzer_for_weighted_graph_module;

    /**
       \sbl_add_package_main_class{Morse_theory_based_analyzer, T_Morse_theory_based_analyzer_module,    
       Generic manager for reading arguments of the program and run the calculations,

       \tparam ModuleTraits Model of a traits class
       defining the types used in the manager (see
       T_Conformational_clustering_traits).
       }
    */
    template <class ModuleTraits, class MorseSmaleWittenChainComplex = typename ModuleTraits::Morse_Smale_Witten_chain_complex>
    class T_Morse_theory_based_analyzer_module : public SBL::Modules::Module_base
    {

      //Types

    public:
      typedef T_Morse_theory_based_analyzer_module<ModuleTraits, MorseSmaleWittenChainComplex>       Self;
      typedef SBL::Modules::Module_base                                                              Base;

      //! \name Traits Requirements
      //! @{

    public:

      typedef MorseSmaleWittenChainComplex                                                      Morse_Smale_Witten_chain_complex;

      //! @}
      //! \name Other Types
      //! @{

    public:

      typedef SBL::GT::T_Morse_theory_based_analyzer<Morse_Smale_Witten_chain_complex>          Morse_theory_based_analyzer;
      typedef typename Morse_theory_based_analyzer::Point                                       Point;
      typedef typename Morse_theory_based_analyzer::FT                                          FT;
      typedef typename Morse_theory_based_analyzer::Persistence_diagram                         Persistence_diagram;

      typedef std::vector<std::pair<FT, FT> >                                                   Persistence_intervals_container;
      typedef typename Morse_theory_based_analyzer::Disconnectivity_forest                      Disconnectivity_forest;
      typedef typename Morse_theory_based_analyzer::Stable_manifold_partition                   Stable_manifold_partition;
      typedef typename Morse_theory_based_analyzer::Sublevelsets_connected_components           Sublevelsets_connected_components;

    private:
      
      typedef SBL::IO::T_Disconnectivity_forest_embedder<Disconnectivity_forest, Morse_Smale_Witten_chain_complex>      Embedder;
      typedef SBL::IO::T_Disconnectivity_forest_viewer_eps<Disconnectivity_forest, Embedder>    Viewer;
      typedef typename Morse_Smale_Witten_chain_complex::Directed_acyclic_graph                 Directed_acyclic_graph;
      typedef SBL::GT::T_Betti_numbers_1<typename Directed_acyclic_graph::Graph>                Betti_numbers_1;

      //! @}
      //! \name Attributes
      //! @{

    private:

      //! Input MSW chain complex
      Morse_Smale_Witten_chain_complex*               m_MSW;

      //! Output analyzer
      Morse_theory_based_analyzer*                    m_analyzer;

      //! Output sublevelsets
      Sublevelsets_connected_components               m_sublevelsets_connected_components;

      //! Output partition
      Stable_manifold_partition                       m_stable_manifold_partition;

      //! Output persistence diagram
      Persistence_intervals_container                 m_persistence_intervals;

      //! Output cut disconnectivity forest only for display.
      Disconnectivity_forest                          m_cut_forest;

      //! Output grouped 1-saddles disconnectivity forest only for display.
      Disconnectivity_forest                          m_grouped_saddles_forest;

      //! Input file for the MSW to load if any
      static std::string                              s_MSW_filename;
      //! Parameter for setting the persistence threshold.
      static double                                   s_persistence_threshold;

      //! Parameter for setting the sublevelset threshold.
      static double                                   s_sublevelset_threshold;

      //! Parameter for not poping graphic windows during the execution of the module.
      static bool                                     s_show_diagrams;

      //! Parameter for reporting the clusters in different files.
      static bool                                     s_report_individual_basins;

      //! Parameter for adjusting the number of trees to show on the forest.
      static unsigned                                 s_keep_largest_ccs;

      //! Parameter for clubing the 1-saddles within the given interval of height.
      static double                                   s_delta_height;

      //! Parameter for viewing labels with leaves of the DG.
      static bool                                     s_is_dg_with_labels;

      //! Parameter stating whether saddle points should be reported within stable manifolds.
      static bool                                     s_skip_saddle_SM;


      //! \cond INTERNAL_PUBLIC_METHODS
  
      //! @}
      //! \name Constructors / Destructors
      //! @{
    
    public:

      //! Constructs the module with default parameters, and no input / output..
      inline T_Morse_theory_based_analyzer_module(void);

      //! Constructs the module by cloning the parameters but not the input / output.
      inline T_Morse_theory_based_analyzer_module(const Self& other);

      //! Destructs the internal (if any) functors.
      inline ~T_Morse_theory_based_analyzer_module(void);

      //! \endcond

      //! @}
      //! \name Parameters
      //! @{
    
    public:

      inline static bool& get_show_diagrams(void);

      //! @}
      //! \name Input Accessors
      //! @{
    
    public:

      inline Morse_Smale_Witten_chain_complex*& get_Morse_Smale_Witten_chain_complex(void);

    protected:

      static inline const std::string& get_Morse_Smale_Witten_chain_complex_filename(void);

      //! @}
      //! \name Output Accessors
      //! @{
    
    public:

      inline const Morse_theory_based_analyzer& get_Morse_theory_based_analyzer(void)const;

      inline Morse_theory_based_analyzer& get_Morse_theory_based_analyzer(void);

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

      //! \copydoc SBL::Modules::Module_base::get_name
      inline std::string get_name(void)const override;

      //! @}
      //! \name Optional Requirements
      //! @{
    
    public:

      //! \copydoc SBL::Modules::Module_base::add_options
      inline boost::program_options::options_description add_options(void) override;

      //! \copydoc SBL::Modules::Module_base::check_options
      inline bool check_options(std::string& message) const override;

      //! \copydoc SBL::Modules::Module_base::get_output_prefix
      inline std::string get_output_prefix(void) const override;

      //! \copydoc SBL::Modules::Module_base::report
      inline void report(const std::string& prefix) override;

      //! @}
      //! \name Internal Methods
      //! @{

    private:

      template <class MSWChainComplex>
      inline void load_MSW(MSWChainComplex*& MSW);

      inline void club_saddles_in_disconnectivity_forest(const Disconnectivity_forest& forest);

      //! Print the persistence diagram into a txt file, and run gnuplot for showing it.
      inline void report_show_persistence_diagram(const std::string& prefix, bool show);

      //! Dump the persistence histogram: txt and pdf formats
      inline void report_persistence_histogram(const std::string& prefix);
      
      //! Print the disconnectivity forest into a eps file, and run xpdf for showing it.
      inline void show_disconnectivity_forest(const Disconnectivity_forest& forest, const std::string& prefix, bool show);
      
       //! todo check leaders only?
      inline void report_stable_manifold_cluster_leaders(const std::string& prefix);
      
      //! Report the stable manifold partition: in a single (xml) files, or in separated txt files
      inline void report_stable_manifold_clusters(const std::string& prefix);

      //! todo Report sublevel set partition
      inline void report_sublevelsets_partition(const std::string& prefix);
      
      //! @}

    };//end class T_Morse_theory_based_analyzer_module

    /**
       \sbl_add_package_main_class{Morse_theory_based_analyzer, T_Morse_theory_based_analyzer_for_NNG_module,    
       Generic manager for reading arguments of the program and run the calculations,

       \tparam ModuleTraits Model of a traits class
       defining the types used in the manager (see
       T_Conformational_clustering_traits).

       }
    */
    template <class ModuleTraits>
    class T_Morse_theory_based_analyzer_for_NNG_module : 
      public T_Morse_theory_based_analyzer_module<ModuleTraits, 
						  typename SBL::GT::T_Morse_Smale_Witten_chain_complex_from_NNG_builder<typename ModuleTraits::Nearest_neighbors_graph, 
															typename ModuleTraits::Morse_function, 
															typename ModuleTraits::Distance_graph_function>::Morse_Smale_Witten_chain_complex>
    {

      //Types

    public:

      typedef T_Morse_theory_based_analyzer_for_NNG_module<ModuleTraits>            Self;

      //! \name Traits Requirements
      //! @{

    public:

      typedef typename ModuleTraits::Nearest_neighbors_graph                                    Nearest_neighbors_graph;
      typedef typename ModuleTraits::Morse_function                                             Morse_function;
      typedef typename ModuleTraits::Distance_graph_function                                    Distance_graph_function;

      //! @}
      //! \name Other Types
      //! @{

    public:

      typedef SBL::GT::T_Morse_Smale_Witten_chain_complex_from_NNG_builder<Nearest_neighbors_graph, Morse_function>                           Morse_Smale_Witten_chain_complex_builder;
      typedef SBL::GT::T_Morse_Smale_Witten_chain_complex_from_NNG_builder<Nearest_neighbors_graph, Morse_function, Distance_graph_function>  Morse_Smale_Witten_chain_complex_builder_normalized;

      typedef typename Morse_Smale_Witten_chain_complex_builder::Morse_Smale_Witten_chain_complex                                              Morse_Smale_Witten_chain_complex;
      typedef T_Morse_theory_based_analyzer_module<ModuleTraits, Morse_Smale_Witten_chain_complex>                                             Base;

      //! @}
      //! \name Attributes
      //! @{

    private:

      Nearest_neighbors_graph* m_nng;

      Morse_function*          m_Morse_function;
      
      static bool              s_normalize_gradient;
      
      static bool              s_report_MSW_as_txt;

      //! \cond INTERNAL_PUBLIC_METHODS

      //! @}
      //! \name Constructors / Destructors
      //! @{
    
    public:

      //! Constructs the module with default parameters, and no input / output..
      inline T_Morse_theory_based_analyzer_for_NNG_module(void);

      //! Constructs the module by cloning the parameters but not the input / output.
      inline T_Morse_theory_based_analyzer_for_NNG_module(const Self& other);

      //! Destructs the internal (if any) functors.
      inline ~T_Morse_theory_based_analyzer_for_NNG_module(void);

      //! \endcond

      //! @}
      //! \name Input Accessors
      //! @{
    
    public:

      inline Nearest_neighbors_graph*& get_nearest_neighbors_graph(void);

      inline Morse_function*& get_Morse_function(void);

      //! @}
      //! \name Mandatory Requirements
      //! @{
    
    public:

      //! \copydoc SBL::Modules::Module_base::run
      inline void run(unsigned verbose, std::ostream& out) override;

      //! \copydoc SBL::Modules::Module_base::is_runnable
      inline bool is_runnable(void) const override;

      //! \copydoc SBL::Modules::Module_base::get_name
      inline std::string get_name(void) const override;

      //! @}
      //! \name Optional Requirements
      //! @{
    
    public:

      //! \copydoc SBL::Modules::Module_base::report
      inline void report(const std::string& prefix) override;

      inline boost::program_options::options_description add_options() override;

      //! @}

    };//end class T_Morse_theory_based_analyzer_for_NNG_module

    /**
       \sbl_add_package_main_class{Morse_theory_based_analyzer, T_Morse_theory_based_analyzer_for_vertex_weighted_graph_module,    
       Generic manager for reading arguments of the program and run the calculations,

       \tparam ModuleTraits Model of a traits class
       defining the types used in the manager (see
       T_Conformational_clustering_traits).

       }
    */
    template <class ModuleTraits, class GraphType = typename ModuleTraits::Graph, class GetWeight = typename ModuleTraits::Get_weight>
    class T_Morse_theory_based_analyzer_for_vertex_weighted_graph_module : 
      public T_Morse_theory_based_analyzer_module
    <ModuleTraits, 
     typename SBL::GT::T_Morse_Smale_Witten_chain_complex_from_vertex_weighted_graph_builder
     <GraphType, GetWeight>::Morse_Smale_Witten_chain_complex>
    {

      //Types

    public:

      typedef GraphType                                                  Graph;

      typedef GetWeight                                                  Get_weight;

      typedef T_Morse_theory_based_analyzer_for_vertex_weighted_graph_module<ModuleTraits, Graph, Get_weight> Self;


      //! \name Other Types
      //! @{

    public:

      typedef SBL::GT::T_Morse_Smale_Witten_chain_complex_from_vertex_weighted_graph_builder
      <Graph, Get_weight>                                                                       Morse_Smale_Witten_chain_complex_builder;

      typedef typename Morse_Smale_Witten_chain_complex_builder::Morse_function                 Morse_function;

      typedef typename Morse_Smale_Witten_chain_complex_builder::
      Morse_Smale_Witten_chain_complex                                                          Morse_Smale_Witten_chain_complex;
 
      typedef T_Morse_theory_based_analyzer_module<ModuleTraits, 
						   Morse_Smale_Witten_chain_complex>            Base;

      //! @}
      //! \name Attributes
      //! @{

    private:

      Graph*              m_graph;

      Morse_function*     m_Morse_function;

    //! \cond INTERNAL_PUBLIC_METHODS
  
      //! @}
      //! \name Constructors / Destructors
      //! @{
    
    public:

      //! Constructs the module with default parameters, and no input / output..
      inline T_Morse_theory_based_analyzer_for_vertex_weighted_graph_module(void);

      //! Constructs the module by cloning the parameters but not the input / output.
      inline T_Morse_theory_based_analyzer_for_vertex_weighted_graph_module(const Self& other);

      //! Destructs the internal (if any) functors.
      inline ~T_Morse_theory_based_analyzer_for_vertex_weighted_graph_module(void);

      //! \endcond

      //! @}
      //! \name Input Accessors
      //! @{
    
    public:

      inline Graph*& get_weighted_graph(void);

      inline Morse_function*& get_Morse_function(void);

      //! @}
      //! \name Mandatory Requirements
      //! @{
    
    public:

      //! \copydoc SBL::Modules::Module_base::run
      inline void run(unsigned verbose, std::ostream& out) override;

      //! \copydoc SBL::Modules::Module_base::is_runnable
      inline bool is_runnable(void) const override;

      //! \copydoc SBL::Modules::Module_base::get_name
      inline std::string get_name(void) const override;

      //! @}
      //! \name Optional Requirements
      //! @{
    
    public:

      //! \copydoc SBL::Modules::Module_base::report
      inline void report(const std::string& prefix) override;

    };//end class T_Morse_theory_based_analyzer_for_vertex_weighted_graph_module

    /**
       \sbl_add_package_main_class{Morse_theory_based_analyzer, T_Morse_theory_based_analyzer_for_weighted_graph_module,    
       Generic manager for reading arguments of the program and run the calculations,

       \tparam ModuleTraits Model of a traits class
       defining the types used in the manager (see
       T_Conformational_clustering_traits).

       }
    */
    template <class ModuleTraits, class GraphType = typename ModuleTraits::Graph, class GetWeight = typename ModuleTraits::Get_weight>
    class T_Morse_theory_based_analyzer_for_weighted_graph_module : 
      public T_Morse_theory_based_analyzer_module
    <ModuleTraits, 
     typename SBL::GT::T_Morse_Smale_Witten_chain_complex_from_weighted_graph_builder
     <GraphType, GetWeight>::Morse_Smale_Witten_chain_complex>
    {

      //Types

    public:

      typedef GraphType                                                  Graph;

      typedef GetWeight                                                  Get_weight;

      typedef T_Morse_theory_based_analyzer_for_weighted_graph_module<ModuleTraits, Graph, Get_weight> Self;

      //! @}
      //! \name Other Types
      //! @{

    public:

      typedef SBL::GT::T_Morse_Smale_Witten_chain_complex_from_weighted_graph_builder
      <Graph, Get_weight>                                                                       Morse_Smale_Witten_chain_complex_builder;

      typedef typename Morse_Smale_Witten_chain_complex_builder::Morse_function                 Morse_function;

      typedef typename Morse_Smale_Witten_chain_complex_builder::
      Morse_Smale_Witten_chain_complex                                                          Morse_Smale_Witten_chain_complex;
 
      typedef T_Morse_theory_based_analyzer_module<ModuleTraits, 
						   Morse_Smale_Witten_chain_complex>            Base;

      //! @}
      //! \name Attributes
      //! @{

    private:

      Graph*              m_graph;

      Morse_function*     m_Morse_function;

    //! \cond INTERNAL_PUBLIC_METHODS
  
      //! @}
      //! \name Constructors / Destructors
      //! @{
    
    public:

      //! Constructs the module with default parameters, and no input / output..
      inline T_Morse_theory_based_analyzer_for_weighted_graph_module(void);

      //! Constructs the module by cloning the parameters but not the input / output.
      inline T_Morse_theory_based_analyzer_for_weighted_graph_module(const Self& other);

      //! Destructs the internal (if any) functors.
      inline ~T_Morse_theory_based_analyzer_for_weighted_graph_module(void);

      //! \endcond

      //! @}
      //! \name Input Accessors
      //! @{
    
    public:

      inline Graph*& get_weighted_graph(void);

      inline Morse_function*& get_Morse_function(void);

      //! @}
      //! \name Mandatory Requirements
      //! @{
    
    public:

      //! \copydoc SBL::Modules::Module_base::run
      inline void run(unsigned verbose, std::ostream& out) override;

      //! \copydoc SBL::Modules::Module_base::is_runnable
      inline bool is_runnable(void) const override;

      //! \copydoc SBL::Modules::Module_base::get_name
      inline std::string get_name(void) const override;

      //! @}
      //! \name Optional Requirements
      //! @{
    
    public:

      //! \copydoc SBL::Modules::Module_base::report
      inline void report(const std::string& prefix) override;

    };//end class T_Morse_theory_based_analyzer_for_weighted_graph_module

    //Implementation

    template <class ModuleTraits, class MorseSmaleWittenChainComplex>
    std::string T_Morse_theory_based_analyzer_module<ModuleTraits, MorseSmaleWittenChainComplex>::s_MSW_filename = "";

    template <class ModuleTraits, class MorseSmaleWittenChainComplex>
    double T_Morse_theory_based_analyzer_module<ModuleTraits, MorseSmaleWittenChainComplex>::s_persistence_threshold = -1;

    template <class ModuleTraits, class MorseSmaleWittenChainComplex>
    double T_Morse_theory_based_analyzer_module<ModuleTraits, MorseSmaleWittenChainComplex>::s_sublevelset_threshold = 0;

    template <class ModuleTraits, class MorseSmaleWittenChainComplex>
    bool T_Morse_theory_based_analyzer_module<ModuleTraits, MorseSmaleWittenChainComplex>::s_show_diagrams = false;

    template <class ModuleTraits, class MorseSmaleWittenChainComplex>
    bool T_Morse_theory_based_analyzer_module<ModuleTraits, MorseSmaleWittenChainComplex>::s_report_individual_basins = false;

    template <class ModuleTraits, class MorseSmaleWittenChainComplex>
    unsigned T_Morse_theory_based_analyzer_module<ModuleTraits, MorseSmaleWittenChainComplex>::s_keep_largest_ccs = 0;

    template <class ModuleTraits, class MorseSmaleWittenChainComplex>
    double T_Morse_theory_based_analyzer_module<ModuleTraits, MorseSmaleWittenChainComplex>::s_delta_height = -1;

    template <class ModuleTraits, class MorseSmaleWittenChainComplex>
    bool T_Morse_theory_based_analyzer_module<ModuleTraits, MorseSmaleWittenChainComplex>::s_is_dg_with_labels = false;
    
    template <class ModuleTraits, class MorseSmaleWittenChainComplex>
    bool T_Morse_theory_based_analyzer_module<ModuleTraits, MorseSmaleWittenChainComplex>::s_skip_saddle_SM = true;
    
    //! \cond INTERNAL_PUBLIC_METHODS

    template <class ModuleTraits, class MorseSmaleWittenChainComplex>
    T_Morse_theory_based_analyzer_module<ModuleTraits, MorseSmaleWittenChainComplex>::
    T_Morse_theory_based_analyzer_module(void)
      : Base(),
	m_MSW(NULL),
	m_analyzer(NULL)
    {
    }

    template <class ModuleTraits, class MorseSmaleWittenChainComplex>
    T_Morse_theory_based_analyzer_module<ModuleTraits, MorseSmaleWittenChainComplex>::
    T_Morse_theory_based_analyzer_module(const Self& other)
      : Base(),
	m_MSW(NULL),
	m_analyzer(NULL)
    {
    }

    template <class ModuleTraits, class MorseSmaleWittenChainComplex>
    T_Morse_theory_based_analyzer_module<ModuleTraits, MorseSmaleWittenChainComplex>::
    ~T_Morse_theory_based_analyzer_module(void)
    {
      if(this->m_analyzer != NULL)
	delete this->m_analyzer;
      this->m_analyzer = NULL;

      if(Self::s_MSW_filename.compare("") != 0 && this->m_MSW != NULL)
	delete this->m_MSW;
      this->m_MSW = NULL;
    }

    //! \endcond

    template <class ModuleTraits, class MorseSmaleWittenChainComplex>
    bool&
    T_Morse_theory_based_analyzer_module<ModuleTraits, MorseSmaleWittenChainComplex>::
    get_show_diagrams(void)
    {
      return Self::s_show_diagrams;
    }
    
    template <class ModuleTraits, class MorseSmaleWittenChainComplex>
    MorseSmaleWittenChainComplex*&
    T_Morse_theory_based_analyzer_module<ModuleTraits, MorseSmaleWittenChainComplex>::
    get_Morse_Smale_Witten_chain_complex(void)
    {
      return this->m_MSW;
    }

    template <class ModuleTraits, class MorseSmaleWittenChainComplex>
    typename T_Morse_theory_based_analyzer_module<ModuleTraits, MorseSmaleWittenChainComplex>::Morse_theory_based_analyzer&
    T_Morse_theory_based_analyzer_module<ModuleTraits, MorseSmaleWittenChainComplex>::
    get_Morse_theory_based_analyzer(void)
    {
      assert(this->m_analyzer != NULL);
      return *this->m_analyzer;
    }

    template <class ModuleTraits, class MorseSmaleWittenChainComplex>
    const typename T_Morse_theory_based_analyzer_module<ModuleTraits, MorseSmaleWittenChainComplex>::Morse_theory_based_analyzer&
    T_Morse_theory_based_analyzer_module<ModuleTraits, MorseSmaleWittenChainComplex>::
    get_Morse_theory_based_analyzer(void)const
    {
      assert(this->m_analyzer != NULL);
      return *this->m_analyzer;
    }

    template <class ModuleTraits, class MorseSmaleWittenChainComplex>
    const std::string&
    T_Morse_theory_based_analyzer_module<ModuleTraits, MorseSmaleWittenChainComplex>::
    get_Morse_Smale_Witten_chain_complex_filename(void)
    {
      return Self::s_MSW_filename;
    }

    template <class ModuleTraits, class MorseSmaleWittenChainComplex>
    void
    T_Morse_theory_based_analyzer_module<ModuleTraits, MorseSmaleWittenChainComplex>::
    run(unsigned verbose, std::ostream& out)
    {
      if(Self::s_MSW_filename.compare("") != 0){
	if(this->m_MSW == NULL)
	  this->m_MSW = new MorseSmaleWittenChainComplex();
	this->load_MSW(this->m_MSW);

      }

      this->m_analyzer = new Morse_theory_based_analyzer(*this->m_MSW);

      // std::cerr <<  "xfc skip saddles sm bool " << Self::s_skip_saddle_SM;      
      this->m_MSW->set_skip_saddle_SM_switch( Self::s_skip_saddle_SM );
      
      //keep only the most important c.cs
      if(Self::s_keep_largest_ccs > 0)
	{
	  SBL::CADS::T_Union_find_contains_with_map<typename Morse_Smale_Witten_chain_complex::Critical_vertex> uf;
	  for(typename Morse_Smale_Witten_chain_complex::Critical_vertices_iterator it = this->m_MSW->critical_vertices_begin();
	      it != this->m_MSW->critical_vertices_end(); it++)
	    uf.make_set(*it);                   
          for(typename Morse_Smale_Witten_chain_complex::Directed_acyclic_graph::Edges_iterator it = this->m_MSW->get_directed_acyclic_graph().edges_begin();
              it != this->m_MSW->get_directed_acyclic_graph().edges_end(); it++)                                       
	    uf.union_sets(uf.find_vertex(this->m_MSW->get_directed_acyclic_graph().get_parent(*it)),
			  uf.find_vertex(this->m_MSW->get_directed_acyclic_graph().get_child(*it)));

	  // record cc by size
	  std::multimap<unsigned, typename SBL::CADS::T_Union_find_contains_with_map<typename Morse_Smale_Witten_chain_complex::Critical_vertex>::Vertex*> size_to_vertex;
	  for(typename SBL::CADS::T_Union_find_contains_with_map<typename Morse_Smale_Witten_chain_complex::Critical_vertex>::Leaders_iterator 
		it = uf.leaders_begin(); it != uf.leaders_end(); it++)
	    {
	      unsigned size = 0;
	      for(typename SBL::CADS::T_Union_find_contains_with_map<typename Morse_Smale_Witten_chain_complex::Critical_vertex>::Independent_set_iterator 
		    jt = uf.independent_set_begin(*it); jt != uf.independent_set_end(*it); jt++)
		size += this->m_MSW->get_stable_manifold((*jt)->data()).size() + 1;
	      size_to_vertex.insert(std::make_pair(size, *it));
	    }
	  // remove small cc
	  while(size_to_vertex.size() > Self::s_keep_largest_ccs){
	      this->m_MSW->remove_connected_component(size_to_vertex.begin()->second->data());
	      size_to_vertex.erase(size_to_vertex.begin());
	    }
	}//end s_keep_largest_ccs

      delete this->m_analyzer;
      this->m_analyzer = new Morse_theory_based_analyzer(*this->m_MSW);                                                                    
                                                                   
      if(Self::s_persistence_threshold >= 0)                                                                                                
        this->m_analyzer->simplify(Self::s_persistence_threshold);     

      if(Self::s_sublevelset_threshold != 0)
	this->m_analyzer->get_sublevelsets_connected_components(Self::s_sublevelset_threshold, std::back_inserter(this->m_sublevelsets_connected_components));

      if(Self::s_delta_height > 0)
	{
	  this->club_saddles_in_disconnectivity_forest(this->m_analyzer->get_disconnectivity_forest());
	}

      // nb: should saddles be reported within stable manifolds?
      this->m_analyzer->get_stable_manifold_partition(std::back_inserter(this->m_stable_manifold_partition), Self::s_skip_saddle_SM);
      
      this->m_analyzer->get_persistence_intervals(std::inserter(this->m_persistence_intervals, this->m_persistence_intervals.begin()));

    }

    template <class ModuleTraits, class MorseSmaleWittenChainComplex>
    bool
    T_Morse_theory_based_analyzer_module<ModuleTraits, MorseSmaleWittenChainComplex>::
    is_runnable(void)const
    {
      return true;
    }

    template <class ModuleTraits, class MorseSmaleWittenChainComplex>
    void
    T_Morse_theory_based_analyzer_module<ModuleTraits, MorseSmaleWittenChainComplex>::
    statistics(std::ostream& out)
    {
      out << "Number of critical vertices of index 0: " << this->m_MSW->get_number_of_critical_vertices(0) << std::endl;

      std::multiset<unsigned> number_of_faces;
      for(typename Morse_Smale_Witten_chain_complex::Critical_vertices_of_same_index_iterator it = this->m_MSW->critical_vertices_begin(1);
	  it != this->m_MSW->critical_vertices_end(1); it++)
	number_of_faces.insert(this->m_MSW->get_number_of_faces(*it));

      out << "Number of regular critical vertices of index 1: " << number_of_faces.count(2) << std::endl;
      out << "Number of degenerated critical vertices (num, #faces): ";
      for(typename std::multiset<unsigned>::const_iterator it = number_of_faces.upper_bound(2); it != number_of_faces.end(); it = number_of_faces.upper_bound(*it))
	out << " (" << number_of_faces.count(*it) << ", " << *it << ")";
      out << std::endl;

      typename Betti_numbers_1::result_type res = Betti_numbers_1()(this->m_MSW->get_directed_acyclic_graph().get_graph());
      out << "Number of connected components, i.e Betti_0: " << boost::get<0>(res) << std::endl;

      //Show the composition of connected components by kipping sublevelsets with infinite value
      Sublevelsets_connected_components ccs;
      this->m_analyzer->get_sublevelsets_connected_components(std::numeric_limits<FT>::max(), std::back_inserter(ccs));
      std::multiset<unsigned> size_of_ccs;
      for(typename Sublevelsets_connected_components::const_iterator it = ccs.begin(); it != ccs.end(); it++)
	size_of_ccs.insert((*it).size());
      out << "Size of connected components (num, size):";
      for(typename std::multiset<unsigned>::const_iterator it = size_of_ccs.begin(); it != size_of_ccs.end(); it = size_of_ccs.upper_bound(*it))
	out << " (" << size_of_ccs.count(*it) << ", " << *it << ")";
      out << std::endl;

      out << "Number of cycles (after simplification), i.e Betti_1: " << boost::get<1>(res) << std::endl;

      if(Self::s_sublevelset_threshold != 0)
	{
	  out << "Number of clusters for sublevelsets connected_components: " << this->m_sublevelsets_connected_components.size() << std::endl;
	  out << "Size of sublevelsets connected components (num, size):";
	  std::multiset<unsigned> size_of_clusters;
	  for(typename Sublevelsets_connected_components::const_iterator
		it = this->m_sublevelsets_connected_components.begin(); it != this->m_sublevelsets_connected_components.end(); it++)
	    size_of_clusters.insert((*it).size());

	  for(typename std::multiset<unsigned>::const_iterator it = size_of_clusters.begin(); it != size_of_clusters.end(); it = size_of_clusters.upper_bound(*it))
	    out << " (" << size_of_clusters.count(*it) << ", " << *it << ")";
	  out << std::endl;
	}

      out << "Number of clusters for stable manifold partition: " << this->m_stable_manifold_partition.size() << std::endl;
      out << "Size of stable manifolds, i.e Watershed (num, size):";
      std::multiset<unsigned> size_of_clusters;
      for(typename Stable_manifold_partition::const_iterator
	    it = this->m_stable_manifold_partition.begin(); it != this->m_stable_manifold_partition.end(); it++)
	size_of_clusters.insert((*it).size());
      
      unsigned total = 0;
      for(typename std::multiset<unsigned>::const_iterator it = size_of_clusters.begin(); it != size_of_clusters.end(); it = size_of_clusters.upper_bound(*it))
	{out << " (" << size_of_clusters.count(*it) << ", " << *it << ")";
	 total += size_of_clusters.count(*it) * (*it);
	}
      out << std::endl;
      out << "cumulated size over all clusters " << total << "\n";
      
      if(Self::s_show_diagrams)
	{
	  this->report_show_persistence_diagram("tmp_", true);
	  if(Self::s_delta_height > 0)
	    this->show_disconnectivity_forest(this->m_grouped_saddles_forest, "tmp_", true);
	  else
	    this->show_disconnectivity_forest(this->m_analyzer->get_disconnectivity_forest(), "tmp_", true);
	}

    }

    template <class ModuleTraits, class MorseSmaleWittenChainComplex>
    std::string
    T_Morse_theory_based_analyzer_module<ModuleTraits, MorseSmaleWittenChainComplex>::
    get_name(void)const
    {
      return "Morse_theory_based_analyzer";
    }

    template <class ModuleTraits, class MorseSmaleWittenChainComplex>
    boost::program_options::options_description
    T_Morse_theory_based_analyzer_module<ModuleTraits, MorseSmaleWittenChainComplex>::
    add_options(void)
    { 
      boost::program_options::options_description options("Morse Theory Based Analyzer");
      options.add_options()
	("persistence-threshold", boost::program_options::value<double>(&Self::s_persistence_threshold)->default_value(-1, "-1"),"Persistence threshold (default -1, i.e no persistence).")
	("sublevelset-threshold", boost::program_options::value<double>(&Self::s_sublevelset_threshold)->default_value(0, "0"),"Sublevelset threshold (default 0, i.e no sublevelset).")
	("show-diagrams", boost::program_options::bool_switch(&Self::s_show_diagrams),"Display the persistence diagram and the disconnectivity forest.")
	("keep-largest-ccs", boost::program_options::value<unsigned>(&Self::s_keep_largest_ccs)->default_value(0),"Keep only the n ccs with the largest number of points (default: keep all ccs.")
	("club-saddles", boost::program_options::value<double>(&Self::s_delta_height)->default_value(-1, "-1"),"Club the saddles in the displayed disconnectivity forest within intervals of the input size.")
	("view-labels", boost::program_options::bool_switch(&Self::s_is_dg_with_labels)->default_value(false)->implicit_value(true),"Add labels to the leaves of the disconnectivity forest.")
 	("skip-saddle-SM", boost::program_options::bool_switch(&Self::s_skip_saddle_SM),"In stable manifolds: skip saddles.")
	("split-basins", boost::program_options::bool_switch(&Self::s_report_individual_basins)->default_value(false)->implicit_value(true),"Report each persistent basin into a separate plain text file (default is: a single serialized xml file).")
	("MSW-filename", boost::program_options::value<std::string>(&Self::s_MSW_filename)->default_value(""),"Load the MSW chain complex instead of computing it.");
      return options;
    }

    template <class ModuleTraits, class MorseSmaleWittenChainComplex>
    bool 
    T_Morse_theory_based_analyzer_module<ModuleTraits, MorseSmaleWittenChainComplex>::
    check_options(std::string& message)const
    {
      return Base::check_options(message);
    }

    template <class ModuleTraits, class MorseSmaleWittenChainComplex>
    std::string
    T_Morse_theory_based_analyzer_module<ModuleTraits, MorseSmaleWittenChainComplex>::
    get_output_prefix(void)const
    {
      std::string prefix = "";
      
      if(Self::s_sublevelset_threshold != 0)
	{
	  std::ostringstream threshold_oss;
	  threshold_oss << Self::s_sublevelset_threshold;
	  std::string threshold = threshold_oss.str();
	  std::size_t i = threshold.find_first_of('.');
	  if(i != std::string::npos)
	    threshold = threshold.replace(i, 1, "dot");
	  prefix += "_sublevelset_" + threshold + "_";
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

    template <class ModuleTraits, class MorseSmaleWittenChainComplex>
    void
    T_Morse_theory_based_analyzer_module<ModuleTraits, MorseSmaleWittenChainComplex>::
    report(const std::string& prefix)
    {
      this->report_show_persistence_diagram(prefix, false);

      this->report_persistence_histogram(prefix);
      
      if(Self::s_delta_height > 0) 	this->show_disconnectivity_forest(this->m_grouped_saddles_forest, prefix, false);
      else                      	this->show_disconnectivity_forest(this->m_analyzer->get_disconnectivity_forest(), prefix, false);
      
      // Leader of each element of the partition
      this->report_stable_manifold_cluster_leaders(prefix);

      //Report the stable manifold partition: in a single (xml) files, or in separated txt files
      this->report_stable_manifold_clusters(prefix);
      
      this->report_sublevelsets_partition(prefix);
    }

    template <class ModuleTraits, class MorseSmaleWittenChainComplex>
    template <class MSWChainComplex>
    void
    T_Morse_theory_based_analyzer_module<ModuleTraits, MorseSmaleWittenChainComplex>::
    load_MSW(MSWChainComplex*& MSW)
    {
      std::ifstream in(Self::s_MSW_filename.c_str());
      boost::archive::xml_iarchive* xml = new boost::archive::xml_iarchive(in);
      //TODO: if start from 1 instead 0 !!!!!!!
      *xml >> boost::serialization::make_nvp("MSW_chain_complex", *MSW);
      delete xml;
      in.close();
    }

    template <class ModuleTraits, class MorseSmaleWittenChainComplex>                                                                    
    void
    T_Morse_theory_based_analyzer_module<ModuleTraits, MorseSmaleWittenChainComplex>::
    club_saddles_in_disconnectivity_forest(const Disconnectivity_forest& forest)
    {
      //first,  collect the roots that are not leaves.
      std::map<typename boost::graph_traits<Disconnectivity_forest>::vertex_descriptor,
	       typename boost::graph_traits<Disconnectivity_forest>::vertex_descriptor> old_vertex_to_new_vertex;
      std::stack<typename boost::graph_traits<Disconnectivity_forest>::vertex_descriptor> vertices;
      for(typename boost::graph_traits<Disconnectivity_forest>::vertex_iterator
	    it = boost::vertices(forest).first;  it != boost::vertices(forest).second; it++)
	if(boost::in_degree(*it, forest) == 0)
	  vertices.push(*it);

      //second, visit the vertices of the forest from roots to leaves:
      while(!vertices.empty())
	{
	  typename boost::graph_traits<Disconnectivity_forest>::vertex_descriptor v = vertices.top();
	  vertices.pop();

	  //look for the parent of v in forest
	  typename boost::graph_traits<Disconnectivity_forest>::vertex_descriptor parent;
	  if(boost::in_degree(v, forest) == 0)
	    parent = v;
	  else
	    parent = boost::source(*boost::in_edges(v, forest).first, forest);
	  
	  //if v is a root, add it in the new forest.
	  if(parent == v)
	    {
	      old_vertex_to_new_vertex.insert(std::make_pair(v, boost::add_vertex(forest[v], this->m_grouped_saddles_forest)));
	    }
	  else
	    {
	      //if not, if the new saddle associated to its parent is
	      //at a height less than delta_height, just map this old
	      //saddle to the parent new saddle.
	      if(this->m_MSW->get_Morse_function_value(this->m_grouped_saddles_forest[old_vertex_to_new_vertex[parent]]) <
		 Self::s_delta_height + this->m_MSW->get_Morse_function_value(forest[v]))
		old_vertex_to_new_vertex.insert(std::make_pair(v, old_vertex_to_new_vertex[parent]));
	      //otherwise, create a new saddle and add an edge from the new saddle of the parent to this saddle.
	      else
		{
		  typename boost::graph_traits<Disconnectivity_forest>::vertex_descriptor
		    u = boost::add_vertex(forest[v], this->m_grouped_saddles_forest);
		  old_vertex_to_new_vertex.insert(std::make_pair(v, u));
		  boost::add_edge(old_vertex_to_new_vertex[parent], u, this->m_grouped_saddles_forest);
		}
	    }//end v is not a root

	  //finally, add all the incident saddles of v to the stack
	  for(typename boost::graph_traits<Disconnectivity_forest>::adjacency_iterator
		it = boost::adjacent_vertices(v, forest).first; it != boost::adjacent_vertices(v, forest).second; it++)
	    vertices.push(*it);
	}
      

    }

    template <class ModuleTraits, class MorseSmaleWittenChainComplex>
    void     T_Morse_theory_based_analyzer_module<ModuleTraits, MorseSmaleWittenChainComplex>::
    report_show_persistence_diagram(const std::string& prefix, bool show)
    {	  
      std::string out_filename = prefix + "_persistence_diagram.txt";
      std::ofstream out(out_filename.c_str());
      //First plot the infinite persistent minima
      //add infinity
      std::vector<typename boost::graph_traits<Disconnectivity_forest>::vertex_descriptor> minima;
      this->m_analyzer->get_infinite_persistent_critical_vertices(std::back_inserter(minima));
      for(unsigned i = 0; i < minima.size(); i++)
	{
	  out << this->m_analyzer->get_point(minima[i])
	      << " inf "
	      << this->m_analyzer->get_Morse_function_value(minima[i])
	      << std::endl;
	}
	
      //Then plot the other minima by decreasing persistence
      for(typename Persistence_diagram::const_reverse_iterator it = this->m_analyzer->get_persistence_diagram().rbegin();  
	  it != this->m_analyzer->get_persistence_diagram().rend(); it++)
	out << this->m_analyzer->get_point((*it).first)
	    << " "
	    << this->m_analyzer->get_Morse_function_value((*it).first)
	    << " "
	    << this->m_analyzer->get_Morse_function_value((*it).second)  
	    << std::endl;
      out.close();

      if(show && this->m_analyzer->get_persistence_diagram().size() < 2)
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
	  out_plot << "plot \"" << out_filename << "\"using 2:3 notitle" << std::endl;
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
	  out_plot << "plot \"" << out_filename << "\"using 2:3 notitle" << std::endl;
	  out_plot << "minr = GPVAL_DATA_X_MIN" << std::endl;
	  out_plot << "if(GPVAL_DATA_X_MIN > GPVAL_DATA_Y_MIN) minr = GPVAL_DATA_Y_MIN" << std::endl;
	  out_plot << "maxr = GPVAL_DATA_X_MAX" << std::endl;
	  out_plot << "if(GPVAL_DATA_X_MAX < GPVAL_DATA_Y_MAX) maxr = GPVAL_DATA_Y_MAX" << std::endl;
          out_plot << "set xrange [minr-(maxr-minr)/20 : maxr+(maxr-minr)/20]" << std::endl;
          out_plot << "set yrange [minr-(maxr-minr)/20 : maxr+(maxr-minr)/20]" << std::endl;
	  out_plot << "set terminal pdf" << std::endl;
	  out_plot << "set output \"" << prefix << "_persistence_diagram.pdf\"" << std::endl;
	  out_plot << "replot x with lines notitle" << std::endl;
	  out_plot.close();
	  std::string cmd = "gnuplot '" + out_filename_plot + "'" ;
	  std::system(cmd.c_str());
	}
    }

    template <class ModuleTraits, class MorseSmaleWittenChainComplex>
    void     T_Morse_theory_based_analyzer_module<ModuleTraits, MorseSmaleWittenChainComplex>::
    report_persistence_histogram(const std::string& prefix)
    {
      //Report histogram of persistences
      std::string out_hist_filename = prefix + "_persistence_histogram.txt";
      std::ofstream out_hist(out_hist_filename.c_str());
      for(typename Persistence_diagram::const_reverse_iterator it = this->m_analyzer->get_persistence_diagram().rbegin();  
	  it != this->m_analyzer->get_persistence_diagram().rend(); it++)
	out_hist << (this->m_analyzer->get_Morse_function_value((*it).second) - 
		     this->m_analyzer->get_Morse_function_value((*it).first))
		 << std::endl;
      out_hist.close();

      std::string out_filename_r = prefix + "_persistence_histogram.r";
      std::ofstream out_r(out_filename_r.c_str());
      out_r << "pdf(\"" << prefix << "_persistence_histogram.pdf\")" << std::endl;
      out_r << "d = read.table(\"" << out_hist_filename << "\",col.name=c(\"col1\"))" << std::endl;
      out_r << "hist(d$col1, main = \"Persistences Histogram\", xlab = \"Persistence\")" << std::endl;
      out_r.close();
      std::string cmd = "Rscript '" + out_filename_r + "'" ;
      std::system(cmd.c_str());      
    }

    template <class ModuleTraits, class MorseSmaleWittenChainComplex>
    void T_Morse_theory_based_analyzer_module<ModuleTraits, MorseSmaleWittenChainComplex>::
    show_disconnectivity_forest(const Disconnectivity_forest& forest, const std::string& prefix, bool show)
    {
      std::ofstream out((prefix + "_disconnectivity_forest.eps").c_str());
      
      Embedder embedder(forest, *this->m_MSW);
      Viewer   viewer(embedder, out);
      for(typename boost::graph_traits<Disconnectivity_forest>::edge_iterator
	    it = boost::edges(forest).first; it != boost::edges(forest).second; it++)
	viewer(boost::source(*it, forest), boost::target(*it, forest), forest);
      for(typename boost::graph_traits<Disconnectivity_forest>::vertex_iterator
	    it = boost::vertices(forest).first; it != boost::vertices(forest).second; it++)
	{
	  // if(boost::degree(*it, forest) == 0)
	  //   viewer(*it);
	  if(Self::s_is_dg_with_labels && boost::out_degree(*it, forest) == 0)
	    {
	      std::ostringstream oss;
	      oss << this->m_MSW->get_critical_point(forest[*it]);
	      viewer.view_name(*it, oss.str());
	    }
	}
      out.close();

      if(show)
	{
	  std::string cmd = "convert " + prefix + "_disconnectivity_forest.eps " + prefix + "_disconnectivity_forest.pdf; xpdf " + prefix + "_disconnectivity_forest.pdf&" ;
	  std::system(cmd.c_str());
	}
    }

    // For each element of the partition, return its first element ie the leader 
    template <class ModuleTraits, class MorseSmaleWittenChainComplex>
    void T_Morse_theory_based_analyzer_module<ModuleTraits, MorseSmaleWittenChainComplex>::report_stable_manifold_cluster_leaders(const std::string& prefix){
     
      std::ostringstream filename;
      filename << prefix << "_stable_manifold_cluster_leaders.txt";
      std::ofstream out(filename.str().c_str());
      for(typename Stable_manifold_partition::const_iterator
	    it = this->m_stable_manifold_partition.begin(); it != this->m_stable_manifold_partition.end(); it++)
	out << *(*it).begin() << std::endl;
      out.close();
      }
    
   template <class ModuleTraits, class MorseSmaleWittenChainComplex>
   void T_Morse_theory_based_analyzer_module<ModuleTraits, MorseSmaleWittenChainComplex>::report_stable_manifold_clusters(const std::string& prefix)
   {
      if(Self::s_report_individual_basins)
	{
	  for(typename Stable_manifold_partition::const_iterator it = this->m_stable_manifold_partition.begin(); it != this->m_stable_manifold_partition.end(); it++)
	    {
	      std::ostringstream filename;
	      filename << prefix << "_stable_manifold_cluster_" << *(*it).begin() << ".txt";
	      std::ofstream out(filename.str().c_str());
	      
	      for(typename Stable_manifold_partition::value_type::const_iterator jt = (*it).begin(); jt != (*it).end(); jt++)
		out << *jt << std::endl;
	      out.close();
	    }
	}
      else
	{
	  std::string filename = prefix + "_stable_manifold_partition.xml";
	  std::ofstream out(filename.c_str());
	  //TODO: if start from 1 instead 0 !!!!!!!
	  boost::archive::xml_oarchive* xml = new boost::archive::xml_oarchive(out);
	  *xml << boost::serialization::make_nvp("stable_manifold_partition", this->m_stable_manifold_partition);
	  delete xml;
	  out.close();
	}
   }

   template <class ModuleTraits, class MorseSmaleWittenChainComplex>
   void T_Morse_theory_based_analyzer_module<ModuleTraits, MorseSmaleWittenChainComplex>::report_sublevelsets_partition(const std::string& prefix)   {

      //Report sublevelset partition, if any
      if(Self::s_sublevelset_threshold != 0)
	{
	  if(Self::s_report_individual_basins)
	    {
	      for(typename Sublevelsets_connected_components::const_iterator
		    it = this->m_sublevelsets_connected_components.begin(); it != this->m_sublevelsets_connected_components.end(); it++)
		{
		  std::ostringstream filename;
		  filename << prefix << "_sublevelset_cluster_" << (*it).front() << ".txt";
		  std::ofstream out(filename.str().c_str());
	      
		  for(typename Sublevelsets_connected_components::value_type::const_iterator jt = (*it).begin(); jt != (*it).end(); jt++)
		    out << *jt << std::endl;
		  out.close();
		}
	    }
	  else
	    {
	      std::string filename = prefix + "_sublevelsets_connected_components.xml";
	      std::ofstream out(filename.c_str());
	      //TODO: if start from 1 instead 0 !!!!!!!
	      boost::archive::xml_oarchive* xml = new boost::archive::xml_oarchive(out);
	      *xml << boost::serialization::make_nvp("sublevelsets_connected_components", this->m_sublevelsets_connected_components);
	      delete xml;
	      out.close();
	    }
	}     
   }

    //! \cond INTERNAL_PUBLIC_METHODS

    template <class ModuleTraits>
    bool T_Morse_theory_based_analyzer_for_NNG_module<ModuleTraits>::s_normalize_gradient = false;
    template <class ModuleTraits>
    bool T_Morse_theory_based_analyzer_for_NNG_module<ModuleTraits>::s_report_MSW_as_txt = false;

    template <class ModuleTraits>
    T_Morse_theory_based_analyzer_for_NNG_module<ModuleTraits>::
    T_Morse_theory_based_analyzer_for_NNG_module(void)
      : Base(),
	m_nng(NULL),
	m_Morse_function(NULL)
    {
    }

    template <class ModuleTraits>
    T_Morse_theory_based_analyzer_for_NNG_module<ModuleTraits>::
    T_Morse_theory_based_analyzer_for_NNG_module(const Self& other)
      : Base(other),
	m_nng(NULL),
	m_Morse_function(NULL)
    {
    }

    template <class ModuleTraits>
    T_Morse_theory_based_analyzer_for_NNG_module<ModuleTraits>::
    ~T_Morse_theory_based_analyzer_for_NNG_module(void)
    {
      this->m_nng = NULL;
      this->m_Morse_function = NULL;
      if(Base::get_Morse_Smale_Witten_chain_complex_filename().compare("") == 0 && this->get_Morse_Smale_Witten_chain_complex() != NULL)
	{
	  delete this->get_Morse_Smale_Witten_chain_complex();
	}
      this->get_Morse_Smale_Witten_chain_complex() = NULL;
    }

    //! \endcond

    template <class ModuleTraits>
    typename T_Morse_theory_based_analyzer_for_NNG_module<ModuleTraits>::Nearest_neighbors_graph*&
    T_Morse_theory_based_analyzer_for_NNG_module<ModuleTraits>::
    get_nearest_neighbors_graph(void)
    {
      return this->m_nng;
    }

    template <class ModuleTraits>
    typename T_Morse_theory_based_analyzer_for_NNG_module<ModuleTraits>::Morse_function*&
    T_Morse_theory_based_analyzer_for_NNG_module<ModuleTraits>::
    get_Morse_function(void)
    {
      return this->m_Morse_function;
    }

    template <class ModuleTraits>
    void
    T_Morse_theory_based_analyzer_for_NNG_module<ModuleTraits>::
    run(unsigned verbose, std::ostream& out)
    {
      if(Base::get_Morse_Smale_Witten_chain_complex_filename().compare("") == 0)
	{
	  if(Self::s_normalize_gradient)
	    {
	      Morse_Smale_Witten_chain_complex_builder_normalized builder;
	      this->get_Morse_Smale_Witten_chain_complex() = new typename Base::Morse_Smale_Witten_chain_complex(*this->m_Morse_function);
	      builder(*this->m_nng, *this->get_Morse_Smale_Witten_chain_complex());
	    }
	  else
	    {
	      Morse_Smale_Witten_chain_complex_builder builder;
	      this->get_Morse_Smale_Witten_chain_complex() = new typename Base::Morse_Smale_Witten_chain_complex(*this->m_Morse_function);
	      builder(*this->m_nng, *this->get_Morse_Smale_Witten_chain_complex());
	    }
	}
      else
	{
	  this->get_Morse_Smale_Witten_chain_complex() = new typename Base::Morse_Smale_Witten_chain_complex(*this->m_Morse_function);
	}
      Base::run(verbose, out);
    }

    template <class ModuleTraits>
    bool
    T_Morse_theory_based_analyzer_for_NNG_module<ModuleTraits>::
    is_runnable(void)const
    {
      return true;
    }

    template <class ModuleTraits>
    std::string
    T_Morse_theory_based_analyzer_for_NNG_module<ModuleTraits>::
    get_name(void)const
    {
      return "Morse_theory_based_analyzer";
    }


    template <class ModuleTraits>
    boost::program_options::options_description
    T_Morse_theory_based_analyzer_for_NNG_module<ModuleTraits>::
    add_options()
    {
      boost::program_options::options_description options = Base::add_options();
      options.add_options()
	("normalize-gradient", boost::program_options::bool_switch(&Self::s_normalize_gradient)->default_value(false)->implicit_value(true),"Normalize the gradient on the NNG by the distance between the vertices.")
	("report-MSW-as-txt", boost::program_options::bool_switch(&Self::s_report_MSW_as_txt)->default_value(false)->implicit_value(true),"Report the MSWCC in three text files (points, weights and edges).");
      return options;
    }

    template <class ModuleTraits>
    void
    T_Morse_theory_based_analyzer_for_NNG_module<ModuleTraits>::
    report(const std::string& prefix)
    {
      Base::report(prefix);
      //Report the MSW chain complex if it was computed
      if(this->get_Morse_Smale_Witten_chain_complex() != NULL && 
	 Base::get_Morse_Smale_Witten_chain_complex_filename().compare("") == 0)
	{
	  std::string filename = prefix + "_MSW_chain_complex.xml";
	  std::ofstream out(filename.c_str());
	  boost::archive::xml_oarchive* xml = new boost::archive::xml_oarchive(out);
	  *xml << boost::serialization::make_nvp("MSW_chain_complex-NNG_module", *this->get_Morse_Smale_Witten_chain_complex());
	  delete xml;
	  out.close();

	  if(Self::s_report_MSW_as_txt)
	    {
	      std::string points_filename = prefix + "_MSW_chain_complex_points.txt";
	      std::ofstream pout(points_filename.c_str());
	      std::string weights_filename = prefix + "_MSW_chain_complex_weights.txt";
	      std::ofstream wout(weights_filename.c_str());
	      std::map<typename Morse_Smale_Witten_chain_complex::Critical_vertex, unsigned> indices;
	      unsigned i = 0;
	      for(typename Morse_Smale_Witten_chain_complex::Critical_vertices_iterator
		    it = this->get_Morse_Smale_Witten_chain_complex()->critical_vertices_begin();
		  it != this->get_Morse_Smale_Witten_chain_complex()->critical_vertices_end();
		  it++, i++)
		{
		  pout << (*this->m_nng)[this->get_Morse_Smale_Witten_chain_complex()->get_critical_point(*it)] << std::endl;
		  wout << (this->get_Morse_Smale_Witten_chain_complex()->get_stable_manifold(*it).size() + 1) << std::endl;
		  indices.insert(std::make_pair(*it, i));
		}
	      pout.close();
	      wout.close();
	      
	      std::string edges_filename = prefix + "_MSW_chain_complex_edges.txt";
	      std::ofstream eout(edges_filename.c_str());
	      for(typename Morse_Smale_Witten_chain_complex::Directed_acyclic_graph::Edges_iterator
		    it = this->get_Morse_Smale_Witten_chain_complex()->get_directed_acyclic_graph().edges_begin();
		  it != this->get_Morse_Smale_Witten_chain_complex()->get_directed_acyclic_graph().edges_end();
		  it++)
		{
		  eout << indices[this->get_Morse_Smale_Witten_chain_complex()->get_directed_acyclic_graph().get_parent(*it)]
		       << " "
		       << indices[this->get_Morse_Smale_Witten_chain_complex()->get_directed_acyclic_graph().get_child(*it)]
		       << std::endl;
		}
	      
	      eout.close();
	      
	    }
	}
    }

    //! \cond INTERNAL_PUBLIC_METHODS

    template <class ModuleTraits, class GraphType, class GetWeight>
    T_Morse_theory_based_analyzer_for_vertex_weighted_graph_module<ModuleTraits, GraphType, GetWeight>::
    T_Morse_theory_based_analyzer_for_vertex_weighted_graph_module(void)
      : Base(),
	m_graph(NULL),
	m_Morse_function(NULL)
    {
    }
    
    template <class ModuleTraits, class GraphType, class GetWeight>
    T_Morse_theory_based_analyzer_for_vertex_weighted_graph_module<ModuleTraits, GraphType, GetWeight>::
    T_Morse_theory_based_analyzer_for_vertex_weighted_graph_module(const Self& other)
      : Base(other),
	m_graph(NULL),
	m_Morse_function(NULL)
    {
    }

    template <class ModuleTraits, class GraphType, class GetWeight>
    T_Morse_theory_based_analyzer_for_vertex_weighted_graph_module<ModuleTraits, GraphType, GetWeight>::
    ~T_Morse_theory_based_analyzer_for_vertex_weighted_graph_module(void)
    {
      this->m_graph = NULL;
      this->m_Morse_function = NULL;
      if(Base::get_Morse_Smale_Witten_chain_complex_filename().compare("") == 0 && this->get_Morse_Smale_Witten_chain_complex() != NULL)
	delete this->get_Morse_Smale_Witten_chain_complex();
      this->get_Morse_Smale_Witten_chain_complex() = NULL;
    }

    //! \endcond

    template <class ModuleTraits, class GraphType, class GetWeight>
    typename T_Morse_theory_based_analyzer_for_vertex_weighted_graph_module<ModuleTraits, GraphType, GetWeight>::Graph*&
    T_Morse_theory_based_analyzer_for_vertex_weighted_graph_module<ModuleTraits, GraphType, GetWeight>::
    get_weighted_graph(void)
    {
      return this->m_graph;
    }

    template <class ModuleTraits, class GraphType, class GetWeight>
    typename T_Morse_theory_based_analyzer_for_vertex_weighted_graph_module<ModuleTraits, GraphType, GetWeight>::Morse_function*&
    T_Morse_theory_based_analyzer_for_vertex_weighted_graph_module<ModuleTraits, GraphType, GetWeight>::
    get_Morse_function(void)
    {
      return this->m_Morse_function;
    }

    template <class ModuleTraits, class GraphType, class GetWeight>
    void
    T_Morse_theory_based_analyzer_for_vertex_weighted_graph_module<ModuleTraits, GraphType, GetWeight>::
    run(unsigned verbose, std::ostream& out)
    {
      if(Base::get_Morse_Smale_Witten_chain_complex_filename().compare("") == 0)
	{
	  Morse_Smale_Witten_chain_complex_builder builder;
	  this->get_Morse_Smale_Witten_chain_complex() = new typename Base::Morse_Smale_Witten_chain_complex(*this->m_Morse_function);
	  builder(*this->m_graph, *this->get_Morse_Smale_Witten_chain_complex());
	}
      else
	{
	  this->get_Morse_Smale_Witten_chain_complex() = new typename Base::Morse_Smale_Witten_chain_complex(*this->m_Morse_function);
	}
      Base::run(verbose, out);
    }

    template <class ModuleTraits, class GraphType, class GetWeight>
    bool
    T_Morse_theory_based_analyzer_for_vertex_weighted_graph_module<ModuleTraits, GraphType, GetWeight>::
    is_runnable(void)const
    {
      return true;
    }

    template <class ModuleTraits, class GraphType, class GetWeight>
    std::string
    T_Morse_theory_based_analyzer_for_vertex_weighted_graph_module<ModuleTraits, GraphType, GetWeight>::
    get_name(void)const
    {
      return "Morse_theory_based_analyzer";
    }

    template <class ModuleTraits, class GraphType, class GetWeight>
    void
    T_Morse_theory_based_analyzer_for_vertex_weighted_graph_module<ModuleTraits, GraphType, GetWeight>::
    report(const std::string& prefix)
    {
      Base::report(prefix);
      //Report the MSW chain complex if it was computed
      if(this->get_Morse_Smale_Witten_chain_complex() != NULL && 
	 Base::get_Morse_Smale_Witten_chain_complex_filename().compare("") == 0)
	{
	  std::string filename = prefix + "_MSW_chain_complex.xml";
	  std::ofstream out(filename.c_str());
	  boost::archive::xml_oarchive* xml = new boost::archive::xml_oarchive(out);
	  *xml << boost::serialization::make_nvp("MSW_chain_complex-vertex_weighted_graph_module", *this->get_Morse_Smale_Witten_chain_complex());
	  delete xml;
	  out.close();
	}
    }

    //! \cond INTERNAL_PUBLIC_METHODS

    template <class ModuleTraits, class GraphType, class GetWeight>
    T_Morse_theory_based_analyzer_for_weighted_graph_module<ModuleTraits, GraphType, GetWeight>::
    T_Morse_theory_based_analyzer_for_weighted_graph_module(void)
      : Base(),
	m_graph(NULL),
	m_Morse_function(NULL)
    {
    }

    template <class ModuleTraits, class GraphType, class GetWeight>
    T_Morse_theory_based_analyzer_for_weighted_graph_module<ModuleTraits, GraphType, GetWeight>::
    T_Morse_theory_based_analyzer_for_weighted_graph_module(const Self& other)
      : Base(other),
	m_graph(NULL),
	m_Morse_function(NULL)
    {
    }

    template <class ModuleTraits, class GraphType, class GetWeight>
    T_Morse_theory_based_analyzer_for_weighted_graph_module<ModuleTraits, GraphType, GetWeight>::
    ~T_Morse_theory_based_analyzer_for_weighted_graph_module(void)
    {
      this->m_graph = NULL;
      this->m_Morse_function = NULL;
      if(Base::get_Morse_Smale_Witten_chain_complex_filename().compare("") == 0 && this->get_Morse_Smale_Witten_chain_complex() != NULL)
	delete this->get_Morse_Smale_Witten_chain_complex();
      this->get_Morse_Smale_Witten_chain_complex() = NULL;
    }

    //! \endcond

    template <class ModuleTraits, class GraphType, class GetWeight>
    typename T_Morse_theory_based_analyzer_for_weighted_graph_module<ModuleTraits, GraphType, GetWeight>::Graph*&
    T_Morse_theory_based_analyzer_for_weighted_graph_module<ModuleTraits, GraphType, GetWeight>::
    get_weighted_graph(void)
    {
      return this->m_graph;
    }

    template <class ModuleTraits, class GraphType, class GetWeight>
    typename T_Morse_theory_based_analyzer_for_weighted_graph_module<ModuleTraits, GraphType, GetWeight>::Morse_function*&
    T_Morse_theory_based_analyzer_for_weighted_graph_module<ModuleTraits, GraphType, GetWeight>::
    get_Morse_function(void)
    {
      return this->m_Morse_function;
    }

    template <class ModuleTraits, class GraphType, class GetWeight>
    void
    T_Morse_theory_based_analyzer_for_weighted_graph_module<ModuleTraits, GraphType, GetWeight>::
    run(unsigned verbose, std::ostream& out)
    {
      if(Base::get_Morse_Smale_Witten_chain_complex_filename().compare("") == 0)
	{
	  Morse_Smale_Witten_chain_complex_builder builder;
	  this->get_Morse_Smale_Witten_chain_complex() = new typename Base::Morse_Smale_Witten_chain_complex(*this->m_Morse_function);
	  builder(*this->m_graph, *this->get_Morse_Smale_Witten_chain_complex());
	}
      else
	{
	  this->get_Morse_Smale_Witten_chain_complex() = new typename Base::Morse_Smale_Witten_chain_complex(*this->m_Morse_function);
	}
      Base::run(verbose, out);
    }

    template <class ModuleTraits, class GraphType, class GetWeight>
    bool
    T_Morse_theory_based_analyzer_for_weighted_graph_module<ModuleTraits, GraphType, GetWeight>::
    is_runnable(void)const
    {
      return true;
    }

    template <class ModuleTraits, class GraphType, class GetWeight>
    std::string
    T_Morse_theory_based_analyzer_for_weighted_graph_module<ModuleTraits, GraphType, GetWeight>::
    get_name(void)const
    {
      return "Morse_theory_based_analyzer";
    }

    template <class ModuleTraits, class GraphType, class GetWeight>
    void
    T_Morse_theory_based_analyzer_for_weighted_graph_module<ModuleTraits, GraphType, GetWeight>::
    report(const std::string& prefix)
    {
      Base::report(prefix);
      //Report the MSW chain complex if it was computed
      if(this->get_Morse_Smale_Witten_chain_complex() != NULL && 
	 Base::get_Morse_Smale_Witten_chain_complex_filename().compare("") == 0)
	{
	  std::string filename = prefix + "_MSW_chain_complex.xml";
	  std::ofstream out(filename.c_str());
	  boost::archive::xml_oarchive* xml = new boost::archive::xml_oarchive(out);
	  *xml << boost::serialization::make_nvp("MSW_chain_complex-weighted_graph_module", *this->get_Morse_Smale_Witten_chain_complex());
	  delete xml;
	  out.close();
	}
    }

  }//end Modules

}//end SBL
  

#endif
