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
#ifndef _SBL_MODULES_MORSE_THEORY_BASED_WATERSHED_TRANSFORM_MODULE_HPP_
#define _SBL_MODULES_MORSE_THEORY_BASED_WATERSHED_TRANSFORM_MODULE_HPP_

/**
   \file Morse_theory_based_watershed_transform_module.hpp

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

#ifndef _SBL_GT_MORSE_THEORY_BASED_WATERSHED_TRANSFORM_HPP_
#include <SBL/GT/Morse_theory_based_watershed_transform.hpp>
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

#ifndef _BOOST_SERIALIZATION_LIST_HPP_
#define _BOOST_SERIALIZATION_LIST_HPP_
#include <boost/serialization/list.hpp>
#endif

namespace SBL
{
  
  namespace Modules
  {
    
    //List of classes
    template <class ModuleTraits, bool MaximumTag> class T_Morse_theory_based_watershed_transform_module;


    /**
       \addPackageComponent{Morse_theory_based_watershed_transform, T_Morse_theory_based_watershed_transform_module,    
       Generic manager for reading arguments of the program and run the calculations,

       \tparam ModuleTraits Model of a traits class
       defining the types used in the manager (see
       T_Conformational_clustering_traits).

       TODO: a faire revivire: la persistence (uniquement dans la
       version MSW), le nb_trees et le delta_height

       }
    */
    template <class ModuleTraits, bool MaximumTag = false>
    class T_Morse_theory_based_watershed_transform_module : public SBL::Modules::Module_base
    {

      //Types

    public:

      typedef T_Morse_theory_based_watershed_transform_module<ModuleTraits, MaximumTag>            Self;

      typedef SBL::Modules::Module_base                                                            Base;

      //! \name Traits Requirements
      //! @{

    public:

      typedef typename ModuleTraits::Graph_vertex                                                  Graph_vertex;

      typedef typename ModuleTraits::Get_adjacent_vertices                                         Get_adjacent_vertices;

      typedef typename ModuleTraits::Height_function                                               Height_function;

      //! @}
      //! \name Other Types
      //! @{

    public:

      class Height_function_reversed : public Height_function
      {
      public:
	typename Height_function::FT operator()(const typename Height_function::Point& p)const
	{
	  return -Height_function::operator()(p);
	}
      };


      typedef SBL::GT::T_Morse_theory_based_watershed_transform<Graph_vertex,
								Get_adjacent_vertices,
								Height_function>                  Watershed_transform_minima;

      typedef SBL::GT::T_Morse_theory_based_watershed_transform<Graph_vertex,
								Get_adjacent_vertices,
								Height_function_reversed>         Watershed_transform_maxima;

      typedef typename Watershed_transform_minima::Morse_theory_based_coalescence_forest          Coalescence_forest;

      typedef typename Watershed_transform_minima::Vertex_set_partition                           Vertex_set_partition;

      typedef typename Watershed_transform_minima::Persistent_vertices_vector                     Persistence_diagram;

    private:

      typedef SBL::IO::T_Morse_theory_based_coalescence_forest_embedder<Coalescence_forest, 
									Height_function>          Embedder;

      typedef SBL::IO::T_Morse_theory_based_coalescence_forest_embedder<Coalescence_forest, 
									Height_function_reversed> Embedder_reversed;

      typedef SBL::IO::T_Morse_theory_based_coalescence_forest_drawer_eps<Coalescence_forest,
									  Embedder>               Drawer;

      typedef SBL::IO::T_Morse_theory_based_coalescence_forest_drawer_eps<Coalescence_forest,
									  Embedder_reversed>      Drawer_reversed;

      //! \name Attributes
      //! @{

    private:

      //! Input set of vertices
      std::list<Graph_vertex>                         m_vertices;

      //! Input adjacency functor (not mandatory if default constructible)
      Get_adjacent_vertices*                          m_get_adjacent_vertices;

      //! Input height function (not mandatory if default constructible)
      Height_function*                                m_get_height;

      //! Output partition of vertices.
      Vertex_set_partition                            m_partition;

      //! Output persistence diagram.
      Persistence_diagram                             m_persistence_diagram;

      //! Output coalescence forest.
      Coalescence_forest                              m_coalescence_forest;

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
      inline T_Morse_theory_based_watershed_transform_module(void);

      //! Constructs the module by cloning the parameters but not the input / output.
      inline T_Morse_theory_based_watershed_transform_module(const Self& other);

      //! Destructs the internal (if any) functors.
      inline ~T_Morse_theory_based_watershed_transform_module(void);

      //! \endcond

      //! @}
      //! \name Input Accessors
      //! @{
    
    public:

      inline std::list<Graph_vertex>& get_vertices(void);

      inline Get_adjacent_vertices*& get_adjacent_vertices_functor(void);

      inline Height_function*& get_height_function_functor(void);

      //! @}
      //! \name Output Accessors
      //! @{
    
    public:

      inline const Vertex_set_partition& get_vertex_set_partition(void)const;

      inline Vertex_set_partition& get_vertex_set_partition(void);

      inline const Persistence_diagram& get_persistence_diagram(void)const;

      inline Persistence_diagram& get_persistence_diagram(void);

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

      //! Print the persistence diagram into a txt file, and run gnuplot for drawing it.
      inline void show_persistence_diagram(const std::string& prefix, bool show);

      //! Print the coalescence forest into a eps file, and run xpdf for showing it.
      inline void show_coalescence_forest(const std::string& prefix, bool show);

      //! @}

    };//end class T_Morse_theory_based_watershed_transform_module

    //Implementation

    template <class ModuleTraits, bool MaximumTag>
    T_Morse_theory_based_watershed_transform_module<ModuleTraits, MaximumTag>::
    T_Morse_theory_based_watershed_transform_module(void)
      : Base(MaximumTag ? "Watershed Transform for Maxima" : "Watershed Transform for Minima"),
	m_get_adjacent_vertices(NULL),
	m_get_height(NULL),
	m_sublevelset_threshold(0),
	m_no_popup(false),
	m_report_full_basins(false),
	m_show_trees(0)
    {
      Base::get_options()->add_options()
	("sublevelset-threshold", boost::program_options::value<double>(&this->m_sublevelset_threshold)->default_value(0),"Sublevelset threshold (default 0, i.e no sublevelset).")
	("no-popup", boost::program_options::value<bool>(&this->m_no_popup)->default_value(false)->implicit_value(true),"Prevent the graphical display of the persistence diagram and the disconnectivity forest.")
	("show-trees", boost::program_options::value<unsigned>(&this->m_show_trees)->default_value(0),"Show only the n trees with the largest number of leaves in the disconnecitivty forest (default: show the whole forest).")
	("split-basins", boost::program_options::value<bool>(&this->m_report_full_basins)->default_value(false)->implicit_value(true),"Report each persistent basin into a separate plain text file (default is: a single serialized xml file).");
    }

    template <class ModuleTraits, bool MaximumTag>
    T_Morse_theory_based_watershed_transform_module<ModuleTraits, MaximumTag>::
    T_Morse_theory_based_watershed_transform_module(const Self& other)
      : Base(),
	m_get_adjacent_vertices(NULL),
	m_get_height(NULL),
	m_sublevelset_threshold(other.m_sublevelset_threshold),
	m_no_popup(other.m_no_popup),
	m_report_full_basins(other.m_report_full_basins),
	m_show_trees(other.m_show_trees)
    {
    }

    template <class ModuleTraits, bool MaximumTag>
    T_Morse_theory_based_watershed_transform_module<ModuleTraits, MaximumTag>::
    ~T_Morse_theory_based_watershed_transform_module(void)
    {
    }

    template <class ModuleTraits, bool MaximumTag>
    std::list<typename T_Morse_theory_based_watershed_transform_module<ModuleTraits, MaximumTag>::Graph_vertex>&
    T_Morse_theory_based_watershed_transform_module<ModuleTraits, MaximumTag>::
    get_vertices(void)
    {
      return this->m_vertices;
    }

    template <class ModuleTraits, bool MaximumTag>
    typename T_Morse_theory_based_watershed_transform_module<ModuleTraits, MaximumTag>::Get_adjacent_vertices*&
    T_Morse_theory_based_watershed_transform_module<ModuleTraits, MaximumTag>::
    get_adjacent_vertices_functor(void)
    {
      return this->m_get_adjacent_vertices;
    }

    template <class ModuleTraits, bool MaximumTag>
    typename T_Morse_theory_based_watershed_transform_module<ModuleTraits, MaximumTag>::Height_function*&
    T_Morse_theory_based_watershed_transform_module<ModuleTraits, MaximumTag>::
    get_height_function_functor(void)
    {
      return this->m_get_height;
    }

    template <class ModuleTraits, bool MaximumTag>
    typename T_Morse_theory_based_watershed_transform_module<ModuleTraits, MaximumTag>::Vertex_set_partition&
    T_Morse_theory_based_watershed_transform_module<ModuleTraits, MaximumTag>::
    get_vertex_set_partition(void)
    {
      return this->m_partition;
    }

    template <class ModuleTraits, bool MaximumTag>
    const typename T_Morse_theory_based_watershed_transform_module<ModuleTraits, MaximumTag>::Vertex_set_partition&
    T_Morse_theory_based_watershed_transform_module<ModuleTraits, MaximumTag>::
    get_vertex_set_partition(void)const
    {
      return this->m_partition;
    }

    template <class ModuleTraits, bool MaximumTag>
    typename T_Morse_theory_based_watershed_transform_module<ModuleTraits, MaximumTag>::Persistence_diagram&
    T_Morse_theory_based_watershed_transform_module<ModuleTraits, MaximumTag>::
    get_persistence_diagram(void)
    {
      return this->m_persistence_diagram;
    }

    template <class ModuleTraits, bool MaximumTag>
    const typename T_Morse_theory_based_watershed_transform_module<ModuleTraits, MaximumTag>::Persistence_diagram&
    T_Morse_theory_based_watershed_transform_module<ModuleTraits, MaximumTag>::
    get_persistence_diagram(void)const
    {
      return this->m_persistence_diagram;
    }

    template <class ModuleTraits, bool MaximumTag>
    typename T_Morse_theory_based_watershed_transform_module<ModuleTraits, MaximumTag>::Coalescence_forest&
    T_Morse_theory_based_watershed_transform_module<ModuleTraits, MaximumTag>::
    get_coalescence_forest(void)
    {
      return this->m_coalescence_forest;
    }

    template <class ModuleTraits, bool MaximumTag>
    const typename T_Morse_theory_based_watershed_transform_module<ModuleTraits, MaximumTag>::Coalescence_forest&
    T_Morse_theory_based_watershed_transform_module<ModuleTraits, MaximumTag>::
    get_coalescence_forest(void)const
    {
      return this->m_coalescence_forest;
    }

    template <class ModuleTraits, bool MaximumTag>
    void
    T_Morse_theory_based_watershed_transform_module<ModuleTraits, MaximumTag>::
    run(bool verbose, std::ostream& out)
    {
      assert(this->m_get_adjacent_vertices != NULL);
      assert(this->m_get_height != NULL);

      Watershed_transform_minima watershed_transform_minima(*this->m_get_adjacent_vertices, *this->m_get_height);
      Watershed_transform_maxima watershed_transform_maxima(*this->m_get_adjacent_vertices, *(Height_function_reversed*)this->m_get_height);

      if(MaximumTag)
	{
	  if(this->m_sublevelset_threshold != 0)
	    watershed_transform_maxima(this->m_vertices.begin(), this->m_vertices.end(), this->m_partition, this->m_coalescence_forest,
				       std::back_inserter(this->m_persistence_diagram), this->m_sublevelset_threshold);
	  else
	    watershed_transform_maxima(this->m_vertices.begin(), this->m_vertices.end(), this->m_partition, this->m_coalescence_forest,
				       std::back_inserter(this->m_persistence_diagram));
	}
      else
	{
	  if(this->m_sublevelset_threshold != 0)
	    watershed_transform_minima(this->m_vertices.begin(), this->m_vertices.end(), this->m_partition, this->m_coalescence_forest,
				       std::back_inserter(this->m_persistence_diagram), this->m_sublevelset_threshold);
	  else
	    watershed_transform_minima(this->m_vertices.begin(), this->m_vertices.end(), this->m_partition, this->m_coalescence_forest,
				       std::back_inserter(this->m_persistence_diagram));
	}
    }

    template <class ModuleTraits, bool MaximumTag>
    bool
    T_Morse_theory_based_watershed_transform_module<ModuleTraits, MaximumTag>::
    is_runnable(void)const
    {
      return !this->m_vertices.empty() && this->m_get_adjacent_vertices != NULL && this->m_get_height != NULL;
    }

    template <class ModuleTraits, bool MaximumTag>
    void
    T_Morse_theory_based_watershed_transform_module<ModuleTraits, MaximumTag>::
    statistics(std::ostream& out)
    {
      out << "Number of clusters: " << this->m_partition.get_number_of_clusters() << std::endl;
      out << "Size of clusters:";
      for(typename Vertex_set_partition::Anchors_iterator it = this->m_partition.anchors_begin(); it != this->m_partition.anchors_end(); it++)
	out << " " << this->m_partition.get_size_of_cluster(*it);
      out << std::endl;

      if(!this->m_no_popup)
	{
	  this->show_coalescence_forest("tmp_", true);
	  this->show_persistence_diagram("tmp_", true);
	}
    }

    template <class ModuleTraits, bool MaximumTag>
    T_Morse_theory_based_watershed_transform_module<ModuleTraits, MaximumTag>*
    T_Morse_theory_based_watershed_transform_module<ModuleTraits, MaximumTag>::
    clone(void)const
    {
      return new Self(*this);
    }

    template <class ModuleTraits, bool MaximumTag>
    std::string
    T_Morse_theory_based_watershed_transform_module<ModuleTraits, MaximumTag>::
    get_name(void)const
    {
      return "SBL::Modules::T_Morse_theory_based_watershed_transform_module";
    }

    template <class ModuleTraits, bool MaximumTag>
    const boost::program_options::options_description*
    T_Morse_theory_based_watershed_transform_module<ModuleTraits, MaximumTag>::
    get_options(void)const
    {
      return Base::get_options();
    }

    template <class ModuleTraits, bool MaximumTag>
    boost::program_options::options_description*&
    T_Morse_theory_based_watershed_transform_module<ModuleTraits, MaximumTag>::
    get_options(void)
    {
      return Base::get_options();
    }

    template <class ModuleTraits, bool MaximumTag>
    bool 
    T_Morse_theory_based_watershed_transform_module<ModuleTraits, MaximumTag>::
    check_options(std::string& message)const
    {
      return Base::check_options(message);
    }

    template <class ModuleTraits, bool MaximumTag>
    std::string
    T_Morse_theory_based_watershed_transform_module<ModuleTraits, MaximumTag>::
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
	  prefix += "_sublevelset_threshold_" + threshold + "_";
	}
      return prefix;
    }

    template <class ModuleTraits, bool MaximumTag>
    void
    T_Morse_theory_based_watershed_transform_module<ModuleTraits, MaximumTag>::
    report(const std::string& prefix)
    {
      this->show_persistence_diagram(prefix, false);
      this->show_coalescence_forest(prefix, false);

      if(this->m_report_full_basins)
	{
	  for(typename Vertex_set_partition::Anchors_iterator it = this->m_partition.anchors_begin(); it != this->m_partition.anchors_end(); it++)
	    {
	      std::ostringstream filename;
	      filename << prefix << "_basin_" << *it << ".txt";
	      std::ofstream out(filename.str().c_str());
	      
	      for(typename Vertex_set_partition::Cluster_iterator jt = this->m_partition.cluster_begin(*it); jt != this->m_partition.cluster_end(*it); jt++)
		out << *jt << std::endl;
	      out.close();
	    }
	}
      else
	{
	  std::string filename = prefix + "_basins.xml";
	  std::ofstream out(filename.c_str());
	  boost::archive::xml_oarchive* xml = new boost::archive::xml_oarchive(out);
	  unsigned n = this->m_partition.get_number_of_clusters();
	  *xml << boost::serialization::make_nvp("number_of_clusters", n);
	  for(typename Vertex_set_partition::Anchors_iterator it = this->m_partition.anchors_begin(); it != this->m_partition.anchors_end(); it++)
	    {
	      std::list<Graph_vertex> cluster(this->m_partition.cluster_begin(*it), this->m_partition.cluster_end(*it));
	      *xml << boost::serialization::make_nvp("cluster", cluster);
	    }      
	  delete xml;
	  out.close();
	}


      std::multimap<typename Height_function::FT, Graph_vertex> sorted_vertices;
      for(unsigned i = 0; i < this->m_persistence_diagram.size(); i++)
	sorted_vertices.insert(std::make_pair((*this->m_get_height)(this->m_persistence_diagram[i].second) - 
					      (*this->m_get_height)(this->m_persistence_diagram[i].first),
					      this->m_persistence_diagram[i].first));
      std::string filename = prefix + "_persistences.txt";
      std::ofstream out(filename.c_str());
      for(typename std::multimap<typename Height_function::FT, Graph_vertex>::const_iterator 
	    it = sorted_vertices.begin(); it != sorted_vertices.end(); it++)
	out << (*it).second << " " << (*it).first << std::endl;
      out.close();
      
    }

    template <class ModuleTraits, bool MaximumTag>
    void T_Morse_theory_based_watershed_transform_module<ModuleTraits, MaximumTag>::
    show_persistence_diagram(const std::string& prefix, bool show)
    {
      std::vector<std::pair<typename Height_function::FT, typename Height_function::FT> > intervals;
      for(unsigned i = 0; i < m_persistence_diagram.size(); i++)
	intervals.push_back(std::make_pair((*this->m_get_height)(this->m_persistence_diagram[i].first), 
					   (*this->m_get_height)(this->m_persistence_diagram[i].second)));
	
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
    void T_Morse_theory_based_watershed_transform_module<ModuleTraits, MaximumTag>::
    show_coalescence_forest(const std::string& prefix, bool show)
    {
      std::ofstream out((prefix + "_coalescence_forest.eps").c_str());
      
      if(MaximumTag)
	{
	  Embedder_reversed embedder(this->m_coalescence_forest, (Height_function_reversed*)this->m_get_height);
	  Drawer_reversed   drawer(embedder, out);
	  for(typename boost::graph_traits<Coalescence_forest>::edge_iterator
		it = boost::edges(this->m_coalescence_forest).first; it != boost::edges(this->m_coalescence_forest).second; it++)
	    drawer(boost::source(*it, this->m_coalescence_forest), boost::target(*it, this->m_coalescence_forest), this->m_coalescence_forest);
	}
      else
	{
	  Embedder embedder(this->m_coalescence_forest, this->m_get_height);
	  Drawer   drawer(embedder, out);
	  for(typename boost::graph_traits<Coalescence_forest>::edge_iterator
		it = boost::edges(this->m_coalescence_forest).first; it != boost::edges(this->m_coalescence_forest).second; it++)
	    drawer(boost::source(*it, this->m_coalescence_forest), boost::target(*it, this->m_coalescence_forest), this->m_coalescence_forest);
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
