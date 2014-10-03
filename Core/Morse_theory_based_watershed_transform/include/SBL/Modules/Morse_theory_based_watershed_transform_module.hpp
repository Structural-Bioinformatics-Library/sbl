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

#ifndef _SBL_IO_DISCONNECTIVITY_FOREST_EMBEDDER_HPP_
#include <SBL/IO/Disconnectivity_forest_embedder.hpp>
#endif

#ifndef _SBL_IO_DISCONNECTIVITY_FOREST_DRAWER_EPS_HPP_
#include <SBL/IO/Disconnectivity_forest_drawer_eps.hpp>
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

       \tparam ModuleInput should define get_graph
       }
    */
    template <class ModuleTraits, bool MaximumTag = false>
    class T_Morse_theory_based_watershed_transform_module : public SBL::Modules::Module_base
    {

      //Types

    public:

      typedef T_Morse_theory_based_watershed_transform_module<ModuleTraits, MaximumTag>  Self;

      typedef SBL::Modules::Module_base                                Base;

      typedef typename ModuleTraits::Elevated_graph_traits             Elevated_graph_traits;

      typedef typename Elevated_graph_traits::Graph                    Graph;

      typedef SBL::GT::T_Morse_theory_based_watershed_transform_for_minima
      <Elevated_graph_traits>                                          Watershed_transform_minima;

      typedef SBL::GT::T_Morse_theory_based_watershed_transform_for_maxima
      <Elevated_graph_traits>                                          Watershed_transform_maxima;

    private:

      typedef boost::graph_traits<Graph>                               Graph_traits;

      typedef typename Graph_traits::vertex_descriptor                 Vertex;

      typedef typename Watershed_transform_minima::Disconnectivity_forest_traits Disconnectivity_forest_traits;

      typedef SBL::IO::T_Disconnectivity_forest_embedder<Disconnectivity_forest_traits> Embedder;

      typedef SBL::IO::T_Disconnectivity_forest_drawer_eps<Disconnectivity_forest_traits, Embedder> Drawer;

      //! \name Attributes
      //! @{

    private:

      //! Input

      Graph* m_graph;

      //! Threshold of persistence used for smoothing the clustering.
      double                                          m_persistence_threshold;
      //! The watershed transform engine for persistence.
      Watershed_transform_minima                      m_watershed_transform_minima;
  
      //! The watershed transform engine for clustering.
      Watershed_transform_maxima                      m_watershed_transform_maxima;

      //! Tag to know if the program has to be interactive, i.e the user can interactively set the persistence threshold.
      bool                                            m_interactive;

      //! Tag to know if the pseudo-gradient in the nearest neighbors graph has to be normalized or not.
      bool                                            m_normalized_gradient;

      bool                                            m_no_popup;

      double                                          m_drawer_threshold;

      bool                                            m_report_full_basins;

  
      //! @}
      //! \name Constructors / Destructors
      //! @{
    
    public:

      inline T_Morse_theory_based_watershed_transform_module(void);

      inline Graph*& get_graph(void);

      inline Watershed_transform_minima& get_watershed_transform_for_minima(void);

      inline Watershed_transform_maxima& get_watershed_transform_for_maxima(void);

      //! @}
      //! \name Requirements
      //! @{
    
    public:

      //! Check that the input options' values are coherent.
      inline bool check_options(std::string& message)const;

      inline bool is_runnable(void)const;

      //! run the model following the input options.
      inline void run(bool verbose = true, std::ostream& out = std::cout);

      inline bool reset(void);

      inline std::string get_output_prefix(void)const;

      //! Report high-level statistics on the module.
      inline void statistics(std::ostream& out);

      //! Report the output and statistics in output files.
      inline void report(const std::string& prefix);

      //! @}
      //! \name Output
      //! @{

    private:

      //! Print the persistence diagram into a txt file, and run gnuplot for drawing it.
      inline void show_persistence_diagram(const std::string& prefix, bool show);

      inline void show_disconnectivity_forest(const std::string& prefix, bool show);

      //! @}

    };//end class T_Morse_theory_based_watershed_transform_module

    //Implementation

    template <class ModuleTraits, bool MaximumTag>
    T_Morse_theory_based_watershed_transform_module<ModuleTraits, MaximumTag>::
    T_Morse_theory_based_watershed_transform_module(void)
      : Base(MaximumTag ? "Watershed Transform Maxima" : "Watershed Transform Minima"),
	m_graph(NULL),
	m_persistence_threshold(0),
	m_watershed_transform_minima(),
	m_watershed_transform_maxima(),
	m_interactive(false),
	m_no_popup(false),
	m_normalized_gradient(false),
	m_drawer_threshold(-1),
	m_report_full_basins(false)
    {
      Base::get_options()->add_options()
	("persistence-threshold", boost::program_options::value<double>(&this->m_persistence_threshold)->default_value(0),"Persistence threshold (default 0, i.e no persistence).")
	("normalized-gradient", boost::program_options::value<bool>(&this->m_normalized_gradient)->default_value(false)->implicit_value(true),"Gradient vector field of the height function estimated by the normalized gradient.")
	("interactive", boost::program_options::value<bool>(&this->m_interactive)->default_value(false)->implicit_value(true),"Interactive tunning of the persistence threshold.")
	("no-popup", boost::program_options::value<bool>(&this->m_no_popup)->default_value(false)->implicit_value(true),"Prevent the graphical display of the persistence diagram and the disconnectivity forest.")
	("delta-height", boost::program_options::value<double>(&this->m_drawer_threshold)->default_value(-1),"Club the saddles located in the height slice when drawing the disconnectivity forest.")
	("split-basins", boost::program_options::value<bool>(&this->m_report_full_basins)->default_value(false)->implicit_value(true),"Report each persistent basin into a separate plain text file (default is: a single serialized xml file).");
    }

    template <class ModuleTraits, bool MaximumTag>
    typename T_Morse_theory_based_watershed_transform_module<ModuleTraits, MaximumTag>::Graph*& 
    T_Morse_theory_based_watershed_transform_module<ModuleTraits, MaximumTag>::
    get_graph(void)
    {
      return this->m_graph;
    }

    template <class ModuleTraits, bool MaximumTag>
    typename T_Morse_theory_based_watershed_transform_module<ModuleTraits, MaximumTag>::Watershed_transform_minima& 
    T_Morse_theory_based_watershed_transform_module<ModuleTraits, MaximumTag>::
    get_watershed_transform_for_minima(void)
    {
      return this->m_watershed_transform_minima;
    }

    template <class ModuleTraits, bool MaximumTag>
    typename T_Morse_theory_based_watershed_transform_module<ModuleTraits, MaximumTag>::Watershed_transform_maxima& 
    T_Morse_theory_based_watershed_transform_module<ModuleTraits, MaximumTag>::
    get_watershed_transform_for_maxima(void)
    {
      return this->m_watershed_transform_maxima;
    }

    template <class ModuleTraits, bool MaximumTag>
    bool T_Morse_theory_based_watershed_transform_module<ModuleTraits, MaximumTag>::
    check_options(std::string& message)const
    {

      if(this->m_persistence_threshold < 0)
	{
	  message = "Error: persistence cannot be a negative value";
	  return false;
	}

      return true;
    }

    template <class ModuleTraits, bool MaximumTag>
    std::string T_Morse_theory_based_watershed_transform_module<ModuleTraits, MaximumTag>::
    get_output_prefix(void)const
    {
      std::string prefix = "";
      
      if(this->m_persistence_threshold > 0)
	{
	  std::ostringstream threshold_oss;
	  threshold_oss << this->m_persistence_threshold;
	  std::string threshold = threshold_oss.str();
	  int i = threshold.find_first_of('.');
	  if(i != std::string::npos)
	    threshold = threshold.replace(i, 1, "_dot_");
	  prefix += "_p_" + threshold + "_";
	}
      if(this->m_normalized_gradient)
	prefix += "_N_";
      
      return prefix;
    }

    template <class ModuleTraits, bool MaximumTag>
    bool T_Morse_theory_based_watershed_transform_module<ModuleTraits, MaximumTag>::
    is_runnable(void)const
    {
      return this->m_graph != NULL;
    }

    template <class ModuleTraits, bool MaximumTag>
    void T_Morse_theory_based_watershed_transform_module<ModuleTraits, MaximumTag>::
    run(bool verbose, std::ostream& out)
    {

      // input_spe.elevating_function->set_is_normalized(this->m_normalized_gradient);
      // this->m_watershed_transform.build(*input_spe.graph, *input_spe.elevating_function);
      if(MaximumTag)
	{
	  this->m_watershed_transform_maxima.build(input_spe.get_graph());
	}
      else
	{
	  this->m_watershed_transform_minima.build(input_spe.get_graph());
	}

      double threshold;
      if(this->m_interactive)
	do
	  {
	    out << "Please, give a persistence threshold (< 0 for exiting): ";
	    try
	      {
		std::string input_str;
		std::cin >> input_str;
		std::istringstream iss(input_str);	    
		iss >> threshold;
		if(threshold >= 0)
		  {
		    this->m_persistence_threshold = threshold;
		    if(MaximumTag)
		      {
			this->m_watershed_transform_maxima.update_persistence_threshold(this->m_persistence_threshold);
			out << "Number of maxima: " << this->m_watershed_transform_maxima.get_number_of_maxima() << std::endl;
			this->m_watershed_transform_maxima.update_persistence_threshold(this->m_persistence_threshold);
		      }
		    else
		      {
			this->m_watershed_transform_minima.update_persistence_threshold(this->m_persistence_threshold);
			out << "Number of minima: " << this->m_watershed_transform_minima.get_number_of_minima() << std::endl;
			this->m_watershed_transform_minima.update_persistence_threshold(this->m_persistence_threshold);
		      }
		    if(!this->m_no_popup)
		      {
			this->show_persistence_diagram("tmp", true);
			this->show_disconnectivity_forest("tmp", true);
		      }
		  }
	      }
	    catch(std::exception e)
	      {
		std::cerr << "Warning: bad input (only numeric types are supported)" << std::endl;
	      }
	  }
	while(threshold >= 0);
      else
	if(MaximumTag)
	  this->m_watershed_transform_maxima.update_persistence_threshold(this->m_persistence_threshold);
	else
	  this->m_watershed_transform_minima.update_persistence_threshold(this->m_persistence_threshold);

    }

    template <class ModuleInput, class ModuleTraits, bool MaximumTag>
    void T_Morse_theory_based_watershed_transform_module<ModuleInput, ModuleTraits, MaximumTag>::
    show_disconnectivity_forest(const std::string& prefix, bool show)
    {
      typename Disconnectivity_forest_traits::Graph* forest;
      if(MaximumTag)
	forest = &this->m_watershed_transform_maxima.get_disconnectivity_forest();
      else
	forest = &this->m_watershed_transform_minima.get_disconnectivity_forest();

      std::string out_filename = prefix + "_disconnectivity_forest";
      std::ofstream out((out_filename + ".eps").c_str());
      Embedder embedder(*forest, this->m_drawer_threshold);
      Drawer drawer(embedder, out);
      
      for(typename Disconnectivity_forest_traits::Internal_vertices_iterator
	    it = Disconnectivity_forest_traits::internal_vertices(*forest).first; 
	  it != Disconnectivity_forest_traits::internal_vertices(*forest).second; it++)
	{
	  std::vector<typename Disconnectivity_forest_traits::Vertex> vertices;
	  Disconnectivity_forest_traits::incident_vertices(*it, *forest, std::back_inserter(vertices));
	  for(unsigned i = 0; i < vertices.size(); i++)
	    drawer(*it, vertices[i], *forest);
	}
      
      out.close();

      if(show)
	{
	  std::string cmd = "ps2pdf " + out_filename + ".eps; xpdf " + out_filename +  ".pdf&" ;
	  std::system(cmd.c_str());
	}
    }

    template <class ModuleInput, class ModuleTraits, bool MaximumTag>
    void T_Morse_theory_based_watershed_transform_module<ModuleInput, ModuleTraits, MaximumTag>::
    show_persistence_diagram(const std::string& prefix, bool show)
    {
      std::vector<std::pair<double, double> > intervals;
      if(MaximumTag)
	this->m_watershed_transform_maxima.get_finite_persistence_intervals(std::back_inserter(intervals));
      else
	this->m_watershed_transform_minima.get_finite_persistence_intervals(std::back_inserter(intervals));

      if(intervals.size() < 2)
	return;
     
      std::string out_filename = prefix + "_persistence_diagram.txt";
      std::ofstream out(out_filename.c_str());
      for(unsigned i = 0; i < intervals.size(); i++)
	out << intervals[i].first << " " << intervals[i].second << std::endl;
      out.close();

      std::string out_filename_plot = prefix + "_persistence_diagram.plot";
      std::ofstream out_plot(out_filename_plot.c_str());
      if(show)
	{
	  out_plot << "set nokey" << std::endl;
	  out_plot << "set terminal pdf" << std::endl;
	  out_plot << "set output \"" << prefix << "_persistence_diagram.pdf\"" << std::endl;
	  out_plot << "plot \"" << out_filename << "\" notitle" << std::endl;
	  out_plot << "minr = GPVAL_DATA_X_MIN" << std::endl;
	  out_plot << "if(GPVAL_DATA_X_MIN > GPVAL_DATA_Y_MIN) minr = GPVAL_DATA_Y_MIN" << std::endl;
	  out_plot << "maxr = GPVAL_DATA_X_MAX" << std::endl;
	  out_plot << "if(GPVAL_DATA_X_MAX < GPVAL_DATA_Y_MAX) maxr = GPVAL_DATA_Y_MAX" << std::endl;
	  out_plot << "set xrange [minr - 10 : maxr + 10]" << std::endl;
	  out_plot << "set yrange [minr - 10 : maxr + 10]" << std::endl;
	  out_plot << "replot x with lines notitle" << std::endl;
	  if(this->m_persistence_threshold > 0)
	    {
	      out_plot << "replot x + " << this->m_persistence_threshold << " with lines notitle" << std::endl;
	      out_plot << "replot x - " << this->m_persistence_threshold << " with lines notitle" << std::endl;
	    }

	  out_plot.close();
	  std::string cmd = "gnuplot -persist '" + out_filename_plot + "'" ;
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
	  out_plot << "set xrange [minr - 10 : maxr + 10]" << std::endl;
	  out_plot << "set yrange [minr - 10 : maxr + 10]" << std::endl;	  
	  out_plot << "set output \"" << prefix << "_persistence_diagram.pdf\"" << std::endl;
	  out_plot << "replot x with lines notitle" << std::endl;
	  if(this->m_persistence_threshold > 0)
	    {
	      out_plot << "replot x + " << this->m_persistence_threshold << " with lines notitle" << std::endl;
	      out_plot << "replot x - " << this->m_persistence_threshold << " with lines notitle" << std::endl;
	    }

	  out_plot.close();
	  std::string cmd = "gnuplot '" + out_filename_plot + "'" ;
	  std::system(cmd.c_str());
	}
    }


    template <class ModuleTraits, bool MaximumTag>
    void T_Morse_theory_based_watershed_transform_module<ModuleTraits, MaximumTag>::
    statistics(std::ostream& out)
    {
      if(MaximumTag)
	out << "Number of maxima: " << this->m_watershed_transform_maxima.get_number_of_maxima() << std::endl;
      else
	out << "Number of minima: " << this->m_watershed_transform_minima.get_number_of_minima() << std::endl;
    }

    template <class ModuleTraits, bool MaximumTag>
    void T_Morse_theory_based_watershed_transform_module<ModuleTraits, MaximumTag>::
    report(const std::string& prefix)
    {
      this->show_persistence_diagram(prefix, !this->m_no_popup);
      this->show_disconnectivity_forest(prefix, !this->m_no_popup);

      std::vector<Vertex> extrema;
      if(MaximumTag)
	this->m_watershed_transform_maxima.get_maxima(std::back_inserter(extrema));
      else
	this->m_watershed_transform_minima.get_minima(std::back_inserter(extrema));

      if(this->m_report_full_basins)
	{
	  for(unsigned i = 0; i < extrema.size(); i++)
	    {
	      std::ostringstream filename;
	      filename << prefix << "_basin_" << extrema[i] << ".txt";
	      std::ofstream out(filename.str().c_str());
	      std::vector<Vertex> basin;
	      if(MaximumTag)
		this->m_watershed_transform_maxima.get_basin_of(extrema[i], std::back_inserter(basin));
	      else
		this->m_watershed_transform_minima.get_basin_of(extrema[i], std::back_inserter(basin));
	      for(unsigned j = 0; j < basin.size(); j++)
		if(MaximumTag)
		  out << this->m_watershed_transform_maxima.get_graph()[basin[j]] << std::endl;
		else
		  out << this->m_watershed_transform_minima.get_graph()[basin[j]] << std::endl;
	      out.close();
	    }
	}
      else
	{
	  std::string filename = prefix + "_basins.xml";
	  std::ofstream out(filename.c_str());
	  boost::archive::xml_oarchive* xml = new boost::archive::xml_oarchive(out);
	  unsigned n = extrema.size();
	  *xml << boost::serialization::make_nvp("persistence_threshold", this->m_persistence_threshold);
	  *xml << boost::serialization::make_nvp("number_of_basins", n);
	  for(unsigned i = 0; i < extrema.size(); i++)
	    {
	      std::list<Vertex> basin;
	      if(MaximumTag)
		this->m_watershed_transform_maxima.get_basin_of(extrema[i], std::back_inserter(basin));
	      else
		this->m_watershed_transform_minima.get_basin_of(extrema[i], std::back_inserter(basin));
	      *xml << boost::serialization::make_nvp("basin", basin);
	    }
      
	  delete xml;
	  out.close();
	}

      std::multimap<double, Vertex> persistences;
      for(unsigned i = 0; i < extrema.size(); i++)
	if(MaximumTag)
	  persistences.insert(std::make_pair(this->m_watershed_transform_maxima.get_persistence_of_maximum(extrema[i]), extrema[i]));
	else
	  persistences.insert(std::make_pair(this->m_watershed_transform_minima.get_persistence_of_minimum(extrema[i]), extrema[i]));

      std::string filename = prefix + "_persistences.txt";
      std::ofstream out(filename.c_str());
      for(typename std::multimap<double, Vertex>::const_reverse_iterator it = persistences.rbegin(); it != persistences.rend(); it++)
	out << (*it).second << " " << (*it).first << std::endl;
      out.close();
    }

  }//end Modules

}//end SBL
  

#endif
