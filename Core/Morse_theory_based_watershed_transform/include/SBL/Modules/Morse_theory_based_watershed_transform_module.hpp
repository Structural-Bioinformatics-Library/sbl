#ifndef _SBL_MODULES_MORSE_THEORY_BASED_WATERSHED_TRANSFORM_MODULE_HPP_
#define _SBL_MODULES_MORSE_THEORY_BASED_WATERSHED_TRANSFORM_MODULE_HPP_

/**
   \file Morse_theory_based_watershed_transform_module.hpp

   \brief Generic manager for reading arguments of the program and running the calculations.

   \author Tom Dreyfus
 */

#ifndef _SBL_MODULES_MODULE_BASE_HPP_
#include <SBL/Modules/Module_base.hpp>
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
    template <class ModuleInput, class Traits> class T_Morse_theory_based_watershed_transform_module;


    /**
       \addPackageComponent{Morse_theory_based_watershed_transform, T_Morse_theory_based_watershed_transform_module,    
       Generic manager for reading arguments of the program and run the calculations,

       \tparam Traits Model of a traits class
       defining the types used in the manager (see
       T_Conformational_clustering_traits).   
       }
    */
    template <class ModuleInput, class Traits>
    class T_Morse_theory_based_watershed_transform_module : public SBL::Modules::Module_base
    {

      //Types

    public:

      typedef T_Morse_theory_based_watershed_transform_module<ModuleInput, Traits>  Self;

      typedef SBL::Modules::Module_base                                Base;

      typedef typename Traits::Watershed_transform                     Watershed_transform;

      typedef typename Watershed_transform::Graph                      Graph;

      struct Module_input;

    private:

      typedef boost::graph_traits<Graph>                               Graph_traits;

      typedef typename Graph_traits::vertex_descriptor                 Vertex;

      //! \name Attributes
      //! @{

    private:

      //! Threshold of persistence used for smoothing the clustering.
      double                                          m_persistence_threshold;

      //! Tag to know if the pseudo-gradient in the nearest neighbors graph has to be normalized or not.
      bool                                            m_normalized_gradient;

      //! Tag to know if the program has to be interactive, i.e the user can interactively set the persistence threshold.
      bool                                            m_interactive;
  
      //! The watershed transform engine for clustering.
      Watershed_transform                             m_watershed_transform;
  
      //! @}
      //! \name Constructors / Destructors
      //! @{
    
    public:

      inline T_Morse_theory_based_watershed_transform_module(void);

      //! @}
      //! \name Requirements
      //! @{
    
    public:

      //! Check that the input options' values are coherent.
      virtual bool check_options(std::string& message)const;

      //! run the model following the input options.
      virtual void run(typename Base::Module_input& input, bool verbose = true, std::ostream& out = std::cout);

      virtual std::string get_output_prefix(void)const;

      //! Report high-level statistics on the module.
      virtual void statistics(std::ostream& out);

      //! Report the output and statistics in output files.
      virtual void report(const std::string& prefix);

      //! @}
      //! \name Output
      //! @{

    private:

      //! Print the persistence diagram into a txt file, and run gnuplot for drawing it.
      inline void show_persistence_diagram(const std::string& prefix);

      //! @}

    };//end class T_Morse_theory_based_watershed_transform_module

    //Implementation

    template <class ModuleInput, class Traits>
    class T_Morse_theory_based_watershed_transform_module<ModuleInput, Traits>::
      Module_input : public SBL::Modules::Module_base::Module_input
    {
    public:
      Graph* graph;
      Module_input(void) 
	: graph(NULL)
      {
      }
    };//end class Module_input;


    template <class ModuleInput, class Traits>
    T_Morse_theory_based_watershed_transform_module<ModuleInput, Traits>::
    T_Morse_theory_based_watershed_transform_module(void)
      : Base("Watershed Transform"),
	m_persistence_threshold(0),
	m_watershed_transform()
    {
      Base::get_options()->add_options()
	("persistence-threshold,p", boost::program_options::value<double>(&this->m_persistence_threshold)->default_value(0),"Persistence threshold (default 0, i.e no persistence).")
	("normalized-gradient,N", boost::program_options::value<bool>(&this->m_normalized_gradient)->default_value(false)->implicit_value(true),"Normalized gradient for elevating function vector field.")
	("interactive,i", boost::program_options::value<bool>(&this->m_interactive)->default_value(false)->implicit_value(true),"Interactive tunning of the persistence threshold.");
    }

    template <class ModuleInput, class Traits>
    bool T_Morse_theory_based_watershed_transform_module<ModuleInput, Traits>::
    check_options(std::string& message)const
    {

      if(this->m_persistence_threshold < 0)
	{
	  message = "Error: persistence cannot be a negative value";
	  return false;
	}

      return true;
    }

    template <class ModuleInput, class Traits>
    std::string T_Morse_theory_based_watershed_transform_module<ModuleInput, Traits>::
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

    template <class ModuleInput, class Traits>
    void T_Morse_theory_based_watershed_transform_module<ModuleInput, Traits>::
    run(typename Base::Module_input& input, bool verbose, std::ostream& out)
    {
      ModuleInput& input_spe = (ModuleInput&)input;

      // input_spe.elevating_function->set_is_normalized(this->m_normalized_gradient);
      // this->m_watershed_transform.build(*input_spe.graph, *input_spe.elevating_function);
      this->m_watershed_transform.build(input_spe.get_graph());

      this->show_persistence_diagram("tmp");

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
		    this->m_watershed_transform.update_persistence_threshold(this->m_persistence_threshold);
		    out << "Number of clusters: " << this->m_watershed_transform.get_number_of_maxima() << std::endl;
		    this->show_persistence_diagram("tmp");
		  }
	      }
	    catch(std::exception e)
	      {
		std::cerr << "Warning: bad input (only numeric types are supported)" << std::endl;
	      }
	  }
	while(threshold >= 0);
      else
	this->m_watershed_transform.update_persistence_threshold(this->m_persistence_threshold);

    }

    template <class ModuleInput, class Traits>
    void T_Morse_theory_based_watershed_transform_module<ModuleInput, Traits>::
    show_persistence_diagram(const std::string& prefix)
    {
      std::vector<std::pair<double, double> > intervals;
      this->m_watershed_transform.get_finite_persistence_intervals(std::back_inserter(intervals));

      if(intervals.size() < 2)
	return;

      std::string out_filename = prefix + "_persistence_diagram.txt";
      std::ofstream out(out_filename.c_str());
      for(unsigned i = 0; i < intervals.size(); i++)
	out << intervals[i].first << " " << intervals[i].second << std::endl;
      out.close();

      std::string out_filename_plot = prefix + "_persistence_diagram.plot";
      std::ofstream out_plot(out_filename_plot.c_str());
      out_plot << "plot \"" << out_filename << "\"" << std::endl;
      out_plot << "replot x with lines" << std::endl;
      out_plot << "set terminal pdf" << std::endl;
      out_plot << "set output \"" << prefix << "_persistence_diagram.pdf\"" << std::endl;
      out_plot << "replot" << std::endl;
      out_plot.close();
      std::string cmd = "gnuplot -persist '" + out_filename_plot + "'" ;
      std::system(cmd.c_str());
    }


    template <class ModuleInput, class Traits>
    void T_Morse_theory_based_watershed_transform_module<ModuleInput, Traits>::
    statistics(std::ostream& out)
    {
      out << "Number of maxima: " << this->m_watershed_transform.get_number_of_maxima() << std::endl;
    }

    template <class ModuleInput, class Traits>
    void T_Morse_theory_based_watershed_transform_module<ModuleInput, Traits>::
    report(const std::string& prefix)
    {
      this->show_persistence_diagram(prefix);

      std::vector<Vertex> maxima;
      this->m_watershed_transform.get_maxima(std::back_inserter(maxima));

      std::string filename = prefix + "_clusters.xml";
      std::ofstream out(filename.c_str());
      boost::archive::xml_oarchive* xml = new boost::archive::xml_oarchive(out);
      unsigned n = this->m_watershed_transform.get_number_of_maxima();
      *xml << boost::serialization::make_nvp("persistence_threshold", this->m_persistence_threshold);
      *xml << boost::serialization::make_nvp("number_of_clusters", n);
      for(unsigned i = 0; i < maxima.size(); i++)
	{
	  std::list<Vertex> cluster;
	  cluster.push_back(maxima[i]);
	  std::vector<Vertex> cluster_vector;
	  this->m_watershed_transform.get_basin_of(maxima[i], std::back_inserter(cluster_vector));
	  for(unsigned j = 0; j < cluster_vector.size(); j++)
	    if(cluster_vector[j] != maxima[i])
	      cluster.push_back(cluster_vector[j]);
	  *xml << boost::serialization::make_nvp("cluster", cluster);
	}

      delete xml;
      out.close();

    }

  }//end Modules

}//end SBL
  

#endif
