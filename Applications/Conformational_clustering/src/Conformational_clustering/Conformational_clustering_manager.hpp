#ifndef _CONFORMATIONAL_CLUSTERING_MANAGER_HPP_
#define _CONFORMATIONAL_CLUSTERING_MANAGER_HPP_

/**
   \file Conformational_clustering_manager.hpp

   \brief Generic manager for reading arguments of the program and running the calculations.

   \author Tom Dreyfus
 */

#ifndef _SBL_MODELS_DEFAULT_APPLICATION_HPP_
#include <SBL/Models/Default_application.hpp>
#endif

#ifndef _BOOST_ARCHIVE_XML_OARCHIVE_HPP_
#define _BOOST_ARCHIVE_XML_OARCHIVE_HPP_
#include <boost/archive/xml_oarchive.hpp>
#endif

#ifndef _BOOST_SERIALIZATION_LIST_HPP_
#define _BOOST_SERIALIZATION_LIST_HPP_
#include <boost/serialization/list.hpp>
#endif

#ifndef _BOOST_PROGRAM_OPTIONS_HPP_
#define _BOOST_PROGRAM_OPTIONS_HPP_
#include <boost/program_options.hpp>
#endif

#ifndef _BOOST_PROGRESS_HPP_
#define _BOOST_PROGRESS_HPP_
#include <boost/progress.hpp>
#endif


//List of classes
template <class ConformationalClusteringTraits> class T_Conformational_clustering_manager;


/**
   \addPackageComponent{Conformational_clustering, T_Conformational_clustering_manager
   ,    
   Generic manager for reading arguments of the program and run the calculations,

   \tparam ConformationalClusteringTraits Model of a traits class
   defining the types used in the manager (see
   T_Conformational_clustering_traits).   
 }
*/
template <class ConformationalClusteringTraits>
class T_Conformational_clustering_manager
{

  //Types

public:

  typedef T_Conformational_clustering_manager<ConformationalClusteringTraits>  Self;

  //! \name Attributes
  //! @{

private:

  //! Base application providing the base options.
  SBL::Models::Default_application                                        m_dapp;

  //! Helper specific to a specific version of the application.
  std::string                                                             m_specific_help;

  //! Threshold of persistence used for smoothing the clustering.
  double                                                                  m_persistence_threshold;

  //! Tag to know if the pseudo-gradient in the nearest neighbors graph has to be normalized or not.
  bool                                                                    m_normalized_gradient;

  //! Number of nearest neighbors to search for building the neaerst neighbors graph.
  unsigned                                                                m_number_of_neighbors;

  //! Tag to know if the program has to be interactive, i.e the user can interactively set the persistence threshold.
  bool                                                                    m_interactive;

  //! Load from a file the data to be used as samples.
  typename ConformationalClusteringTraits::File_loader                    m_file_loader;

  //! Set of samples.
  std::vector<typename ConformationalClusteringTraits::Sample*>           m_samples;

  //! Nearest neighbors graph.
  typename ConformationalClusteringTraits::Nearest_neighbors_graph        m_graph;

  //! Nearest neighbors graph builder.
  typename ConformationalClusteringTraits::NNG_builder                    m_builder;
  
  //! Elevating function for the nearest neighbors graph.
  typename ConformationalClusteringTraits::Elevated_graph_function        m_elevating_function;
  
  //! The watershed transform engine for clustering.
  typename ConformationalClusteringTraits::Watershed_transform_for_maxima m_watershed_transform_max;
  
  //! @}
  //! \name Constructors / Destructors
  //! @{
    
public:

  //! Construct the manager by initializing the name of the application, and the specific helper to use.
  inline T_Conformational_clustering_manager(const std::string& application_name,
					     const std::string& specific_help);

  //! Destruct all the samples created during the load.
  inline ~T_Conformational_clustering_manager(void);

  //! @}
  //! \name Parser
  //! @{
    
public:

  //! Read the command line and store the options
  inline void parse_command_line(int argc, char*argv[]);

  //! @}
  //! \name Processes
  //! @{

public:

  //! Step 1: Load the data from the input file, and create the samples from the input data.
  inline void load_samples(void);

  //! Step 2: Build the nearest neighbors graph of the input samples.
  inline void build_nn_graph(void);

  //! Step 3: Run the cluster algorithm using the watershed transform.
  inline void run_watershed_transform(void);

  //! Run all the algorithms from Step 1 to Step 3.
  inline void run_application(void);

  //! @}
  //! \name Output
  //! @{

public:

  //! Set the implicit output prefix, if any, and if the interactive mode is over.
  inline void set_prefix(bool with_persistence_threshold);

  //! Print the persistence diagram into a txt file, and run gnuplot for drawing it.
  inline void print_persistence_diagram(void);

  //! Print the clusters into a serialized XML file.
  inline void print_clusters(void);

  //! @}

};

//Implementation

template <class ConformationalClusteringTraits>
T_Conformational_clustering_manager<ConformationalClusteringTraits>::
T_Conformational_clustering_manager(const std::string& application_name, const std::string& specific_help)
  : m_dapp(application_name),
    m_specific_help(specific_help),
    m_persistence_threshold(0),
    m_graph(),
    m_builder(),
    m_watershed_transform_max()
{
}

template <class ConformationalClusteringTraits>
T_Conformational_clustering_manager<ConformationalClusteringTraits>::
~T_Conformational_clustering_manager(void)
{
  while(!this->m_samples.empty())
    {
      if(this->m_samples.back() != NULL)
	delete this->m_samples.back();
      this->m_samples.pop_back();
    }
}

template <class ConformationalClusteringTraits>
void T_Conformational_clustering_manager<ConformationalClusteringTraits>::
parse_command_line(int argc, char*argv[])
{
	
  try{
    boost::program_options::options_description& description = this->m_dapp.get_options_description();

    boost::program_options::options_description watershed_transform_desc("Watershed Transform Parameters");
    watershed_transform_desc.add_options()
      ("persistence-threshold,p", boost::program_options::value<double>(&m_persistence_threshold)->default_value(0),"Persistence threshold (default 0, i.e no persistence).")
      ("normalized-gradient,N", boost::program_options::value<bool>(&m_normalized_gradient)->default_value(false)->implicit_value(true),"Normalized gradient for elevating function vector field.")
      ("number-neighbors,n", boost::program_options::value<unsigned>(&m_number_of_neighbors)->default_value(1),"Number of neighbors in the Nearest Neighbor Graph")
      ("interactive,i", boost::program_options::value<bool>(&m_interactive)->default_value(false)->implicit_value(true),"Interactive tunning of the persistence threshold.");

    description.
      add(this->m_file_loader.get_options_description()).
      add(watershed_transform_desc);

    boost::program_options::variables_map vm;        
    
    boost::program_options::command_line_parser parser(argc,argv);
    parser.allow_unregistered().options(description);
    boost::program_options::parsed_options parsed=parser.run();
    boost::program_options::store(parsed, vm);
    boost::program_options::notify(vm); // recognized options
    std::vector<std::string> unknown_options=boost::program_options::collect_unrecognized(parsed.options, boost::program_options::include_positional);
    if (! unknown_options.empty() ){
      std::cerr << "Fatal error: unrecognized option(s): ";
      std::copy(unknown_options.begin(),unknown_options.end(),std::ostream_iterator<std::string>(std::cerr," "));
      std::cerr << "\n";
      exit(EXIT_FAILURE);
    }    
    
    if (this->m_dapp.is_help())
      {

	std::cout << "This application implements a mode seeking based clustering algorithm." << std::endl;
	std::cout << this->m_specific_help << std::endl << std::endl
		  << "Copyright INRIA / Algorithms - Biology - Structure, 2009." << std::endl;
		  // << "Version "<< VERSION << std::endl << std::endl;
	std::cout << description << std::endl;
	exit(EXIT_SUCCESS);
      }
    std::string message;
    if(!this->m_dapp.is_valid_options(message)) 
      {
	std::cerr << message << std::endl;
	exit(EXIT_FAILURE);
      }
    if(!this->m_file_loader.is_valid_options(message)) 
      {
	std::cerr << message << std::endl;
	exit(EXIT_FAILURE);
      }
      
    this->set_prefix(true);

    //Open log files here!
    this->m_dapp.open_log();


    // this->m_dapp.log() << "Version "<< VERSION << std::endl;
    
    if(this->m_dapp.verbose())
      {
	this->m_dapp.log() << "Running: ";
	for(unsigned i = 0; i < argc; i++)
	  this->m_dapp.log() << " " << argv[i];
	this->m_dapp.log() << std::endl << std::endl;    
      }

  }
  catch(std::exception& e) 
    {
      std::cerr << "Program options error: " << e.what() << std::endl;
      std::exit(1);
    }

}

template <class ConformationalClusteringTraits>
void T_Conformational_clustering_manager<ConformationalClusteringTraits>::
load_samples(void)
{
  if(this->m_dapp.verbose())
    this->m_dapp.log() << "Step 1: Loading the samples..."<< std::endl;

  this->m_dapp.start_timer();

  bool ok = this->m_file_loader.build();
  if(!ok)
    {
      std::cerr << "Error: Problem while parsing the input file(s)." <<std::endl;
      exit (EXIT_FAILURE);
    }

  for(unsigned i = 0; i < this->m_file_loader.get_data().size(); i++)
    this->m_samples.push_back(new typename ConformationalClusteringTraits::Sample(this->m_file_loader.get_data()[i]));

  if(this->m_dapp.verbose())
    this->m_file_loader.statistics(this->m_dapp.log());

  this->m_dapp.stop_timer();
  this->m_dapp.reset_timer();
}

template <class ConformationalClusteringTraits>
void T_Conformational_clustering_manager<ConformationalClusteringTraits>::
build_nn_graph(void)
{
  if(this->m_dapp.verbose())
    this->m_dapp.log() << "Step 2: Constructing the NN graph..."<< std::endl;

  this->m_dapp.start_timer();

  if(this->m_dapp.verbose())
    this->m_dapp.log() << "Constructing the vertices..."<< std::endl;
  this->m_builder(this->m_samples.begin(), this->m_samples.end(), this->m_graph);

  typename ConformationalClusteringTraits::Distance_function_for_NNG_vertices distance(this->m_graph); 
  typename ConformationalClusteringTraits::Nearest_neighbors_query nn_query(distance);

  nn_query.set_number_of_neighbors(this->m_number_of_neighbors);
  if(this->m_dapp.verbose())
    {
      this->m_dapp.log() << "Constructing the NN Query engine..."<< std::endl;
      boost::progress_display show_progress(boost::num_vertices(this->m_graph), this->m_dapp.log());
      for(typename boost::graph_traits<typename ConformationalClusteringTraits::Nearest_neighbors_graph>::vertex_iterator 
	    it = boost::vertices(this->m_graph).first; it != boost::vertices(this->m_graph).second; it++)
	{
	  nn_query.insert(*it);
	  ++show_progress;
	}
    }

  if(this->m_dapp.verbose())
    {
      this->m_dapp.log() << "Constructing the edges..."<< std::endl; 
      boost::progress_display show_progress(boost::num_vertices(this->m_graph), this->m_dapp.log());
      for(typename boost::graph_traits<typename ConformationalClusteringTraits::Nearest_neighbors_graph>::vertex_iterator 
	    it = boost::vertices(this->m_graph).first; it != boost::vertices(this->m_graph).second; it++)
	{
	  this->m_builder(*it, nn_query, this->m_graph);
	  ++show_progress;
	}
    }
  else
    {
      for(typename boost::graph_traits<typename ConformationalClusteringTraits::Nearest_neighbors_graph>::vertex_iterator 
	    it = boost::vertices(this->m_graph).first; it != boost::vertices(this->m_graph).second; it++)
	this->m_builder(*it, nn_query, this->m_graph);
    }
    
  this->m_dapp.stop_timer();
  this->m_dapp.reset_timer();
}

template <class ConformationalClusteringTraits>
void T_Conformational_clustering_manager<ConformationalClusteringTraits>::
run_watershed_transform(void)
{
  if(this->m_dapp.verbose())
    this->m_dapp.log() << "Step 3: Running watershed transform..."<< std::endl;

  this->m_dapp.start_timer();

  this->m_elevating_function.set_is_normalized(this->m_normalized_gradient);
  this->m_watershed_transform_max.build(this->m_graph, this->m_elevating_function);

  this->print_persistence_diagram();

  double threshold;
  if(this->m_interactive)
    do
      {
	this->m_dapp.log() << "Please, give a persistence threshold (< 0 for exiting): ";
	try
	  {
	    std::string input;
	    std::cin >> input;
	    std::istringstream iss(input);	    
	    iss >> threshold;
	    if(threshold >= 0)
	      {
		this->m_persistence_threshold = threshold;
		this->m_watershed_transform_max.update_persistence_threshold(this->m_persistence_threshold);
		this->m_dapp.log() << "Number of clusters: " << this->m_watershed_transform_max.get_number_of_maxima() << std::endl;
		this->print_persistence_diagram();
	      }
	  }
	catch(std::exception e)
	  {
	    std::cerr << "Warning: bad input (only numeric types are supported)" << std::endl;
	  }
      }
    while(threshold >= 0);
  else
    this->m_watershed_transform_max.update_persistence_threshold(this->m_persistence_threshold);
  this->print_clusters();

  this->m_dapp.stop_timer();
  this->m_dapp.reset_timer();
}

template <class ConformationalClusteringTraits>
void T_Conformational_clustering_manager<ConformationalClusteringTraits>::
run_application(void)
{
  this->load_samples();

  this->build_nn_graph();

  this->run_watershed_transform();

  if(this->m_dapp.verbose())
    {
      this->m_dapp.log() << std::endl << "Times elapsed for computations (in seconds):" << std::endl;
      this->m_dapp.log() << "-- loading the samples: " <<  this->m_dapp.get_time(1) << std::endl;
      this->m_dapp.log() << "-- building the NN graph: " <<  this->m_dapp.get_time(2) << std::endl;
      this->m_dapp.log() << "-- running watershed transform: " <<  this->m_dapp.get_time(3) << std::endl;
      this->m_dapp.log() << "Total: " <<  this->m_dapp.get_total_time() << std::endl;
      this->m_dapp.log() << "Application terminated."<< std::endl;
    }
  
 

  //it is closed during the destruction of the application in any case
  this->m_dapp.close_log();
}

template <class ConformationalClusteringTraits>
void T_Conformational_clustering_manager<ConformationalClusteringTraits>::
set_prefix(bool with_persistence_threshold)
{
  std::string prefix = "";
  if(with_persistence_threshold && this->m_persistence_threshold > 0)
    {
      std::ostringstream threshold_oss;
      threshold_oss << this->m_persistence_threshold;
      std::string threshold = threshold_oss.str();
      int i = threshold.find_first_of('.');
      if(i != std::string::npos)
	threshold = threshold.replace(i, 1, "_dot_");
      prefix += "_p_" + threshold + "_";
    }
  std::ostringstream nb_oss;
  nb_oss << this->m_number_of_neighbors;
  prefix += "_n_" + nb_oss.str() + "_";
  if(this->m_normalized_gradient)
    prefix += "_N_";

  this->m_dapp.set_output_prefix(this->m_file_loader.get_output_prefix() + prefix);
      
}


template <class ConformationalClusteringTraits>
void T_Conformational_clustering_manager<ConformationalClusteringTraits>::
print_persistence_diagram(void)
{
  if(this->m_dapp.verbose())
    this->m_dapp.log() << "Print persistence diagram..." << std::endl;
    
  this->set_prefix(false);

  std::vector<std::pair<double, double> > intervals;
  this->m_watershed_transform_max.get_finite_persistence_intervals(std::back_inserter(intervals));

  if(intervals.size() < 2)
    {
      if(this->m_dapp.verbose())
	this->m_dapp.log() << "Less than 2 finite intervals..." << std::endl;
      return;
    }

  std::string out_filename = this->m_dapp.get_output_prefix() + "_persistence_diagram.txt";
  std::ofstream out(out_filename.c_str());
  for(unsigned i = 0; i < intervals.size(); i++)
    out << intervals[i].first << " " << intervals[i].second << std::endl;
  out.close();

  std::string out_filename_plot = this->m_dapp.get_output_prefix() + "_persistence_diagram.plot";
  std::ofstream out_plot(out_filename_plot.c_str());
  out_plot << "plot \"" << out_filename << "\"" << std::endl;
  out_plot << "replot x with lines" << std::endl;
  out_plot << "set terminal pdf" << std::endl;
  out_plot << "set output \"" << this->m_dapp.get_output_prefix() << "_persistence_diagram.pdf\"" << std::endl;
  out_plot << "replot" << std::endl;
  out_plot.close();
  std::string cmd = "gnuplot -persist '" + out_filename_plot + "'" ;
  std::system(cmd.c_str());
}


template <class ConformationalClusteringTraits>
void T_Conformational_clustering_manager<ConformationalClusteringTraits>::
print_clusters(void)
{
  if(this->m_dapp.verbose())
    this->m_dapp.log() << "Print clusters..." << std::endl;
  
  this->set_prefix(true);

  this->m_dapp.log() << "Number of clusters: " << this->m_watershed_transform_max.get_number_of_maxima() << std::endl;

  if(this->m_dapp.verbose())
    this->m_dapp.log() << "Saving Clusters..."<< std::endl;
  std::vector<typename ConformationalClusteringTraits::NNG_vertex> maxima;
  this->m_watershed_transform_max.get_maxima(std::back_inserter(maxima));

  std::string filename = this->m_dapp.get_output_prefix() + "_clusters.xml";
  std::ofstream out(filename.c_str());
  boost::archive::xml_oarchive* xml = new boost::archive::xml_oarchive(out);
  unsigned n = this->m_watershed_transform_max.get_number_of_maxima();
  *xml << boost::serialization::make_nvp("persistence_threshold", this->m_persistence_threshold);
  *xml << boost::serialization::make_nvp("number_of_clusters", n);
  for(unsigned i = 0; i < maxima.size(); i++)
    {
      std::list<typename ConformationalClusteringTraits::NNG_vertex> cluster;
      cluster.push_back(maxima[i]);
      std::vector<typename ConformationalClusteringTraits::NNG_vertex> cluster_vector;
      this->m_watershed_transform_max.get_basin_of(maxima[i], std::back_inserter(cluster_vector));
      for(unsigned j = 0; j < cluster_vector.size(); j++)
	if(cluster_vector[j] != maxima[i])
	  cluster.push_back(cluster_vector[j]);
      *xml << boost::serialization::make_nvp("cluster", cluster);
    }

  delete xml;
  out.close();

}

  

#endif
