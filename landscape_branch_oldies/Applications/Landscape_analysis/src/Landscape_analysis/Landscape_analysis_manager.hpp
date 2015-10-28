#ifndef _LANDSCAPE_ANALYSIS_MANAGER_HPP_
#define _LANDSCAPE_ANALYSIS_MANAGER_HPP_

/**
   \file Landscape_analysis_manager.hpp

   \brief Generic manager for reading arguments of the program and running the calculations.
   \author Tom Dreyfus

 */

#define VERSION "0.1047-3.6-Ic-107"

#ifndef _SBL_MODELS_DEFAULT_APPLICATION_HPP_
#include <SBL/Models/Default_application.hpp>
#endif

//List of classes
template <class LandscapeAnalysisTraits> 
class T_Landscape_analysis_manager;


/**
   \sbl_add_package_main_class{Landscape_analysis, T_Landscape_analysis_manager
   , 
   Generic manager for Landscape_analysis.,  

   \tparam LandscapeAnalysisTraits Traits class defining
   the types used in Landscape_analysis (see
   T_Landscape_analysis_traits). 
   } 
*/
template <class LandscapeAnalysisTraits>
class T_Landscape_analysis_manager
{

  //Types

public:

  typedef T_Landscape_analysis_manager<LandscapeAnalysisTraits> Self;

  //! \name Attributes
  //! @{

private:

  //! Base application providing the base options.
  SBL::Models::Default_application                                                  m_dapp;

  //! Helper specific to a specific version of the application.
  std::string                                                                       m_specific_help;

  typename LandscapeAnalysisTraits::Conformations_file_loader                       m_conformations_loader;

  typename LandscapeAnalysisTraits::Transition_paths_file_loader                    m_transition_paths_loader;

  typename LandscapeAnalysisTraits::Transition_graph                                m_transition_graph;

  //! @}
  //! \name Constructors / Destructors
  //! @{
    
public:
  
  //! Construct the manager by initializing the name of the application, and the specific helper to use.
  inline T_Landscape_analysis_manager(const std::string& application_name, const std::string& specific_help);

  //! @}
  //! \name Parser
  //! @{
    
public:

  //! Read the command line and store the options
  inline void parse_command_line(int argc, char *argv[]);

  //! @}
  //! \name Processes
  //! @{
    
public:

  //load the conformations and fill the vertices of the transition graph.
  inline void load_conformations(void);

  //load the transition paths and fill the edges of the transition graph.
  inline void load_transition_paths(void);

  //copute the number of cycles in the transition graph.
  inline void analyse_transition_graph(void);
    
  //! Run all the algorithms from Step 1 to Step 3.
  inline void run_application(void); 

  //! @}
  
};//end class T_Landscape_analysis_manager
  
//Implementation
  
template <class LandscapeAnalysisTraits>
T_Landscape_analysis_manager<LandscapeAnalysisTraits>::
T_Landscape_analysis_manager(const std::string& application_name, const std::string& specific_help)
  : m_dapp(application_name),
    m_specific_help(specific_help)
{
}

template <class LandscapeAnalysisTraits>
void T_Landscape_analysis_manager<LandscapeAnalysisTraits>::parse_command_line(int argc, char *argv[])
{
  try{
    boost::program_options::options_description& description = this->m_dapp.get_options_description();

    description.
      add(this->m_conformations_loader.get_options_description()).
      add(this->m_transition_paths_loader.get_options_description());

      
    //xfc-september09: disabled for now
    //================================================================================


    //bands and slabs
    //      ("kshells,k",boost::program_options::value<unsigned int>(&Distance_list::k)->default_value(2),"kshells; default is -1 ie none")
    
    //("expr,E"  ,boost::program_options::value<std::vector<std::string> >(),"Ask Frederic Cazals")      
    //("resnum,R",boost::program_options::value<int>(),"residue number")
    
    //xfc-october09: redundant with previous option: disable
    //("no_water,W","do not load water")
    //================================================================================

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
    
    //~ std::vector<std::string> unrecognizedOptions =
    //~ po::collect_unrecognized(parsed.options, po::include_positional); 
    
    if (this->m_dapp.is_help())
      {

	std::cout << "Landscape_analysis is an application to analyse the conformations on an energy landscape." << std::endl 
		  << this->m_specific_help << std::endl
		  << "Copyright INRIA / Algorithms - Biology - Structure, 2014." << std::endl;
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
    if(!this->m_conformations_loader.is_valid_options(message)) 
      {
	std::cerr << message << std::endl;
	exit(EXIT_FAILURE);
      }
    if(!this->m_transition_paths_loader.is_valid_options(message)) 
      {
	std::cerr << message << std::endl;
	exit(EXIT_FAILURE);
      }
    
    this->m_dapp.add_output_prefix(this->m_conformations_loader.get_output_prefix());
    this->m_dapp.add_output_prefix(this->m_transition_paths_loader.get_output_prefix());
    //Open log files here!
    this->m_dapp.open_log();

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

template <class LandscapeAnalysisTraits>
void T_Landscape_analysis_manager<LandscapeAnalysisTraits>::load_conformations(void)
{
  if(this->m_dapp.verbose())
    this->m_dapp.log() << std::endl << "Step 1: Loading the conformations..."<< std::endl;
  this->m_dapp.start_timer();

  bool ok = this->m_conformations_loader.build();

  if(!ok)
    {
      std::cerr << "Error: Problem while parsing Conformations file." <<std::endl;
      exit (EXIT_FAILURE);
    }


  for(unsigned i = 0; i < this->m_conformations_loader.get_data().size(); i++)
    boost::add_vertex(typename LandscapeAnalysisTraits::Vertex_property(LandscapeAnalysisTraits::MORSE_UNDEFINED, this->m_conformations_loader.get_data()[i]),
		      this->m_transition_graph);

  if(this->m_dapp.verbose())
    {
      this->m_conformations_loader.statistics(this->m_dapp.log());
      this->m_dapp.log() << std::endl;  
    }

  this->m_dapp.stop_timer();
  this->m_dapp.reset_timer();
}

template <class LandscapeAnalysisTraits>
void T_Landscape_analysis_manager<LandscapeAnalysisTraits>::load_transition_paths(void)
{
  if(this->m_dapp.verbose())
    this->m_dapp.log() << std::endl << "Step 2: Loading the transition_paths..."<< std::endl;
  this->m_dapp.start_timer();

  bool ok = this->m_transition_paths_loader.build();

  if(!ok)
    {
      std::cerr << "Error: Problem while parsing transition paths file." <<std::endl;
      exit (EXIT_FAILURE);
    }

  typename LandscapeAnalysisTraits::Lrmsd lrmsd;
  for(unsigned i = 0; i < this->m_transition_paths_loader.get_data().size(); i++)
    {
      typename LandscapeAnalysisTraits::Transition_graph_traits::vertex_descriptor min1, min2, saddle;
      min1 = this->m_transition_paths_loader.get_data()[i].get<0>();
      min2 = this->m_transition_paths_loader.get_data()[i].get<1>();
      saddle = this->m_transition_paths_loader.get_data()[i].get<2>();

      assert(this->m_transition_graph[min1].first != LandscapeAnalysisTraits::MORSE_SADDLE_1);
      this->m_transition_graph[min1].first = LandscapeAnalysisTraits::MORSE_MINIMUM;
      assert(this->m_transition_graph[min2].first != LandscapeAnalysisTraits::MORSE_SADDLE_1);
      this->m_transition_graph[min2].first = LandscapeAnalysisTraits::MORSE_MINIMUM;
      assert(this->m_transition_graph[saddle].first != LandscapeAnalysisTraits::MORSE_MINIMUM);
      this->m_transition_graph[saddle].first = LandscapeAnalysisTraits::MORSE_SADDLE_1;

      if(!boost::edge(min1, saddle, this->m_transition_graph).second)
	{
	  typename LandscapeAnalysisTraits::Transition_graph_traits::edge_descriptor e =
	    boost::add_edge(min1, saddle, this->m_transition_graph).first;
	  boost::put(boost::edge_weight, this->m_transition_graph, e, lrmsd(this->m_transition_graph[min1].second, this->m_transition_graph[saddle].second));
	}
      if(!boost::edge(min2, saddle, this->m_transition_graph).second)
	{
	  typename LandscapeAnalysisTraits::Transition_graph_traits::edge_descriptor e =
	    boost::add_edge(min2, saddle, this->m_transition_graph).first;
	  boost::put(boost::edge_weight, this->m_transition_graph, e, lrmsd(this->m_transition_graph[min2].second, this->m_transition_graph[saddle].second));
	}
    }

  if(this->m_dapp.verbose())
    {
      this->m_transition_paths_loader.statistics(this->m_dapp.log());
      this->m_dapp.log() << std::endl;  
    }

  this->m_dapp.stop_timer();
  this->m_dapp.reset_timer();
}

template <class LandscapeAnalysisTraits>
void T_Landscape_analysis_manager<LandscapeAnalysisTraits>::analyse_transition_graph(void)
{
  if(this->m_dapp.verbose())
    this->m_dapp.log() << std::endl << "Step 3: Analysing the Transition Graph..."<< std::endl;
  this->m_dapp.start_timer();

  typename LandscapeAnalysisTraits::Union_find union_find;
  for(unsigned i = 0; i < boost::num_vertices(this->m_transition_graph); i++)
    union_find.make_set();

  unsigned nb_cycles = 0;

  for(unsigned i = 0; i < this->m_transition_paths_loader.get_data().size(); i++)
    {
      typename LandscapeAnalysisTraits::Transition_graph_traits::vertex_descriptor min1, min2, saddle;
      min1 = this->m_transition_paths_loader.get_data()[i].get<0>();
      min2 = this->m_transition_paths_loader.get_data()[i].get<1>();
      saddle = this->m_transition_paths_loader.get_data()[i].get<2>();
      
      if(union_find.find_set(union_find[min1]) == union_find.find_set(union_find[min2]))
	nb_cycles++;
      else
	{
	  union_find.union_sets(union_find[min1], union_find[min2]);
	  union_find.union_sets(union_find[min1], union_find[saddle]);
	}
    }

  std::vector<typename LandscapeAnalysisTraits::FT> distances;
  for(typename LandscapeAnalysisTraits::Transition_graph_traits::edge_iterator 
	it = boost::edges(this->m_transition_graph).first; it != boost::edges(this->m_transition_graph).second; it++)
    distances.push_back(boost::get(boost::edge_weight, this->m_transition_graph, *it));
  std::sort(distances.begin(), distances.end());

  if(this->m_dapp.verbose())
    {
      this->m_dapp.log() << "Statistics: "<< std::endl;
      this->m_dapp.log() << "Betti numbers 0, 1: " << union_find.get_number_of_independent_sets() << " " << nb_cycles << std::endl;
      this->m_dapp.log() << "min / median / max of distances: " << distances.front() << " " << distances[distances.size() / 2] << " " << distances.back() << std::endl;
      
    }

  this->m_dapp.stop_timer();
  this->m_dapp.reset_timer();
}


//-------------------------------------------------------------------
//-- Main switch
//-------------------------------------------------------------------
template <class LandscapeAnalysisTraits>
void T_Landscape_analysis_manager<LandscapeAnalysisTraits>::run_application(void)
{
  this->load_conformations();
  this->load_transition_paths();
  this->analyse_transition_graph();

  if(this->m_dapp.verbose())
    {
      this->m_dapp.log() << std::endl << "Times elapsed for computations (in seconds):" << std::endl;
      this->m_dapp.log() << "-- loading the conformations: " <<  this->m_dapp.get_time(1) << std::endl;
      this->m_dapp.log() << "-- loading the transition paths: " <<  this->m_dapp.get_time(2) << std::endl;
      this->m_dapp.log() << "-- analysing the transition graph: " <<  this->m_dapp.get_time(3) << std::endl;
      
      this->m_dapp.log() << "Total: " <<  this->m_dapp.get_total_time() << std::endl;
      
      this->m_dapp.log() << "Application terminated."<< std::endl;
    }

  //it is closed during the destruction of the application in any case
  this->m_dapp.close_log();
}

#endif
