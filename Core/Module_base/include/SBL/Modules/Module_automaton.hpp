#ifndef _SBL_MODULES_MODULE_AUTOMATON_BASE_HPP_
#define _SBL_MODULES_MODULE_AUTOMATON_BASE_HPP_

/** \file Module_automaton_base.hpp
   \brief Introduce basic command line options and variables for a default application.
   \author Tom Dreyfus
   \details 
   <b>Namespace</b>: None\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> : 

   \li CGAL/Timer

   \li boost/program_options

*/

#ifndef _SBL_MODULES_MODULE_BASE_HPP_
#include <SBL/Modules/Module_base.hpp>
#endif

#ifndef _SBL_MODULES_LOADER_BASE_HPP_
#include <SBL/Modules/Loader_base.hpp>
#endif

#ifndef _BOOST_GRAPH_ADJACENCY_LIST_HPP_
#define _BOOST_GRAPH_ADJACENCY_LIST_HPP_
#include <boost/graph/adjacency_list.hpp>
#endif

#ifndef _CGAL_TIMER_H_
#define _CGAL_TIMER_H_
#include <CGAL/Timer.h>
#endif

#ifndef _STL_TIME_H_
#define _STL_TIME_H_
#include <time.h> 
#endif

#ifndef _STL_QUEUE_
#define _STL_QUEUE_
#include <queue>
#endif

#ifndef _STL_STRING_
#define _STL_STRING_
#include <string>
#endif

#ifndef _STL_FSTREAM_
#define _STL_FSTREAM_
#include <fstream>
#endif

#ifndef _STL_IOSTREAM_
#define _STL_IOSTREAM_
#include <iostream>
#endif

#ifndef _STL_SSTREAM_
#define _STL_SSTREAM_
#include <sstream>
#endif

#include<boost/function.hpp>

namespace SBL
{

  namespace Modules
  {

    /**
       \addPackageComponent{Module_base, Module_automaton
       ,
       Application class with basic command line options and variables for a default application,

       It provides the follozing functionnality:

       \li a prefix for the output files (that can be imposed or deduced automatically from the options)\,

       \li a directory where to create the output files\,
       
       \li a log system allowing to put the log on the standard output or in a log file\,
       
       \li a help system allowing to interrupt the application by providing the list of options\,
       
       \li a verbose system allowing to switch between two modes of verbosity levels\,
       
       \li a timer system allowing to compute the time spent in a routine and to deduce the total spent time.

       }
    */
    class Module_automaton : public SBL::Modules::Module_base
    {
      //Types

    public:

      typedef Module_automaton                                                  Self;

      typedef Module_base                                                       Base;

      typedef boost::function0<bool>                                            Is_next_module;

      struct Is_next_module_default;

      typedef boost::function2<void, Module_base&, Module_base&>                Module_joint;

      union Module_or_loader
      {
	Module_base* module;
	Loader_base* loader;
      };

      //bool: is created internally or not
      typedef std::pair<bool, Module_or_loader>                                 Vertex_property;

      struct Edge_property;

      typedef boost::adjacency_list<boost::vecS, boost::vecS, boost::directedS,
				    Vertex_property, Edge_property>             Automaton_graph;

      typedef boost::graph_traits<Automaton_graph>                              Automaton_graph_traits;

      typedef Automaton_graph_traits::vertex_descriptor                         Vertex;

      typedef Automaton_graph_traits::edge_descriptor                           Edge;

      //! \name Attributes
      //! @{

    public:

      Automaton_graph                                                   m_graph;

      bool                                                              m_already_parsed;

    private: 


      //! Name of the application.
      std::string                                                       m_application_name;

      //! Tag checking that the current application does not run and shows only the help.
      bool                                                              m_is_help;  

      //! Helper of the application
      std::string                                                       m_helper;  

      //! Switch between different verbosity levels.
      unsigned                                                          m_verbose;

      //! Tag checking that the standard output is print instead in a file.
      bool                                                              m_is_log;

      //! If any, pointer to the log file containing the standard output.
      std::ostream*                                                     m_log_file; 

      //! Default output prefix, that is a base for an output prefix.
      std::string                                                       m_default_output_prefix;

      //! Output prefix, that is the output prefix to be added to all the files.
      std::string                                                       m_output_prefix;

      //! Directory that will contain all the output files.
      std::string                                                       m_output_directory;

      //! Timer computing the time spent by a process.
      CGAL::Timer                                                       m_timer;

      //! List of names of the different steps of the application.
      std::vector<std::string>                                          m_step_names;

      //! Each time the timer is started and stopped, the time is added to this list.
      std::vector<double>                                               m_times;

      std::vector<std::pair<bool, SBL::Modules::Loader_base*> >         m_loaders;

      std::vector<SBL::Modules::Module_input*>                          m_inputs;

      std::vector<bool>                                                 m_is_reportings;

      //! @}
      //! \name Constructors
      //! @{

    public:

      //! Initialize this application with a name.
      inline Module_automaton(const std::string& application_name = "no-application-name");

      //! Clear this application and close the log.
      inline ~Module_automaton(void);

      //! @}
      //! \name Options Description
      //! @{

    public:

      //! Check that the parsed options are valid for this application.
      inline bool check_options(std::string& message)const;

      //! @}
      //! \name Output Prefix
      //! @{

    public:

      //! Check that the output prefix is implicit and is automatically deduced from the input options.
      inline bool is_implicit_output_prefix(void)const;

      //! Access to the output prefix of this application.
      inline std::string get_output_prefix(void)const;

      //! Set this output prefix to the prefix passed as argument.
      inline void set_output_prefix(const std::string& prefix);

      //! Add to the end of this output prefix the prefix passed as argument.
      inline void add_output_prefix(const std::string& prefix);

      //! @}
      //! \name Output Directory
      //! @{

    public:

      //! Access to the directory that contains all the output files.
      inline const std::string& get_output_directory(void)const;

      //! @}
      //! \name Help
      //! @{

    public:

      //! Check that the current application does not run and shows only the help.
      inline bool is_help(void)const;

      //! Set the helper of the application.
      inline void add_helper(const std::string& helper);

      //! Get the helper of the application.
      inline std::string get_helper(void)const;

      //! @}
      //! \name Verbosity
      //! @{

    public:

      //! Return the verbosity level.
      inline unsigned verbose(void)const;

      //! @}
      //! \name Log
      //! @{

    public:

      //! Check that the standard output is print in a file.
      inline bool is_log(void)const;

      //! Stream for the standard output, that can be either the shell or a file.
      inline std::ostream& log(void);

      //! Open the file that will contain the standard output, if any.
      inline void open_log(void);

      //! Close the file that will contain the standard output, if any.
      inline void close_log(void);

      //! @}
      //! \name Step Names
      //! @{

    public:

      //! Add the name of the last step recorded.
      inline void add_step_name(const std::string& name);

      //! Get the name of the ith step (starting at 1).
      inline const std::string& get_step_name(unsigned i)const;

      //! Starts a new step with the given name by starting the timer.
      inline void step_begin(unsigned i);

      //! Terminates the last step by stopping and reseting the timer.
      inline void step_end(unsigned i);

      //! @}
      //! \name Timers
      //! @{

    public:

      //! Start the timer and return the time from which it was started.
      inline double start_timer(void);

      //! Stop the timer and return the time from which it was stopped.
      inline double stop_timer(void);

      //! Reset the timer and store the time passed from the last time it was reset, and return this time.
      inline double reset_timer(void);

      //! Return the number of times the reset operation was done on the timer.
      inline unsigned get_number_of_time_steps(void)const;

      //! Access to the time of the ith reset (starting at 1).
      inline const double& get_time(unsigned i)const;

      //! Return the sum of all times recorded at each reset.
      inline double get_total_time(void)const;

      //! Print the summary of the time spent in each step.
      inline void print_time_summary(void);

      //! @}
      //! \name Modules
      //! @{

    private:

      inline void make_start_vertex(void);

      inline void make_end_vertex(void);

    public:

      inline Vertex get_start_vertex(void);

      inline Vertex get_end_vertex(void);

      //! Registers a loader into the automaton: note that loaders are executed before the modules.
      template <class Loader>
      inline void register_loader(void);

      //! Registers a loader into the automaton: note that loaders are executed before the modules.
      inline void register_loader(Loader_base& loader);

      //! Registers a module with an input: note that modules are executed in a FIFO manner.
      template <class Module>
      inline Vertex register_module(void);

      //! Registers a module without any input: note that modules are executed in a FIFO manner.
      inline Vertex register_module(Module_base&);

      //! Registers a module with an input: note that modules are executed in a FIFO manner.
      inline Edge join_modules(Vertex u, Vertex v, const Module_joint& join);

    public:

      inline void run(bool verbose, std::ostream& out);

      inline void statistics(std::ostream& out);

      inline void report(const std::string& prefix);

    public:

      inline void make_options(void);

      inline void make_default_options(void);

      //! Parses the command line options and store the values of the options: the check_options method is called for all loaders and all modules.
      inline void parse_command_line(int argc, char *argv[]);

      //! Runs the application by first running the laoders, then running the modules.
      inline void run_application(void);

      //! @}
  
    };//end class Module_automaton

    //Implementation

    struct Module_automaton::Is_next_module_default
    {
      inline bool operator()(void)const
      {
	return true;
      }
    };//end struct Is_next_module_default

    struct Module_automaton::Edge_property
    {

      Is_next_module  is_next_module;

      Module_joint    join_modules;

      inline Edge_property(const Is_next_module& next, const Module_joint& join)
	: is_next_module(next),
	  join_modules(join)
      {
      }

      inline Edge_property(const Module_joint& join)
	: is_next_module(Is_next_module_default()),
	  join_modules(join)
      {
      }

    };//end struct Edge_property

    Module_automaton::Module_automaton(const std::string& application_name)
      : m_application_name(application_name),
	m_log_file(NULL),
	m_default_output_prefix(""),
	m_output_directory("."),
	m_verbose(0),
	m_is_log(false),
	m_is_help(false),
	m_already_parsed(false)
    {
      this->make_start_vertex();
      this->make_end_vertex();
    }

    Module_automaton::~Module_automaton(void)
    {
      if(this->is_log())
	this->close_log();
      for(unsigned i = 0; i < this->m_inputs.size(); i++)
	if(this->m_inputs[i] != NULL)
	  delete this->m_inputs[i];
      this->m_inputs.clear();

      for(unsigned i = 0; i < this->m_loaders.size(); i++)
	if(this->m_loaders[i].first)
	  delete this->m_loaders[i].second;

      for(Automaton_graph_traits::vertex_iterator it = boost::vertices(this->m_graph).first; it != boost::vertices(this->m_graph).second; it++)
	if(this->m_graph[*it].first)
	  delete this->m_graph[*it].second;
      
    }

    bool Module_automaton::is_help(void)const
    {
      return this->m_is_help;
    }

    void Module_automaton::add_helper(const std::string& helper)
    {
      this->m_helper += helper;
    }

    std::string Module_automaton::get_helper(void)const
    {
      std::time_t rawtime;
      std::time(&rawtime);
      std::ostringstream oss;
      oss << this->m_helper << std::endl << std::endl
	  << "Copyright Inria / Algorithms - Biology - Structure, "
	  << (std::gmtime(&rawtime)->tm_year+1900) << "." << std::endl;
      return oss.str();
    }

    unsigned Module_automaton::verbose(void)const
    {
      return this->m_verbose;
    }

    bool Module_automaton::is_log(void)const
    {
      return this->m_is_log;
    }

    std::ostream& Module_automaton::log(void)
    {
      if(this->m_log_file == NULL)
	return std::cout;
      else
	return *this->m_log_file;
    }

    void Module_automaton::open_log(void)
    {
      if(this->is_log())
	{
	  if(this->m_log_file != NULL)
	    delete this->m_log_file;
	  this->m_log_file = NULL;
	  this->m_log_file = new std::ofstream((this->get_output_prefix() + "_log.txt").c_str());
	}
  
    }

    void Module_automaton::close_log(void)
    {
      if(this->is_log())
	{
	  if(this->m_log_file != NULL)
	    delete this->m_log_file;
	  this->m_log_file = NULL;
	}
    }

    bool Module_automaton::is_implicit_output_prefix(void)const
    {
      return this->m_default_output_prefix.compare("IMPLICIT") == 0;
    }

    std::string Module_automaton::get_output_prefix(void)const
    {
      if(!this->is_implicit_output_prefix())
	{
	  if(this->m_default_output_prefix.compare("") == 0)
	    return this->get_output_directory() + "/" + this->m_application_name + "_";
	  else
	    return this->get_output_directory() + "/" + this->m_default_output_prefix  + "_";
	}
      else  
	{
	  std::string prefix = this->get_output_directory() + "/" + this->m_application_name + "_" + this->m_output_prefix;
	  for(unsigned i = 0; i < this->m_loaders.size(); i++)
	    prefix += this->m_loaders[i].second->get_output_prefix();
	  for(Automaton_graph_traits::vertex_iterator it = boost::vertices(this->m_graph).first;  it != boost::vertices(this->m_graph).second; it++)
	    if(this->m_graph[*it].second != NULL)
	      prefix += this->m_graph[*it].second->get_output_prefix();
	  return prefix;
	}
    }

    const std::string& Module_automaton::get_output_directory(void)const
    {
      return this->m_output_directory;
    }

    double Module_automaton::start_timer(void)
    {
      double t = this->m_timer.time();
      this->m_timer.start();
      return t;
    }

    double Module_automaton::stop_timer(void)
    {
      this->m_timer.stop();
      return this->m_timer.time();
    }

    double Module_automaton::reset_timer(void)
    {
      double t = this->m_timer.time();
      this->m_times.push_back(t);
      this->m_timer.reset();
      return t;
    }

    unsigned Module_automaton::get_number_of_time_steps(void)const
    {
      return this->m_times.size();
    }


    const double& Module_automaton::get_time(unsigned i)const
    {
      assert(i > 0 && i <= this->m_times.size());
      return this->m_times[i - 1];
    }

    double Module_automaton::get_total_time(void)const
    {
      double t = 0;
      for(unsigned i  = 1; i <= this->get_number_of_time_steps(); i++)
	t += this->get_time(i);
      return t;
    }
    void Module_automaton::print_time_summary(void)
    {
      this->log() << std::endl << "Times elapsed for computations (in seconds):" << std::endl;
      for(unsigned i = 1; i <= this->m_step_names.size(); i++)
	this->log() << "-- " << this->get_step_name(i) << ": " << this->get_time(i) << std::endl;
      this->log() << "Total: " <<  this->get_total_time() << std::endl;
      
      
    }

    void Module_automaton::add_step_name(const std::string& name)
    {
      this->m_step_names.push_back(name);
    }

    const std::string& Module_automaton::get_step_name(unsigned i)const
    {
      assert(i > 0 && i <= this->m_step_names.size());
      return this->m_step_names[i - 1];
    }

    void Module_automaton::step_begin(unsigned i)
    {
      if(this->verbose())
	this->log() << "Begin step " << i << ": " << this->get_step_name(i) << std::endl;
      this->start_timer();
    }

    void Module_automaton::step_end(unsigned i)
    {
      this->stop_timer();
      this->reset_timer();
      if(this->verbose())
	this->log() << "End step " << i << std::endl << std::endl;
    }

    bool Module_automaton::check_options(std::string& message)const
    {
      for(unsigned i = 0; i < this->m_loaders.size(); i++)
	if(!this->m_loaders[i].second->check_options(message))
	  return false;
      for(Automaton_graph_traits::vertex_iterator it = boost::vertices(this->m_graph).first;  it != boost::vertices(this->m_graph).second; it++)
	if(this->m_graph[*it].second != NULL)
	  if(this->m_graph[*it].second->check_options(message))
	    return false;
      return true;
    }

    void Module_automaton::set_output_prefix(const std::string& prefix)
    {
      std::string p = prefix;
      int i = p.find_first_of('.');
      while(i != std::string::npos)
	{
	  p.replace(i, 1, "_dot_");
	  i = p.find_first_of('.');
	}
      this->m_output_prefix = p;
    }

    void Module_automaton::add_output_prefix(const std::string& prefix)
    {
      std::string p = prefix;
      int i = p.find_first_of('.');
      while(i != std::string::npos)
	{
	  p.replace(i, 1, "_dot_");
	  i = p.find_first_of('.');
	}

      this->m_output_prefix += prefix;
    }

    void Module_automaton::make_start_vertex(void)
    {
      Vertex u = boost::add_vertex(std::make_pair(false, new Module_base()), this->m_graph);
      delete this->m_graph[u].second;
      this->m_graph[u].second = NULL;
    }

    void Module_automaton::make_end_vertex(void)
    {
      Vertex u = boost::add_vertex(std::make_pair(false, new Module_base()), this->m_graph);
      delete this->m_graph[u].second;
      this->m_graph[u].second = NULL;
    }

    Module_automaton::Vertex Module_automaton::get_start_vertex(void)
    {
      return *boost::vertices(this->m_graph).first;
    }

    Module_automaton::Vertex Module_automaton::get_end_vertex(void)
    {
      return *(++boost::vertices(this->m_graph).first);
    }

    void Module_automaton::register_loader(Loader_base& loader)
    {
      this->m_loaders.push_back(std::make_pair(true, &loader));
    }

    template <class Loader>
    void Module_automaton::register_loader(void)
    {
      return boost::add_vertex(std::make_pair(false, Module_or_loader().loader = new Loader()), this->m_graph)
    }

    Module_automaton::Vertex Module_automaton::register_module(Module_base& module)
    {
      return boost::add_vertex(std::make_pair(false, Module_or_loader().module = &module), this->m_graph);
    }

    template <class Module>
    Module_automaton::Vertex Module_automaton::register_module(void)
    {
      return boost::add_vertex(std::make_pair(true, Module_or_loader().module = new Module()), this->m_graph);
    }

    Module_automaton::Edge Module_automaton::join_modules(Vertex u, Vertex v, const Module_joint& join)
    {
      return boost::add_edge(u, v, Edge_property(join), this->m_graph).first;
    }







    void Module_automaton::run(bool verbose, std::ostream& out)
    {
      std::queue<Vertex> vertices;
      vertices.push(this->get_start_vertex());
      unsigned i = 1;
      while(!vertices.empty())
	{
	  Vertex u = vertices.front();
	  vertices.pop();

	  this->step_begin(i);
	  this->m_graph[u].second->run(verbose, out);
	  this->step_end(i);

	  this->m_graph[u].second->statistics(this->log());
	  this->m_graph[u].second->report(this->get_output_prefix());

	  for(Automaton_graph_traits::out_edge_iterator it = boost::out_edges(u, this->m_graph).first;
	      it != boost::out_edges(u, this->m_graph).second; it++)
	    if(boost::target(*it, this->m_graph) != this->get_end_vertex())
	      vertices.push(boost::target(*it, this->m_graph));

	  i++;
	}
    }

    void Module_automaton::make_default_options(void)
    { 

      Base::get_options() = new boost::program_options::options_description("General Options");
      Base::get_options()->add_options()
	("help,h",
	 boost::program_options::value<bool>(&this->m_is_help)->implicit_value(true)->default_value(false), 
	 "Print this help message")
	("log,l",
	 boost::program_options::value<bool>(&this->m_is_log)->implicit_value(true)->default_value(false), 
	 "Put the log in a file")
	("verbose,v", 
	 boost::program_options::value<unsigned>(&this->m_verbose)->implicit_value(1)->default_value(0), 
	 "The application speaks a lot")
	("directory-output,d",
	 boost::program_options::value<std::string>(&this->m_output_directory)->default_value("."),
	 "Output directory containing the output files (default is current)")
	("output-prefix,o",
	 boost::program_options::value<std::string>(&this->m_default_output_prefix)->default_value("")->implicit_value("IMPLICIT"), 
	 "Prefix to add to all output file names");
      
    }

    void Module_automaton::make_options(void)
    { 
      for(unsigned i = 0; i < this->m_loaders.size(); i++)
	if(this->m_loaders[i].second->get_options() != NULL)
	  if(Base::get_options() != NULL)
	    Base::get_options()->add(*this->m_loaders[i].second->get_options());
	  else
	    {
	      Base::get_options() = new boost::program_options::options_description("Automaton");
	      Base::get_options()->add(*this->m_loaders[i].second->get_options());
	    }

      for(Automaton_graph_traits::vertex_iterator it = boost::vertices(this->m_graph).first; it != boost::vertices(this->m_graph).second; it++)
	if(this->m_graph[*it].second != NULL && this->m_graph[*it].second->get_options() != NULL)
	  if(Base::get_options() != NULL)
	    Base::get_options()->add(*this->m_graph[*it].second->get_options());
	  else
	    {
	      Base::get_options() = new boost::program_options::options_description("Automaton");
	      Base::get_options()->add(*this->m_graph[*it].second->get_options());
	    }

    }

    void  Module_automaton::parse_command_line(int argc, char *argv[])
    {   
      if(this->m_already_parsed)
	return;

      this->m_already_parsed = true;
      this->make_default_options();
      this->make_options();

      boost::program_options::command_line_parser parser(argc,argv);
      parser.allow_unregistered().options(*Base::get_options());
      boost::program_options::parsed_options parsed = parser.run();
      boost::program_options::variables_map vm;   
      boost::program_options::store(parsed, vm);
      boost::program_options::notify(vm); // recognized options
      std::vector<std::string> unknown_options = boost::program_options::collect_unrecognized(parsed.options, boost::program_options::include_positional);

      if (!unknown_options.empty())
	{
	  std::cerr << "Fatal error: unrecognized option(s): ";
	  std::copy(unknown_options.begin(),unknown_options.end(),std::ostream_iterator<std::string>(std::cerr," "));
	  std::cerr << "\n";
	  exit(EXIT_FAILURE);
	}
    
      if(this->is_help())
	{ 
	  std::cout << this->get_helper() << std::endl;
	  std::cout << *Base::get_options() << std::endl;
	  exit(EXIT_SUCCESS);
	}

      std::string message;
      if(!this->check_options(message))
	{
	  std::cerr  << message << std::endl;
	  exit(EXIT_FAILURE);
	}

      this->open_log();  
      if(this->verbose())
	{
	  this->log() << "Running: ";
	  for(unsigned i = 0; i < argc; i++)
	    this->log() << " " << argv[i];
	  this->log() << std::endl << std::endl;
	}
    }

    void  Module_automaton::statistics(std::ostream& out)
    {   
      if(this->verbose())
	{
	  out << "Statistics: " << std::endl;
	  this->print_time_summary();
	  out << std::endl;
	}
    }

    void Module_automaton::report(const std::string& prefix)
    {
      //todo
    }

    void Module_automaton::run_application(void)
    {
      for(unsigned i = 0; i < this->m_loaders.size(); i++)
	if(!this->m_loaders[i].second->load(this->verbose(), this->log()))
	  {
	    std::cerr << "Problem while loading files: exiting" << std::endl;
	    exit(EXIT_FAILURE);	
	  }
      if(this->verbose())
	this->log() << std::endl;
      this->run(this->verbose(), this->log());
    }

  }//end namespace Modules

}//end namespace SBL


#endif
