#ifndef _SBL_MODULES_MODULE_AUTOMATON_HPP_
#define _SBL_MODULES_MODULE_AUTOMATON_HPP_

/** \file Module_automaton.hpp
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

#ifndef _BOOST_GRAPH_GRAPHVIZ_HPP_
#define _BOOST_GRAPH_GRAPHVIZ_HPP_
#include <boost/graph/graphviz.hpp>
#endif

#ifndef _CGAL_TIMER_H_
#define _CGAL_TIMER_H_
#include <CGAL/Timer.h>
#endif

#ifndef _STL_TIME_H_
#define _STL_TIME_H_
#include <time.h> 
#endif

#ifndef _STL_STACK_
#define _STL_STACK_
#include <stack>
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

      //TODO: 

      //-- add the possibility to customize the options description (description name, option name, option helper)

      //-- in a loop, we should indent the output to clearly show where is it


      //Types

    public:

      typedef Module_automaton                                                  Self;

      typedef Module_base                                                       Base;

      typedef boost::function1<bool, Module_base&>                              Is_next_module;

    
      struct Is_next_module_default
      {
	inline bool operator()(Module_base&)const
	{
	  return true;
      }
      };//end struct Is_next_module_default

      typedef boost::function2<void, Module_base&, Module_base&>                Module_joint;

      typedef boost::function2<void, Loader_base&, Module_base&>                Loader_joint;

      struct Module_loop_joint
      {
	//initialization of the loop
	virtual void init(void){}
	//condition for stopping the loop
	virtual bool is_at_end(void)const{return true;}
	//increment of the loop
	virtual void next(void){}
	//what to update in the loop
	virtual void update(Module_base& module){}
	//return a name associated to this step of the loop
	virtual std::string get_name(void)const{return "";}
      };//end struct Module_loop_joint

      struct Vertex_property
      {
	bool         is_internal;
	Module_base* module;
	Loader_base* loader;
	inline Vertex_property(void)
	: module(NULL),
	  loader(NULL),
	  is_internal(false)
	{
	}
	inline Vertex_property(Module_base* m)
	: module(m),
	  loader(NULL),
	  is_internal(false)
	{
	}
	inline Vertex_property(Loader_base* l)
	: module(NULL),
	  loader(l),
	  is_internal(false)
	{
	}
      
	inline void clear(void)
	{
	  if(this->is_internal)
	    if(module != NULL)
	      delete module;
	    else if(loader == NULL)
	      delete loader;

	  module = NULL;
	  loader = NULL;
	}
      
      };//end struct Vertex_property


      struct Edge_property
      {
	
	Is_next_module  is_next_module;
	
	Module_joint    join_modules;

	Loader_joint    join_loader_to_module;

	Module_loop_joint* loop_joint;

	bool               is_internal_loop_joint;

	bool               is_target_duplicated_in_loop;
	
	inline Edge_property(const Is_next_module& next, const Module_joint& join)
	  : is_next_module(next),
	    join_modules(join),
	    join_loader_to_module(),
	    loop_joint(NULL),
	    is_internal_loop_joint(false),
	    is_target_duplicated_in_loop(false)
	{
	}
	
	inline Edge_property(const Module_joint& join)
	: is_next_module(Is_next_module_default()),
	  join_modules(join),
	  join_loader_to_module(),
	  loop_joint(NULL),
	  is_internal_loop_joint(false),
	  is_target_duplicated_in_loop(false)
	{
	}
	
	inline Edge_property(const Loader_joint& join)
	: is_next_module(Is_next_module_default()),
	  join_modules(),
	  join_loader_to_module(join),
	  loop_joint(NULL),
	  is_internal_loop_joint(false),
	  is_target_duplicated_in_loop(false)
	{
	}
	
	inline Edge_property(Module_loop_joint* loop)
	: is_next_module(Is_next_module_default()),
	  join_modules(),
	  join_loader_to_module(),
	  loop_joint(loop),
	  is_internal_loop_joint(false),
	  is_target_duplicated_in_loop(false)
	{
	}
	
	inline Edge_property(void)
	: is_next_module(Is_next_module_default()),
	  join_modules(),
	  join_loader_to_module(),
	  loop_joint(NULL),
	  is_internal_loop_joint(false),
	  is_target_duplicated_in_loop(false)
	{
	}
	
	inline ~Edge_property(void)
	{
	  if(this->is_internal_loop_joint)
	    delete loop_joint;
	}
	
      };//end struct Edge_property
      
      typedef boost::adjacency_list<boost::listS, boost::vecS, boost::bidirectionalS,
				    Vertex_property, Edge_property>             Automaton_graph;

      typedef boost::graph_traits<Automaton_graph>                              Automaton_graph_traits;

      typedef Automaton_graph_traits::vertex_descriptor                         Vertex;

      typedef Automaton_graph_traits::edge_descriptor                           Edge;

    private:
    
      class Vertex_property_label_writer
      {
	Self* m_self;
	
      public:
	
	inline Vertex_property_label_writer(Self* self)
	: m_self(self)
	{
	}
	inline void operator()(std::ostream& out, const Vertex& v)const {

	  out << "[label=< <font color=\"black\"><b>" << this->m_self->get_step_name(v) << "</b></font>";	  
	  if(this->m_self->is_start_vertex(v))
	    out <<  ">, shape=diamond, fillcolor=gray, style=filled]"; 
	  else if(this->m_self->is_end_vertex(v))
	    out <<  ">, shape=diamond, fillcolor=gray, style=filled]"; 
	  else if(this->m_self->is_loader_vertex(v))
	    out << "<br/><font color=\"black\">" << this->m_self->get_option_names_list(v) << "</font> >, shape=rectangle]";
	  else if(this->m_self->is_module_vertex(v))
	    if(this->m_self->get_module(v).get_options() == NULL)
	      out << ">]";
	    else
	      out << "<br/><font color=\"black\">" << this->m_self->get_option_names_list(v)  << "</font> >]";
	  else
	    assert(false);
	}
      };
      //end class Vertex_property_label_writer
      
  
      class Edge_property_label_writer
      {
	Self* m_self;
	
      public:
	
	inline Edge_property_label_writer(Self* self)
	: m_self(self)
	{
	}
	inline void operator()(std::ostream& out, const Edge& e)const {
	  if(!this->m_self->is_start_vertex(boost::source(e, this->m_self->m_graph)) ||
	     !this->m_self->is_end_vertex(boost::target(e, this->m_self->m_graph)))
	    {
	      if(this->m_self->is_loop_edge(e))
		out << "[label=\"Loop: " << this->m_self->get_edge_name(e) << "\", color=\"#000000:#444444:#888888:#BBBBBB\"]";
	      else if(!this->m_self->get_edge_name(e).empty())
		out << "[label=\"" << this->m_self->get_edge_name(e) << "\"]";
	    }
	}
      };//end class Edge_property_label_writer

      class Graph_property_label_writer
      {
	Self* m_self;
	
      public:
	
	inline Graph_property_label_writer(Self* self)
	: m_self(self)
	{
	}
	inline void operator()(std::ostream& out)const {
	  out << "rankdir=LR;" << std::endl;
	  out << "graph [label=< <font color=\"black\"><b>" << this->m_self->m_application_name << "</b></font> >];" << std::endl;
	  out << "graph [overlap=false];" << std::endl;
	  out << "graph [ratio=0.5];" << std::endl;
	}
      };//end class Graph_property_label_writer

      
      //! \name Attributes
      //! @{

    public:

      Automaton_graph                                                   m_graph;

      bool                                                              m_already_parsed;

      std::map<Vertex, std::pair<Vertex, std::string> >                 m_duplicated_in_loop_modules;

    private: 

      //! Name of the application.
      std::string                                                       m_application_name;

      //! Tag checking that the current application does not run and shows only the help.
      bool                                                              m_is_help;  

      bool                                                              m_print_workflow;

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
      std::map<Vertex, std::string>                                     m_step_names;

      //! List of names of the different edges of the application.
      std::map<Edge, std::string>                                       m_edge_names;

      //! Each time the timer is started and stopped, the time is added to this list.
      std::map<Vertex, double>                                          m_times;

      std::set<Vertex>                                                  m_reports;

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
      inline void set_step_name(Vertex u, const std::string& name);

      //! Get the name of the ith step (starting at 1).
      inline std::string get_step_name(Vertex u)const;

    private:

      inline std::string get_option_names_list(Vertex u);

      template <class InputIterator>
      inline std::string get_option_names_list(InputIterator begin, InputIterator end);

      //! Starts a new step with the given name by starting the timer.
      inline void step_begin(Vertex u);

      //! Terminates the last step by stopping and reseting the timer.
      inline void step_end(Vertex u);

      //! @}
      //! \name Timers
      //! @{

    public:

      //! Start the timer and return the time from which it was started.
      inline double start_timer(Vertex u);

      //! Stop the timer and return the time from which it was stopped.
      inline double stop_timer(Vertex u);

      //! Return the number of times the reset operation was done on the timer.
      inline unsigned get_number_of_time_steps(void)const;

      //! Access to the time of the ith reset (starting at 1).
      inline const double& get_time(Vertex u)const;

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

      inline Vertex get_start_vertex(void)const;

      inline Vertex get_end_vertex(void)const;

      inline bool is_start_vertex(Vertex u)const
      {
	return u == this->get_start_vertex();
      }

      inline bool is_end_vertex(Vertex u)const
      {
	return u == this->get_end_vertex();
      }

      inline bool is_module_vertex(Vertex u)const
      {
	return this->m_graph[u].module != NULL;
      }

      inline Module_base& get_module(Vertex u)
      {
	assert(this->is_module_vertex(u));
	return *this->m_graph[u].module;
      }

      inline bool is_loader_vertex(Vertex u)const
      {
	return this->m_graph[u].loader != NULL;
      }

      inline Loader_base& get_loader(Vertex u)
      {
	assert(this->is_loader_vertex(u));
	return *this->m_graph[u].loader;
      }

      //! Registers a loader into the automaton: note that loaders are executed before the modules.
      template <class Loader>
      inline Vertex register_loader(void);

      //! Registers a loader into the automaton: note that loaders are executed before the modules.
      inline Vertex register_loader(Loader_base& loader);

      //! Registers a module with an input: note that modules are executed in a FIFO manner.
      template <class Module>
      inline Vertex register_module(void);

      //! Registers a module without any input: note that modules are executed in a FIFO manner.
      inline Vertex register_module(Module_base& module);

      //! Duplicate the module in another vertex: useful for avoiding duplication of the input options. 
      inline Vertex copy_module(Vertex u);
    
      Edge copy_edge_with_target(Edge e, Vertex target)
      {
	Edge f = boost::add_edge(boost::source(e, this->m_graph), target, this->m_graph).first;
	this->m_graph[f].is_next_module = this->m_graph[e].is_next_module;
	this->m_graph[f].join_modules = this->m_graph[e].join_modules;
	this->m_graph[f].join_loader_to_module = this->m_graph[e].join_loader_to_module;
	this->m_graph[f].loop_joint = this->m_graph[e].loop_joint;
	this->m_graph[f].is_target_duplicated_in_loop = this->m_graph[e].is_target_duplicated_in_loop;
	return f;
      }
    
      Edge copy_edge_with_source(Edge e, Vertex source)
      {
	Edge f = boost::add_edge(source, boost::target(e, this->m_graph), this->m_graph).first;
	this->m_graph[f].is_next_module = this->m_graph[e].is_next_module;
	this->m_graph[f].join_modules = this->m_graph[e].join_modules;
	this->m_graph[f].join_loader_to_module = this->m_graph[e].join_loader_to_module;
	this->m_graph[f].loop_joint = this->m_graph[e].loop_joint;
	this->m_graph[f].is_target_duplicated_in_loop = this->m_graph[e].is_target_duplicated_in_loop;
	return f;
      }

      //! Registers a module with an input: note that modules are executed in a FIFO manner.
      inline Edge join_modules(Vertex u, Vertex v, const Module_joint& join);

      //! Registers a module with an input: note that modules are executed in a FIFO manner.
      template <class ModuleLoopJoint>
      inline Edge join_modules_in_loop(Vertex u, Vertex v);

      //! Registers a module with an input: note that modules are executed in a FIFO manner.
      inline Edge join_loader_to_module(Vertex u, Vertex v, const Loader_joint& join);

      template <class ModuleLoopJoint>
      inline Edge join_loader_to_module_in_loop(Vertex u, Vertex v);

      inline bool is_loop_edge(Edge e)const
      {
	return this->m_graph[e].loop_joint != NULL;
      }

      inline void set_edge_name(Edge e, const std::string& name);

      inline std::string get_edge_name(Edge e)const;

      inline Edge set_start_module(Vertex u)
      {
	return boost::add_edge(this->get_start_vertex(), u, this->m_graph).first;
      }
      
      //The results of all modules connected to the end vertex are reported.
      inline Edge set_end_module(Vertex u)
      {
	this->set_to_be_reported(u);
	return boost::add_edge(u, this->get_end_vertex(), this->m_graph).first;
      }

      inline void init_loop(Edge e)
      {
	return this->m_graph[e].loop_joint->init();
      }

      inline bool is_within_a_loop(Edge e)
      {
	return this->m_graph[e].loop_joint != NULL && !this->m_graph[e].loop_joint->is_at_end();
      }

      inline void next_in_loop(Edge e)
      {
	assert(this->is_within_a_loop(e));
	this->m_graph[e].loop_joint->next();
      }

      inline void update_in_loop(Edge e, Vertex v)
      {
	assert(this->is_within_a_loop(e));
	this->m_graph[e].loop_joint->update(this->get_module(v));
      }

      //Customize the modules to be reported.
      inline void set_to_be_reported(Vertex u, bool b = true)
      {
	assert(this->is_module_vertex(u));
	if(b)
	  this->m_reports.insert(u);
	else
	  {
	    std::set<Vertex>::iterator find = this->m_reports.find(u);
	    if(find !=  this->m_reports.end())
	      this->m_reports.erase(find);
	  }
      }

      inline bool is_to_be_reported(Vertex u)const
      {
	if(this->m_duplicated_in_loop_modules.find(u) != this->m_duplicated_in_loop_modules.end())
	  u = this->m_duplicated_in_loop_modules.find(u)->second.first;

	return this->m_reports.find(u) != this->m_reports.end();
      }

      inline bool is_duplicated_in_loop(Vertex u)const
      {
	return this->m_duplicated_in_loop_modules.find(u) != this->m_duplicated_in_loop_modules.end();
      }

      inline Vertex get_original_vertex(Vertex u)const
      {
	if(this->is_duplicated_in_loop(u))
	  return this->m_duplicated_in_loop_modules.find(u)->second.first;
	else
	  return u;
      }

      inline std::string get_duplicated_vertex_name(Vertex u)const
      {
	if(this->is_duplicated_in_loop(u))
	  return this->m_duplicated_in_loop_modules.find(u)->second.second;
	else
	  return "";
      }

      inline void add_duplicated_module_in_loop(Vertex u, const std::string& name, Vertex duplicate)
      {
	Vertex v = this->get_original_vertex(u);
	std::string duplicate_name = this->get_duplicated_vertex_name(u) + name;
	this->m_duplicated_in_loop_modules.insert(std::make_pair(duplicate, std::make_pair(v, duplicate_name)));
      }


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

    Module_automaton::Module_automaton(const std::string& application_name)
      : m_application_name(application_name),
	m_log_file(NULL),
	m_default_output_prefix(""),
	m_output_directory("."),
	m_verbose(0),
	m_is_log(false),
	m_is_help(false),
	m_print_workflow(false),
	m_already_parsed(false)
    {
      this->make_start_vertex();
      this->make_end_vertex();
    }

    Module_automaton::~Module_automaton(void)
    {
      if(this->is_log())
	this->close_log();

      for(Automaton_graph_traits::vertex_iterator it = boost::vertices(this->m_graph).first; it != boost::vertices(this->m_graph).second; it++)
	this->m_graph[*it].clear();
      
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
	  for(Automaton_graph_traits::vertex_iterator
		it = boost::vertices(this->m_graph).first;  it != boost::vertices(this->m_graph).second; it++)
	    if(this->m_graph[*it].loader != NULL)
	      prefix += this->m_graph[*it].loader->get_output_prefix();
	    else if(this->m_graph[*it].module != NULL)
	      prefix += this->m_graph[*it].module->get_output_prefix();
	      
	  return prefix;
	}
    }

    const std::string& Module_automaton::get_output_directory(void)const
    {
      return this->m_output_directory;
    }

    double Module_automaton::start_timer(Vertex u)
    {
      double t = this->m_timer.time();
      this->m_timer.start();
      return t;
    }

    double Module_automaton::stop_timer(Vertex u)
    {
      this->m_timer.stop();

      u = this->get_original_vertex(u);

      if(this->m_times.find(u) == this->m_times.end())
	this->m_times.insert(std::make_pair(u, this->m_timer.time()));
      else
	this->m_times[u] += this->m_timer.time();
      return this->m_timer.time();
    }

    unsigned Module_automaton::get_number_of_time_steps(void)const
    {
      return this->m_times.size();
    }


    const double& Module_automaton::get_time(Vertex u)const
    {
      u = this->get_original_vertex(u);
      return this->m_times.find(u)->second;
    }

    double Module_automaton::get_total_time(void)const
    {
      double t = 0;
      for(Automaton_graph_traits::vertex_iterator it = boost::vertices(this->m_graph).first;
	  it != boost::vertices(this->m_graph).second; it++)
	if(!this->is_start_vertex(*it) && !this->is_end_vertex(*it) && !this->is_duplicated_in_loop(*it))
	  t += this->get_time(*it);
      return t;
    }
    void Module_automaton::print_time_summary(void)
    {
      this->log() << std::endl << "Times elapsed for computations (in seconds):" << std::endl;
      for(Automaton_graph_traits::vertex_iterator it = boost::vertices(this->m_graph).first;
	  it != boost::vertices(this->m_graph).second; it++)
	if(!this->is_start_vertex(*it) && !this->is_end_vertex(*it) && !this->is_duplicated_in_loop(*it))
	  this->log() << "-- " << this->get_step_name(*it) << ": " << this->get_time(*it) << std::endl;
      this->log() << "Total: " <<  this->get_total_time() << std::endl;
      
      
    }

    void Module_automaton::set_step_name(Vertex u, const std::string& name)
    {
      this->m_step_names[u] = name;
    }

    std::string Module_automaton::get_step_name(Vertex u)const
    {
      if(this->is_start_vertex(u))
	return "Start";
      else if(this->is_end_vertex(u))
	return "End";
      else 
	return this->m_step_names.find(this->get_original_vertex(u))->second + " " + this->get_duplicated_vertex_name(u);
    }

    template <class InputIterator>
    std::string Module_automaton::get_option_names_list(InputIterator begin, InputIterator end)
    {
      std::string option_names;
      for(InputIterator it = begin; it != end; it++)
	option_names += "--" + (*it)->long_name() + "<br align=\"left\"/>";

      return option_names;
    }

    std::string Module_automaton::get_option_names_list(Vertex u)
    {
      assert(!this->is_start_vertex(u) && !this->is_end_vertex(u));
      
      if(this->is_module_vertex(u) && this->get_module(u).get_options() != NULL)
	return this->get_option_names_list(this->get_module(u).get_options()->options().begin(),
					   this->get_module(u).get_options()->options().end());
      else if(this->is_loader_vertex(u) && this->get_loader(u).get_options() != NULL)
	return this->get_option_names_list(this->get_loader(u).get_options()->options().begin(),
					   this->get_loader(u).get_options()->options().end());
      else
	return "";
    }

    void Module_automaton::step_begin(Vertex u)
    {
      if(this->verbose() && !this->is_start_vertex(u) && !this->is_end_vertex(u))
	this->log() << "\x1b[31;1m" << this->get_step_name(u) << "\x1b[0m"<< std::endl;
      this->start_timer(u);
    }

    void Module_automaton::step_end(Vertex u)
    {
      this->stop_timer(u);
      // if(this->verbose() && !this->is_start_vertex(u) && !this->is_end_vertex(u))
      // 	this->log() << "\x1b[31mEnd step \x1b[1m" << this->get_step_name(u) << "\x1b[0m" << std::endl << std::endl;
    }

    bool Module_automaton::check_options(std::string& message)const
    {
      for(Automaton_graph_traits::vertex_iterator it = boost::vertices(this->m_graph).first;  it != boost::vertices(this->m_graph).second; it++)
	if(this->m_graph[*it].loader != NULL)
	  {
	    if(!this->m_graph[*it].loader->check_options(message))
	      return false;
	  }
	else if(this->m_graph[*it].module != NULL)
	  {
	    if(!this->m_graph[*it].module->check_options(message))
	      return false;
	  }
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
      boost::add_vertex(this->m_graph);
    }

    void Module_automaton::make_end_vertex(void)
    {
      boost::add_vertex(this->m_graph);
    }

    Module_automaton::Vertex Module_automaton::get_start_vertex(void)const
    {
      return *boost::vertices(this->m_graph).first;
    }

    Module_automaton::Vertex Module_automaton::get_end_vertex(void)const
    {
      return *(++boost::vertices(this->m_graph).first);
    }

    Module_automaton::Vertex Module_automaton::register_loader(Loader_base& loader)
    {
      Vertex u = boost::add_vertex(Vertex_property(&loader), this->m_graph);
      boost::add_edge(this->get_start_vertex(), u, this->m_graph);
      return u;
    }

    template <class Loader>
    Module_automaton::Vertex Module_automaton::register_loader(void)
    {
      Vertex u = boost::add_vertex(this->m_graph);
      this->m_graph[u].loader = new Loader();
      this->m_graph[u].is_internal = true;
      boost::add_edge(this->get_start_vertex(), u, this->m_graph);
      return u;
    }

    Module_automaton::Vertex Module_automaton::register_module(Module_base& module)
    {
      Vertex u = boost::add_vertex(Vertex_property(&module), this->m_graph);
      std::ostringstream oss;
      oss << "Step " << (this->m_step_names.size() + 1);
      this->set_step_name(u, oss.str());
      return u;
    }

    template <class Module>
    Module_automaton::Vertex Module_automaton::register_module(void)
    {
      Vertex u = boost::add_vertex(this->m_graph);
      std::ostringstream oss;
      oss << "Step " << (this->m_step_names.size() + 1);
      this->set_step_name(u, oss.str());
      this->m_graph[u].module = new Module();
      this->m_graph[u].is_internal = true;
      return u;
    }

    Module_automaton::Vertex Module_automaton::copy_module(Vertex u)
    {
      assert(this->is_module_vertex(u));
      
      Vertex v = boost::add_vertex(this->m_graph);
      std::ostringstream oss;
      oss << "Step " << (this->m_step_names.size() + 1);
      this->set_step_name(v, oss.str());
      this->m_graph[v].module = this->get_module(u).clone();
      this->m_graph[v].is_internal = true;
      return v;
    }

    Module_automaton::Edge Module_automaton::join_modules(Vertex u, Vertex v, const Module_joint& join)
    {
      return boost::add_edge(u, v, Edge_property(join), this->m_graph).first;
    }
    
    template <class ModuleLoopJoint>
    Module_automaton::Edge Module_automaton::join_modules_in_loop(Vertex u, Vertex v)
    {
      Edge e = boost::add_edge(u, v, this->m_graph).first;
      this->m_graph[e].loop_joint = new ModuleLoopJoint(this->get_module(u));
      this->m_graph[e].is_internal_loop_joint = true;
      return e;
    }

    Module_automaton::Edge Module_automaton::join_loader_to_module(Vertex u, Vertex v, const Loader_joint& join)
    {
      return boost::add_edge(u, v, Edge_property(join), this->m_graph).first;
    }

    template <class ModuleLoopJoint>
    Module_automaton::Edge Module_automaton::join_loader_to_module_in_loop(Vertex u, Vertex v)
    {
      Edge e = boost::add_edge(u, v, this->m_graph).first;
      this->m_graph[e].loop_joint = new ModuleLoopJoint(this->get_loader(u));
      this->m_graph[e].is_internal_loop_joint = true;
      return e;      
    }

    void Module_automaton::set_edge_name(Edge e, const std::string& name)
    {
      this->m_edge_names.insert(std::make_pair(e, name));
    }

    std::string Module_automaton::get_edge_name(Edge e)const
    {
      if(this->m_edge_names.find(e) == this->m_edge_names.end())
	return "";
      else
	return this->m_edge_names.find(e)->second;
    }

    void Module_automaton::run(bool verbose, std::ostream& out)
    {
      std::stack<Vertex> vertices;
      vertices.push(this->get_start_vertex());

      while(!vertices.empty())
	{
	  Vertex u = vertices.top();

	  if(this->is_module_vertex(u) && !this->get_module(u).is_runnable())
	    {
	      vertices.pop();
	      continue;
	    }

	  //First, run the loader / module in the vertex
	  this->step_begin(u);
	  if(this->is_loader_vertex(u))
	    {
	      this->log() << "\x1b[32m";
	      this->get_loader(u).load(verbose, out);
	      this->log() << "\x1b[0m";
	    }
	  else if(this->is_module_vertex(u))
	    {
	      this->get_module(u).run(verbose, out);
	      if(this->verbose())
		{
		  this->log() << std::endl << "\x1b[32;4m" << "Statistics\x1b[0m" << "\x1b[32m:"  << std::endl;
		  this->get_module(u).statistics(this->log());
		  this->log() << "\x1b[0m" << std::endl;
		}
	      if(this->is_to_be_reported(u))
		if(!this->is_duplicated_in_loop(u))
		  this->get_module(u).report(this->get_output_prefix());
		else
		  this->get_module(u).report(this->get_output_prefix() + "_" + this->get_duplicated_vertex_name(u));
	    

	      this->get_module(u).reset();
	    }
	  this->step_end(u);
	    
	  vertices.pop();

	  //Second, visit the out edges of the vertex, and push them in the stack.
	  for(Automaton_graph_traits::out_edge_iterator it = boost::out_edges(u, this->m_graph).first;
	      it != boost::out_edges(u, this->m_graph).second; it++)
	    {
	      Vertex v = boost::target(*it, this->m_graph);
	      if(!this->is_end_vertex(v))
		{

		  if(this->is_module_vertex(v))
		    if(!this->m_graph[*it].is_next_module(this->get_module(v)))
		      continue;

		  if(!this->is_loop_edge(*it)) 
		    {
		      if(this->is_module_vertex(u) && this->is_module_vertex(v))
			this->m_graph[*it].join_modules(this->get_module(u), this->get_module(v));
		      else if(this->is_loader_vertex(u) && this->is_module_vertex(v))
			this->m_graph[*it].join_loader_to_module(this->get_loader(u), this->get_module(v));

		      if(this->is_module_vertex(v) && this->get_module(v).is_runnable())
			vertices.push(v);
		      else if(this->is_loader_vertex(v))
			vertices.push(v);
		    }
		  else
		    {
		      if(!this->m_graph[*it].is_target_duplicated_in_loop)
			{
			  this->m_graph[*it].is_target_duplicated_in_loop = true;

			  this->init_loop(*it);
			  this->update_in_loop(*it, v);
			  this->next_in_loop(*it);
			  std::cout <<"poulpe " << v << std::endl;
			  if(this->get_module(v).is_runnable())
			    vertices.push(v);

			  while(this->is_within_a_loop(*it))
			    {
			      std::cout <<"poulpe duplicate" << std::endl;
			      Vertex duplicate = this->copy_module(v);
			      this->add_duplicated_module_in_loop(v, this->m_graph[*it].loop_joint->get_name(), duplicate);
			      for(Automaton_graph_traits::in_edge_iterator jt = boost::in_edges(v, this->m_graph).first;
				  jt != boost::in_edges(v, this->m_graph).second; jt++)
				this->copy_edge_with_target(*jt, duplicate);
			      for(Automaton_graph_traits::out_edge_iterator jt = boost::out_edges(v, this->m_graph).first;
				  jt != boost::out_edges(v, this->m_graph).second; jt++)
				this->copy_edge_with_source(*jt, duplicate);
			      this->next_in_loop(*it);
			    }
			}	
		      else
			{
			  std::cout <<"poulpe 2 " << std::endl;
			  this->update_in_loop(*it, v);
			  if(this->get_module(v).is_runnable())
			    vertices.push(v);
			}	      
		    }

		}
	    }
	}

      if(this->verbose())
	this->log() << "\x1b[31;1mEnd Run\x1b[0m" << std::endl;
    }

    void Module_automaton::make_default_options(void)
    { 

      Base::get_options() = new boost::program_options::options_description("General Options");
      Base::get_options()->add_options()
	("help,h",
	 boost::program_options::value<bool>(&this->m_is_help)->implicit_value(true)->default_value(false), 
	 "Print this help message")
	("workflow",
	 boost::program_options::value<bool>(&this->m_print_workflow)->default_value(false)->implicit_value(true), 
	 "Print the workflow of the application withotu any run")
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
      for(Automaton_graph_traits::vertex_iterator it = boost::vertices(this->m_graph).first; it != boost::vertices(this->m_graph).second; it++)
	if(this->m_graph[*it].loader != NULL && this->m_graph[*it].loader->get_options() != NULL)
	  if(Base::get_options() != NULL)
	    Base::get_options()->add(*this->m_graph[*it].loader->get_options());
	  else
	    {
	      Base::get_options() = new boost::program_options::options_description("Automaton");
	      Base::get_options()->add(*this->m_graph[*it].loader->get_options());
	    }
	else if(this->m_graph[*it].module != NULL && this->m_graph[*it].module->get_options() != NULL)
	  if(Base::get_options() != NULL)
	    Base::get_options()->add(*this->m_graph[*it].module->get_options());
	  else
	    {
	      Base::get_options() = new boost::program_options::options_description("Automaton");
	      Base::get_options()->add(*this->m_graph[*it].module->get_options());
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
      
      if(this->m_print_workflow)
	{
	  this->report(this->m_application_name + "_");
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
	  out << "\x1b[32;4mGeneral Statistics\x1b[0m\x1b[32m:"  << std::endl;
	  this->print_time_summary();
	  out  << "\x1b[0m" << std::endl;
	}
    }

    void Module_automaton::report(const std::string& prefix)
    {
      //report the graph in dot format
      std::ofstream out((prefix + "_workflow.dot").c_str());
      Vertex_property_label_writer vpw(this);
      Edge_property_label_writer epw(this);
      Graph_property_label_writer gpw(this);
      boost::write_graphviz(out, this->m_graph, vpw, epw, gpw);
      out.close();
    }

    void Module_automaton::run_application(void)
    {
      this->run(this->verbose(), this->log());
      if(this->verbose())
	this->statistics(this->log());
    }

  }//end namespace Modules

}//end namespace SBL


#endif
