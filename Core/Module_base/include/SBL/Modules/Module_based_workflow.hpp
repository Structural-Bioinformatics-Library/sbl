#ifndef _SBL_MODULES_MODULE_BASED_WORKFLOW_HPP_
#define _SBL_MODULES_MODULE_BASED_WORKFLOW_HPP_

/** \file Module_based_workflow.hpp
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

#ifndef _SBL_MODULES_MODULE_CONJUNCTION_HPP_
#include <SBL/Modules/Module_conjunction.hpp>
#endif

#ifndef _SBL_MODULES_MODULE_DISJUNCTION_HPP_
#include <SBL/Modules/Module_disjunction.hpp>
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

#ifndef _STL_DEQUE_
#define _STL_DEQUE_
#include <deque>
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

//Version numbers
#include "SBLConfig.h"

#include<boost/function.hpp>

namespace SBL
{

  namespace Modules
  {

    template <class Dummy> class T_Module_based_workflow;
    class Module_based_workflow;

    /**
       \addPackageInternalComponent{Module_base, 

       \class T_Module_based_workflow
       
       \brief Internal base for the workflow.
       }
    */
    template <class Dummy = void>
    class T_Module_based_workflow : public SBL::Modules::Module_base
    {

      //Types

    public:

      typedef T_Module_based_workflow<Dummy>                                    Self;

      typedef Module_base                                                       Base;

      //! Representation of the transformer from a module to another: it may be a function or a functor. 
      typedef boost::function2<void, Module_base&, Module_base&>                Module_transformer;

      //! Representation of the transformer from a loader to a module: it may be a function or a functor.
      typedef boost::function2<void, Loader_base&, Module_base&>                Loader_transformer;

      //! Function or functor returning a short name identifying a step of a loop
      typedef boost::function0<std::string>                                     Module_loop_name;

      //! Predicate type checking from the module at the source of an edge that the target module will be inspected.
      typedef boost::function1<bool, Module_base&>                              Is_next_from_module;

      //! Predicate type checking from the loader at the source of an edge that the target module will be inspected.
      typedef boost::function1<bool, Loader_base&>                              Is_next_from_loader;

      struct Module_loop_specifier;

      struct Loader_loop_specifier;

    private:

      template <class ModuleOrLoader1, class ModuleOrLoader2, bool IsConjunction, bool IsFirst>
      struct T_Set_loader_or_module;

      struct Is_next_from_module_default;

      struct Is_next_from_loader_default;

      //! Bundle property attached to a vertex principally containing a module, or a loader, or nothing (as Start and End vertices).
      struct Vertex_property
      {
	//! Check that the module or the loader was constructed in the workflow class.
	bool             is_internal;
	
	//! Module representation
	Module_base*     module;
	
	//! Loader representation
	Loader_base*     loader;

	//! If the vertex is incident to a loop edge, it is at the start of a loop.
	bool             is_at_start_of_loop;
	
	//! If the vertex is incident to a loop edge, this returns for each step of the loop an associated name.
	Module_loop_name module_loop_name;
	
	inline Vertex_property(void)
	: is_internal(false),
	  module(NULL),
	  loader(NULL),
	  is_at_start_of_loop(false),
	  module_loop_name()
	{
	}
	
	inline Vertex_property(Module_base* m)
	: is_internal(false),
	  module(m),
	  loader(NULL),
	  is_at_start_of_loop(false),
	  module_loop_name()
	{
	}
	
	inline Vertex_property(Loader_base* l)
	: is_internal(false),
	  module(NULL),
	  loader(l),
	  is_at_start_of_loop(false),
	  module_loop_name()
	{
	}
	
	inline void clear(void)
	{
	  if(this->is_internal)
	    {
	      if(module != NULL)
		delete module;
	      else if(loader == NULL)
		delete loader;
	    }
	  
	  module = NULL;
	  loader = NULL;
	}
	
      };//end struct Vertex_property;
      
      //! Bundled property attached to an edge principally containing the transformers from a module (or a loader) to another module.
      struct Edge_property
      {
	
	//! Predicate checking that the incident module will be inspected.
	Is_next_from_module  is_next_from_module;
	
	//! Predicate checking that the incident module will be inspected.
	Is_next_from_loader  is_next_from_loader;
	
	//! Transformer from the in module to the out module.
	Module_transformer    join_modules;
	
	//! Transformer from the in loader to the out module.
	Loader_transformer    join_loader_to_module;
	
	Module_loop_specifier* module_loop_specifier;
	
	Loader_loop_specifier* loader_loop_specifier;

	//! Tag checking that this edge is a loop edge.
	bool            is_loop_edge;
	
	//! Tag checking that this edge is a loop edge.
	bool            is_conditional_edge;
	
	inline Edge_property(const Is_next_from_module& next, const Module_transformer& join)
	  : is_next_from_module(next),
	    is_next_from_loader(Is_next_from_loader_default()),
	    join_modules(join),
	    join_loader_to_module(),
	    module_loop_specifier(NULL),
	    loader_loop_specifier(NULL),
	    is_loop_edge(false),
	    is_conditional_edge(false)
	{
	}
	
	inline Edge_property(const Is_next_from_loader& next, const Loader_transformer& join)
	  : is_next_from_module(Is_next_from_module_default()),
	    is_next_from_loader(next),
	    join_modules(),
	    join_loader_to_module(join),
	    module_loop_specifier(NULL),
	    loader_loop_specifier(NULL),
	    is_loop_edge(false),
	    is_conditional_edge(false)
	{
	}
	
	inline Edge_property(const Module_transformer& join)
	: is_next_from_module(Is_next_from_module_default()),
	  is_next_from_loader(Is_next_from_loader_default()),
	  join_modules(join),
	  join_loader_to_module(),
	  module_loop_specifier(NULL),
	  loader_loop_specifier(NULL),
	  is_loop_edge(false),
	  is_conditional_edge(false)
	{
	}
	
	inline Edge_property(const Loader_transformer& join)
	: is_next_from_module(Is_next_from_module_default()),
	  is_next_from_loader(Is_next_from_loader_default()),
	  join_modules(),
	  join_loader_to_module(join),
	  module_loop_specifier(NULL),
	  loader_loop_specifier(NULL),
	  is_loop_edge(false),
	  is_conditional_edge(false)
	{
	}
	
	inline Edge_property(void)
	: is_next_from_module(Is_next_from_module_default()),
	  is_next_from_loader(Is_next_from_loader_default()),
	  join_modules(),
	  join_loader_to_module(),
	  module_loop_specifier(NULL),
	  loader_loop_specifier(NULL),
	  is_loop_edge(false),
	  is_conditional_edge(false)
	{
	}

	inline bool is_next(Module_base& module)const
	{
	  return this->is_next_from_module(module);
	}

	inline bool is_next(Loader_base& loader)const
	{
	  return this->is_next_from_loader(loader);
	}

	inline void clear(void)
	{
	  if(!is_next_from_module.empty())
	    is_next_from_module.clear();
	  if(!is_next_from_loader.empty())
	    is_next_from_loader.clear();
	}
		
      };//end struct Edge_property
      
      //! Representation of the workflow as a directed graph.
      typedef boost::adjacency_list<boost::vecS, boost::vecS,
				    boost::bidirectionalS,
				    Vertex_property, Edge_property>             Workflow_graph;

      typedef boost::graph_traits<Workflow_graph>                               Workflow_graph_traits;

    public:

      //! Representation of a verttex in the workflow that could be a module, a loader, or the Start or End vertices.
      typedef typename Workflow_graph_traits::vertex_descriptor                 Vertex;

      //! Representation of the flow of information in the workflow.
      typedef typename Workflow_graph_traits::edge_descriptor                   Edge;

    private:

      typedef std::pair<std::string, std::pair<Vertex, unsigned> >
      Loop_name_with_vertex_stack_depth;
    
      struct Vertex_property_label_writer;
      
      struct Edge_property_label_writer;

      struct Graph_property_label_writer;

      //! \name Attributes
      //! @{

    private:

      //! The workflow itself
      Workflow_graph                                                   m_graph;

      //! Name of the application.
      std::string                                                       m_application_name;

      //! Check that command line options were already parsed.
      bool                                                              m_already_parsed;

      //! Tag checking that the current application does not run and shows only the help.
      bool                                                              m_is_help;  

      //! Helper of the application
      std::string                                                       m_helper;  

      //! Tag checking that we print the workflow in a .dot file format
      bool                                                              m_print_workflow;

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

      std::vector<unsigned>                                             m_loop_levels;

      std::vector<std::vector<std::string> >                            m_loop_names;

      boost::program_options::options_description*                      m_optional_modules_description;

      std::map<Vertex, bool>                                            m_optional_modules_tags;

      bool                                                              m_is_colored_log;

      //! @}
      //! \name Constructors
      //! @{

    public:

      //! Initialize this application with a name.
      inline T_Module_based_workflow<Dummy>(const std::string& application_name);

      //! Clear this application and close the log.
      inline ~T_Module_based_workflow<Dummy>(void);


      //! @}
      //! \name Mandatory Requirements
      //! @{

    public:

      inline std::string get_name(void)const;

      inline void run(bool verbose, std::ostream& out);

      inline bool is_runnable(void)const;

      inline void statistics(std::ostream& out);

      inline Self* clone(void)const;

      //! @}
      //! \name Optional Requirements
      //! @{

    public:

      inline bool check_options(std::string& message)const;

      inline std::string get_output_prefix(void)const;

      inline void report(const std::string& prefix);

      //! @}
      //! \name Based Options
      //! @{

    private:

      //! Check that the current application does not run and shows only the help.
      inline bool is_help(void)const;

      //! Get the helper of the application.
      inline std::string get_helper(void)const;

      //! Check that the standard output is print in a file.
      inline bool is_log(void)const;

      //! Open the file that will contain the standard output, if any.
      inline void open_log(void);

      //! Close the file that will contain the standard output, if any.
      inline void close_log(void);

      //! Check that the output prefix is implicit and is automatically deduced from the input options.
      inline bool is_implicit_output_prefix(void)const;

      //! Set this output prefix to the prefix passed as argument.
      inline void set_output_prefix(const std::string& prefix);

      //! Add to the end of this output prefix the prefix passed as argument.
      inline void add_output_prefix(const std::string& prefix);

      //! Access to the directory that contains all the output files.
      inline const std::string& get_output_directory(void)const;

      inline void make_default_options(void);

      inline void make_options(void);

    public:

      //! Set the helper of the application.
      inline void add_helper(const std::string& helper);

      //! Stream for the standard output, that can be either the shell or a file.
      inline std::ostream& log(void);

      //! Return the verbosity level.
      inline unsigned verbose(void)const;

      //! @}
      //! \name Step Management
      //! @{

    private:

      //! Add the name of the last step recorded.
      inline void set_step_name(Vertex u, const std::string& name);

      //! Get the name of the ith step (starting at 1).
      inline std::string get_step_name(Vertex u)const;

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

    private:

      //! Start the timer and return the time from which it was started.
      inline double start_timer(Vertex u);

      //! Stop the timer and return the time from which it was stopped.
      inline void stop_timer(Vertex u);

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
      
      inline Vertex get_start_vertex(void)const;
      
      inline Vertex get_end_vertex(void)const;
      
      inline bool is_start_vertex(Vertex u)const;
      
      inline bool is_end_vertex(Vertex u)const;

      inline bool is_module_vertex(Vertex u)const;

      inline bool is_logical_module_vertex(Vertex u)const;
      
      inline bool is_loader_vertex(Vertex u)const;

      inline void set_to_be_reported(Vertex u, bool b = true);

      inline bool is_to_be_reported(Vertex u)const;

    public:

      inline Module_base& get_module(Vertex u);

      inline Loader_base& get_loader(Vertex u);

      //! Registers a loader into the automaton: note that loaders are executed before the modules.
      template <class Loader>
      inline Vertex register_loader(const std::string& name = "");

      //! Registers a loader into the automaton: note that loaders are executed before the modules.
      inline Vertex register_loader(Loader_base& loader, const std::string& name = "");

      //! Registers a module with an input: note that modules are executed in a FIFO manner.
      template <class Module>
      inline Vertex register_module(const std::string& name = "");

      //! Registers a module without any input: note that modules are executed in a FIFO manner.
      inline Vertex register_module(Module_base& module, const std::string& name = "");

      //! Registers a module with an input: note that modules are executed in a FIFO manner.
      inline void make_optional_module(Vertex u, const std::string& option_name, const std::string& option_helper);

      //! Duplicate the module in another vertex: useful for avoiding duplication of the input options. 
      inline Vertex copy_module(Vertex u, const std::string& name = "");

      //! Make a module that is the conjunction of the two input modules / loaders.
      template <class ModuleOrLoader1, class ModuleOrLoader2>
      inline Vertex make_conjunction(Vertex u, Vertex v);

      //! Make a module that is the disjunction of the two input modules / loaders.
      template <class ModuleOrLoader1, class ModuleOrLoader2>
      inline Vertex make_disjunction(Vertex u, Vertex v);

      //! @}
      //! \name Flows
      //! @{

    private:

      inline bool is_at_start_of_loop(Vertex u)const;

      inline bool is_conditional_edge(Edge e)const;

      inline bool is_loop_edge(Edge e)const;

      inline void set_edge_name(Edge e, const std::string& name);

      inline std::string get_edge_name(Edge e)const;

    public:

      inline void set_start_module(Vertex u);
      
      //The results of all modules connected to the end vertex are reported.
      inline void set_end_module(Vertex u);
    
      template <class Transformer>
      inline void make_module_flow(Vertex u, Vertex v, const Transformer& join, const std::string& name = "");
    
      template <class Transformer>
      inline void make_loader_flow(Vertex u, Vertex v, const Transformer& join, const std::string& name = "");
    
      template <class ConditionalTransformer>
      inline void make_module_conditional_flow(Vertex init, Vertex u, const ConditionalTransformer& join, const std::string& name = "");
    
      template <class ConditionalTransformer>
      inline void make_loader_conditional_flow(Vertex init, Vertex u, const ConditionalTransformer& join, const std::string& name = "");
    
      template <class LoopTransformer>
      inline void make_module_loop_flow(Vertex init, Vertex u, const LoopTransformer& join, const std::string& name = "");
    
      template <class LoopTransformer>
      inline void make_loader_loop_flow(Vertex init, Vertex u, const LoopTransformer& join, const std::string& name = "");

      //! @}
      //! \name Running the workflow
      //! @{

    private:

      inline void run_loader(Vertex u, bool verbose, std::ostream& out);

      inline void run_module(Vertex u, bool verbose, std::ostream& out);

      inline void run_vertex(Vertex u, bool verbose, std::ostream& out);

      inline void update_stack(Edge e, std::deque<Vertex>& vertices);

      inline void finalize_run(bool verbose, std::ostream& out);

      inline void update_stack_from_source(Vertex u, std::deque<Vertex>& vertices);

      //adds the target to the stack if it is possible to set up all
      //its input from the in edges. Used in a loop for pushing again the input module.
      inline void update_loop(Vertex u, std::deque<Vertex>& vertices);

      //! Goes through the graph and compute the loop level of each vertex, i.e the number of loops the vertex is.
      inline void compute_loop_levels(void);

      //! Checks that the workflow is connected from start to end vertex
      inline bool is_connected_workflow(unsigned& n)const;

      //! Checks that theloaders are only incident to the start vertex
      inline bool is_connected_loaders_to_start_vertex(Vertex& v)const;

      //! Checks that each module that is the start of a loop is the start of one loop
      inline bool is_start_of_atmost_1_loop(Vertex& v)const;

    public:

      inline bool is_valid_workflow(bool verbose, std::ostream& out)const;

      //! Parses the command line options and store the values of the options: the check_options method is called for all loaders and all modules.
      inline void parse_command_line(int argc, char *argv[]);

      //! Runs the application by pushing into the stack the Start vertex.
      inline void start(void);

      //! @}
  
    };//end class T_Module_based_workflow

    /**
       \addPackageComponent{Module_base, Module_based_workflow,

       Representaiont of the workflow of an application enriched with default options,

       It provides the following functionnality:

       \li a prefix for the output files (that can be imposed or deduced automatically from the options)\,

       \li a directory where to create the output files\,
       
       \li a log system allowing to put the log on the standard output or in a log file\,
       
       \li a help system allowing to interrupt the application by providing the list of options\,
       
       \li a verbose system allowing to switch between two modes of verbosity levels\,
       
       \li a timer system allowing to compute the time spent in a routine and to deduce the total spent time.

       }
    */
    class Module_based_workflow : public T_Module_based_workflow<>
    {

    public:

      typedef T_Module_based_workflow<> Base;

      //! Initialize this application with a name.
      inline Module_based_workflow(const std::string& application_name = "no-application-name")
	: Base(application_name)
      {
      }      
      
    };//end class Module_based_workflow;

    //Implementation

    //! Helper class for implementing a loop in the workflow with source a module
    template <class Dummy>
    struct T_Module_based_workflow<Dummy>::Module_loop_specifier
    {

    private:

      bool m_is_initialized;

    public:

      inline Module_loop_specifier(void)
	: m_is_initialized(false)
      {
      }

      inline bool is_initialized(void)const{return this->m_is_initialized;}

      virtual std::string name(void)const = 0;

      virtual bool is_continuing(Module_base&)const = 0;

      virtual void initialize(Module_base&) = 0;

      virtual void update_value(void) {}

      virtual void update_module(Module_base&, Module_base&) = 0;

      virtual void increment(Module_base&) = 0;

      virtual void finalize(Module_base&) {};

      inline std::string operator()(void)const
      {
	return this->name();
      }

      inline bool operator()(Module_base& module)const
      {
	return !this->m_is_initialized || this->is_continuing(module);
      }

      inline void operator()(Module_base& module_in, Module_base& module_out)
      {
	if(!this->m_is_initialized)
	  {
	    this->initialize(module_in);
	    this->m_is_initialized = true;
	  }
	this->update_value();
	this->update_module(module_in, module_out);
	this->increment(module_in);
	if(!this->is_continuing(module_in))
	  {
	    this->finalize(module_in);
	    this->m_is_initialized = false;
	  }
      }

    };//end Module_loop_specifier

    //! Helper class for implementing a loop in the workflow with source a module
    template <class Dummy>
    struct T_Module_based_workflow<Dummy>::Loader_loop_specifier
    {

    private:

      bool m_is_initialized;

    public:

      inline Loader_loop_specifier(void)
	: m_is_initialized(false)
      {
      }

      inline bool is_initialized(void)const{return this->m_is_initialized;}

      virtual std::string name(void)const = 0;

      virtual bool is_continuing(Loader_base&)const = 0;

      virtual void initialize(Loader_base&) = 0;

      virtual void update_value(void) {}

      virtual void update_module(Loader_base&, Module_base&) = 0;

      virtual void increment(Loader_base&) = 0;

      virtual void finalize(Module_base&) {};

      inline std::string operator()(void)const
      {
	return this->name();
      }

      inline bool operator()(Loader_base& loader)const
      {
	return !this->m_is_initialized || this->is_continuing(loader);
      }

      inline void operator()(Loader_base& module_in, Module_base& module_out)
      {
	if(!this->m_is_initialized)
	  {
	    this->initialize(module_in);
	    this->m_is_initialized = true;
	  }
	this->update_value();
	this->update_module(module_in, module_out);
	this->increment(module_in);
	if(!this->is_continuing(module_in))
	  {
	    this->finalize(module_in);
	    this->m_is_initialized = false;
	  }
      }

    };//end Loader_loop_specifier

    //! Set the input loader or module of a conjunction or disjunction module.
    template <class Dummy>
    template <class ModuleOrLoader1, class ModuleOrLoader2, bool IsConjunction, bool IsFirst>
    struct T_Module_based_workflow<Dummy>::T_Set_loader_or_module
    {
      inline void operator()(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)const
      {
	if(IsFirst)
	  {
	    ModuleOrLoader1* module_1 = dynamic_cast<ModuleOrLoader1*>(&module_in);
	    assert(module_1 != NULL);
	    if(IsConjunction)
	      ((SBL::Modules::T_Module_conjunction<ModuleOrLoader1, ModuleOrLoader2>&)module_out).get_conjunction_1() = module_1;
	    else
	      ((SBL::Modules::T_Module_disjunction<ModuleOrLoader1, ModuleOrLoader2>&)module_out).get_disjunction_1() = module_1;
	  }
	else
	  {
	    ModuleOrLoader2* module_2 = dynamic_cast<ModuleOrLoader2*>(&module_in);
	    assert(module_2 != NULL);
	    if(IsConjunction)
	      ((SBL::Modules::T_Module_conjunction<ModuleOrLoader1, ModuleOrLoader2>&)module_out).get_conjunction_2() = module_2;
	    else
	      ((SBL::Modules::T_Module_disjunction<ModuleOrLoader1, ModuleOrLoader2>&)module_out).get_disjunction_2() = module_2;
	  }
      }

      inline void operator()(SBL::Modules::Loader_base& loader_in, SBL::Modules::Module_base& module_out)const
      {
	if(IsFirst)
	  {
	    ModuleOrLoader1* loader_1 = dynamic_cast<ModuleOrLoader1*>(&loader_in);
	    assert(loader_1 != NULL);
	    if(IsConjunction)
	      ((SBL::Modules::T_Module_conjunction<ModuleOrLoader1, ModuleOrLoader2>&)module_out).get_conjunction_1() = loader_1;
	    else
	      ((SBL::Modules::T_Module_disjunction<ModuleOrLoader1, ModuleOrLoader2>&)module_out).get_disjunction_1() = loader_1;
	  }
	else
	  {
	    ModuleOrLoader2* loader_2 = dynamic_cast<ModuleOrLoader2*>(&loader_in);
	    assert(loader_2 != NULL);
	    if(IsConjunction)
	      ((SBL::Modules::T_Module_conjunction<ModuleOrLoader1, ModuleOrLoader2>&)module_out).get_conjunction_2() = loader_2;
	    else
	      ((SBL::Modules::T_Module_disjunction<ModuleOrLoader1, ModuleOrLoader2>&)module_out).get_disjunction_2() = loader_2;
	  }
      }
    };//end struct T_Set_loader_or_module

    //! Default predicate returning always true.
    template <class Dummy>
    struct T_Module_based_workflow<Dummy>::Is_next_from_module_default
    {
      inline bool operator()(Module_base&)const
      {
	return true;
      }
    };//end struct Is_next_from_module_default

    //! Default predicate returning always true.
    template <class Dummy>
    struct T_Module_based_workflow<Dummy>::Is_next_from_loader_default
    {
      inline bool operator()(Loader_base&)const
      {
	return true;
      }
    };//end struct Is_next_from_loader_default
      
    //! Writer of properties of a vertex of the graph in .dot format
    template <class Dummy>
    struct T_Module_based_workflow<Dummy>::Vertex_property_label_writer
    {
      Self* m_self;
      
    public:
      
      inline Vertex_property_label_writer(Self* self)
	: m_self(self)
      {
      }
      inline void operator()(std::ostream& out, const Vertex& v)const {
	
	out << "[fontsize=10, label=< <font color=\"black\"><b>" << this->m_self->get_step_name(v) << "</b></font>";	  
	if(this->m_self->is_start_vertex(v))
	  {
	    if(this->m_self->m_optional_modules_description != NULL)
	      out << "<br/><font color=\"black\">" << this->m_self->get_option_names_list(this->m_self->m_optional_modules_description->options().begin(),
											  this->m_self->m_optional_modules_description->options().end()) << "</font> ";
	    out <<  ">, shape=diamond, fillcolor=gray, style=filled]"; 
	  }

	else if(this->m_self->is_end_vertex(v))
	  out <<  ">, shape=diamond, fillcolor=gray, style=filled]"; 

	else if(this->m_self->is_loader_vertex(v))
	  {  
	    if(this->m_self->get_option_names_list(v).compare("") != 0)
	      out << "<br/><font color=\"black\">" << this->m_self->get_option_names_list(v) << "</font> ";
	    
	    out << ">, shape=rectangle, URL=\"\\ref " << this->m_self->get_loader(v).get_name() << "\"]";	
	  }

	else if(this->m_self->is_logical_module_vertex(v))
	  out <<  ">, shape=triangle, fillcolor=gray, style=filled]";

	else if(this->m_self->is_module_vertex(v))
	  {
	    if(this->m_self->get_module(v).get_options() != NULL && this->m_self->get_option_names_list(v).compare("") != 0)
	      out << "<br/><font color=\"black\">" << this->m_self->get_option_names_list(v)  << "</font> ";
	    out << ">";
	    if(this->m_self->m_optional_modules_tags.find(v) != this->m_self->m_optional_modules_tags.end())
	      out << ", style=\"dashed\"";
	    out << ", URL=\"\\ref " << this->m_self->get_module(v).get_name() << "\"]";	
	  }
	else
	  assert(false);
      }
    };//end class Vertex_property_label_writer
      
    //! Writer of properties of an edge of the graph in .dot format
    template <class Dummy>
    struct T_Module_based_workflow<Dummy>::Edge_property_label_writer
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
	    if(!this->m_self->get_edge_name(e).empty())
	      {
		if(this->m_self->is_loop_edge(e))
		  out << "[fontsize=10, label=\"" << this->m_self->get_edge_name(e) << "\", color=\"#000000:#333333:#666666:#999999\"]";
		else if(this->m_self->is_conditional_edge(e))
		  out << "[fontsize=10, label=\"" << this->m_self->get_edge_name(e) << "\", style=\"dashed\"]";
		else
		  out << "[fontsize=10, label=\"" << this->m_self->get_edge_name(e) << "\"]";
	      }
		  
	  }
      }
    };//end class Edge_property_label_writer

    //! Writer of properties of the graph in .dot format
    template <class Dummy>
    struct T_Module_based_workflow<Dummy>::Graph_property_label_writer
    {
      Self* m_self;
	
    public:
	
      inline Graph_property_label_writer(Self* self)
	: m_self(self)
      {
      }
      inline void operator()(std::ostream& out)const {
	out << "rankdir=LR;" << std::endl;
	out << "graph [label=< <font color=\"black\"><b>" << this->m_self->m_application_name << ": Workflow</b></font> >];" << std::endl;
	out << "graph [overlap=false];" << std::endl;
	out << "graph [ratio=0.5];" << std::endl;
      }
    };//end class Graph_property_label_writer


    template <class Dummy>
    T_Module_based_workflow<Dummy>::T_Module_based_workflow(const std::string& application_name)
      : m_application_name(application_name),
	m_already_parsed(false),
	m_is_help(false),
	m_print_workflow(false),
	m_verbose(0),
	m_is_log(false),
	m_log_file(NULL),
	m_default_output_prefix(""),
	m_output_directory("."),
	m_optional_modules_description(NULL),
	m_is_colored_log(false)

    {
      this->make_start_vertex();
      this->make_end_vertex();
    }

    template <class Dummy>
    T_Module_based_workflow<Dummy>::~T_Module_based_workflow(void)
    {
      if(this->is_log())
	this->close_log();

      for(typename Workflow_graph_traits::vertex_iterator 
	    it = boost::vertices(this->m_graph).first; it != boost::vertices(this->m_graph).second; it++)
	this->m_graph[*it].clear();

      for(typename Workflow_graph_traits::edge_iterator 
	    it = boost::edges(this->m_graph).first; it != boost::edges(this->m_graph).second; it++)
	this->m_graph[*it].clear();

      if(this->m_optional_modules_description != NULL)
	delete this->m_optional_modules_description;
     
    }

    template <class Dummy>
    std::string  T_Module_based_workflow<Dummy>::get_name(void)const
    {
      return "T_Module_based_workflow";
    }

    // template <class Dummy>
    // void T_Module_based_workflow<Dummy>::run(bool verbose, std::ostream& out)
    // {
    //   //Init the stack
    //   std::deque<Vertex> vertices;
    //   vertices.push_back(this->get_start_vertex());
    //   unsigned num_not_runnable = 0;
      
    //   //While the stack is not empty
    //   while(!vertices.empty() && vertices.size() != num_not_runnable)
    // 	{
    // 	  Vertex u = vertices.back();

    // 	  //not runnable modules, how to update the stack ???


    // 	  //1) we tag the edges that were visited after a run. 

    // 	  //2) If the module was run, we untag the incident edges to
    // 	  //this module.

    // 	  //3) If a module is not runnable, we have to backtrack the
    // 	  //necessary modules for updating its input.
    // 	  if(this->is_module_vertex(u) && !this->get_module(u).is_runnable())
    // 	    {
    // 	      std::cout << this->get_module(u).get_name() << std::endl;
    // 	      //if at start of a loop but not runnable, we first
    // 	      //update the loop until it is runnable or we reach the
    // 	      //end of the loop. If we reached the end of the loop, we
    // 	      //add it as not runnable.
    // 	      if(this->is_at_start_of_loop(u))
    // 		{
    // 		  std::cout << "before: " << vertices.size() << std::endl;
    // 		  vertices.pop_front();
    // 		  this->update_loop(u, vertices);
    // 		  std::cout << "after: " << vertices.size() << std::endl;
    // 		}
    // 	      else
    // 		{
    // 		  num_not_runnable++;
    // 		  Vertex v = vertices.front();
    // 		  vertices.push_back(vertices.front());
    // 		  vertices.pop_front();
    // 		}
    // 	      continue;
    // 	    }
	    
    // 	  num_not_runnable = 0;
    // 	  vertices.pop_back(); 

    // 	  //update the name of the loop if any
    // 	  if(this->is_at_start_of_loop(u))
    // 	    this->m_loop_names[u].back() = this->m_graph[u].module_loop_name();

    // 	  //run the loader / module in the vertex, dump statistics, and report if necessary
    // 	  this->step_begin(u);
    // 	  if(this->is_loader_vertex(u))
    // 	    {
    // 	      if(verbose)
    // 		{
    // 		  if(this->m_is_colored_log)
    // 		    this->log() << "\x1b[32;4m";
    // 		  this->log() << "Statistics";
    // 		  if(this->m_is_colored_log)
    // 		    this->log() << "\x1b[0m" << "\x1b[32m";
    // 		  this->log() << ":"  << std::endl;
		  
    // 		}
    // 	      this->get_loader(u).load(verbose, out);
    // 	      if(verbose)
    // 		{
    // 		  if(this->m_is_colored_log)
    // 		    this->log() << "\x1b[0m";
    // 		  this->log() << std::endl;
    // 		}
    // 	    }
    // 	  else if(this->is_module_vertex(u))
    // 	    {
    // 	      this->get_module(u).run(verbose, out);
    // 	      if(!this->is_logical_module_vertex(u) && this->verbose())
    // 		{
    // 		  if(this->m_is_colored_log)
    // 		    this->log() << "\x1b[32;4m";
    // 		  this->log() << "Statistics";
    // 		  if(this->m_is_colored_log)
    // 		    this->log() << "\x1b[0m" << "\x1b[32m";
    // 		  this->log() << ":"  << std::endl;
    // 		  this->get_module(u).statistics(this->log());
    // 		  if(this->m_is_colored_log)
    // 		    this->log() << "\x1b[0m";
    // 		  this->log() << std::endl;
    // 		}
    // 	      if(!this->is_logical_module_vertex(u) && this->is_to_be_reported(u))
    // 		{
    // 		  if(this->verbose())
    // 		    {
    // 		      if(this->m_is_colored_log)
    // 			this->log() << "\x1b[34m";
    // 		      this->log() << "Report";
    // 		      if(this->m_is_colored_log)
    // 			this->log() << "\x1b[0m" << "\x1b[0m";
    // 		      this->log() << "..."  << std::endl << std::endl;
    // 		    }
    // 		  std::string loop_names_conc = "";
    // 		  if(!this->m_loop_names[u].empty())
    // 		    loop_names_conc = this->m_loop_names[u][0] + "_";
    // 		  for(unsigned i = 1; i < this->m_loop_names[u].size(); i++)
    // 		    loop_names_conc += this->m_loop_names[u][i] + "_";
    // 		  this->get_module(u).report(this->get_output_prefix() + loop_names_conc);
    // 		}
		
    // 	    }
    // 	  this->step_end(u);
	  
    // 	  //if the top vertex is the start of a loop, update the loop
    // 	  //(i.e update the input of the vertex, and if the loop is
    // 	  //not terminated, repush the vertex on the stack)
    // 	  if(this->is_at_start_of_loop(u))
    // 	    this->update_loop(u, vertices);
	    
    // 	  //push on the stack all runnable vertices adjacent to the top vertex
    // 	  this->update_stack_from_source(u, vertices);

    // 	}//end while stack is not empty

    //   if(this->verbose())
    // 	{
    // 	  if(this->m_is_colored_log)
    // 	    this->log() << "\x1b[31;1m";
    // 	  this->log() << "End Run";
    // 	  if(this->m_is_colored_log)
    // 	    this->log() << "\x1b[0m";
    // 	  this->log() << std::endl << std::endl;
    // 	  if(num_not_runnable > 0)
    // 	    {
    // 	      if(this->m_is_colored_log)
    // 		this->log() << "\x1b[31;1m";
    // 	      this->log() << "Warning: " << num_not_runnable << " step(s) were not runnable";
    // 	      if(this->m_is_colored_log)
    // 		this->log() << "\x1b[0m";
    // 	      this->log() << std::endl << std::endl;
    // 	    }
    // 	}
    // }

    template <class Dummy>
    void T_Module_based_workflow<Dummy>::run_loader(Vertex u, bool verbose, std::ostream& out)
    {
      assert(this->is_loader_vertex(u) && this->get_loader(u).is_runnable());
	
      if(verbose)
	{
	  if(this->m_is_colored_log)
	    out << "\x1b[32;4m";
	  out << "Statistics";
	  if(this->m_is_colored_log)
	    out << "\x1b[0m" << "\x1b[32m";
	  out << ":"  << std::endl;
	}
      this->get_loader(u).load(verbose, out);
      if(verbose)
	{
	  if(this->m_is_colored_log)
	    out << "\x1b[0m";
	  out << std::endl;
	}
    }

    template <class Dummy>
    void T_Module_based_workflow<Dummy>::run_module(Vertex u, bool verbose, std::ostream& out)
    {
      assert(this->is_module_vertex(u) && this->get_module(u).is_runnable());

      this->get_module(u).run(verbose, out);
      if(!this->is_logical_module_vertex(u) && verbose)
	{
	  if(this->m_is_colored_log)
	    out << "\x1b[32;4m";
	  out << "Statistics";
	  if(this->m_is_colored_log)
	    out << "\x1b[0m" << "\x1b[32m";
	  out << ":"  << std::endl;
	  this->get_module(u).statistics(out);
	  if(this->m_is_colored_log)
	    out << "\x1b[0m";
	  out << std::endl;
	}
      if(!this->is_logical_module_vertex(u) && this->is_to_be_reported(u))
	{
	  if(verbose)
	    {
	      if(this->m_is_colored_log)
		out << "\x1b[34m";
	      out << "Report";
	      if(this->m_is_colored_log)
		out << "\x1b[0m" << "\x1b[0m";
	      out << "..."  << std::endl << std::endl;
	    }
	  std::string loop_names_conc = "";
	  if(!this->m_loop_names[u].empty())
	    loop_names_conc = this->m_loop_names[u][0] + "_";
	  for(unsigned i = 1; i < this->m_loop_names[u].size(); i++)
	    loop_names_conc += this->m_loop_names[u][i] + "_";
	  this->get_module(u).report(this->get_output_prefix() + loop_names_conc);
	}
    }

    template <class Dummy>
    void T_Module_based_workflow<Dummy>::run_vertex(Vertex u, bool verbose, std::ostream& out)
    {
       //update the name of the loop if any
      if(this->is_at_start_of_loop(u))
	this->m_loop_names[u].back() = this->m_graph[u].module_loop_name();

      //run the loader / module in the vertex, dump statistics, and report if necessary
      this->step_begin(u);
      if(this->is_loader_vertex(u))
	this->run_loader(u, verbose, out);
      else
	this->run_module(u, verbose, out);
      this->step_end(u);

    }

    template <class Dummy>
    void T_Module_based_workflow<Dummy>::update_stack(Edge e, std::deque<Vertex>& vertices)
    {
      Vertex u = boost::source(e, this->m_graph);
      Vertex v = boost::target(e, this->m_graph);

      //a loader is always runnable, push it directly. note that in
      //this case, u is necessarily the start vertex.
      if(this->is_loader_vertex(v))
	{
	  assert(this->is_start_vertex(u));
	  vertices.push_back(v);
	  return;
	}

      //If u is at that start of a loop, it has only one incident edge
      //that is the loop edge. The loop has already started (since u
      //was in the stack): if the loop is not ended (i.e it is
      //initialized), we update the input of u and push again u in the
      //stack if it is runnable. If it is not runnable, we iterate
      //over the loop until we reach the end of the loop or u is
      //runnable.
      if(this->is_at_start_of_loop(u))
	{
	  assert(boost::in_degree(u, this->m_graph) == 1);
	  assert(this->is_loop_edge(*boost::in_edges(u, this->m_graph).first));
	  Edge f = *boost::in_edges(u, this->m_graph).first;
	  bool is_runnable = false;
	  if(this->is_loader_vertex(boost::source(f, this->m_graph)))
	    {
	      while(!is_runnable && this->m_graph[f].loader_loop_specifier->is_initialized())
		{
		  this->m_graph[f].join_loader_to_module(this->get_loader(boost::source(f, this->m_graph)), this->get_module(u));
		  is_runnable = this->get_module(u).is_runnable();
		}
	    }
	  else if(this->is_module_vertex(boost::source(f, this->m_graph)))
	    {
	      while(!is_runnable && this->m_graph[f].module_loop_specifier->is_initialized())
		{
		  this->m_graph[f].join_modules(this->get_module(boost::source(f, this->m_graph)), this->get_module(u));
		  is_runnable = this->get_module(u).is_runnable();
		}
	    }
	  if(is_runnable)
	    {
	      vertices.push_back(u);
	      //update the loop names
	      for(unsigned i = 0; i < this->m_loop_levels[boost::source(f, this->m_graph)]; i++)
		this->m_loop_names[u][i] = this->m_loop_names[boost::source(f, this->m_graph)][i];
	    }
	}

      //do not add end vertex
      if(this->is_end_vertex(v))
	return;

      //at this point, all vertices should be modules
      assert(this->is_module_vertex(v));

      //if v is an optional module and the option was not selected, skip it
      if(this->m_optional_modules_tags.find(v) != this->m_optional_modules_tags.end() &&
	 !this->m_optional_modules_tags.find(v)->second)
	return;

      //update the module of v.
      if(this->is_loader_vertex(u))
	this->m_graph[e].join_loader_to_module(this->get_loader(u), this->get_module(v));
      else if(this->is_module_vertex(u))
	this->m_graph[e].join_modules(this->get_module(u), this->get_module(v));

	
      //push v if it is runnable
      if(this->get_module(v).is_runnable())
	{
	  vertices.push_back(v);
	  for(unsigned i = 0; i < this->m_loop_levels[u]; i++)
	    this->m_loop_names[v][i] = this->m_loop_names[u][i];
	}

      //if v is not runnable but at the start of a loop, we should
      //iterate over the loop until the end of loop or v is runnable.
      else if(this->is_at_start_of_loop(v))
	{
    	  assert(boost::in_degree(v, this->m_graph) == 1);
	  assert(this->is_loop_edge(e));
	  bool is_runnable = false;
	  if(this->is_loader_vertex(u))
	    {
	      while(!is_runnable && this->m_graph[e].loader_loop_specifier->is_initialized())
		{
		  this->m_graph[e].join_loader_to_module(this->get_loader(u), this->get_module(v));
		  is_runnable = this->get_module(v).is_runnable();
		}
	    }
	  else if(this->is_module_vertex(u))
	    {
	      while(!is_runnable && this->m_graph[e].module_loop_specifier->is_initialized())
		{
		  this->m_graph[e].join_modules(this->get_module(u), this->get_module(v));
		  is_runnable = this->get_module(v).is_runnable();
		}
	    }
	  if(is_runnable)
	    {
	      vertices.push_back(v);
	      for(unsigned i = 0; i < this->m_loop_levels[u]; i++)
		this->m_loop_names[v][i] = this->m_loop_names[u][i];
	    }
	}
      
    }

    template <class Dummy>
    void T_Module_based_workflow<Dummy>::finalize_run(bool verbose, std::ostream& out)
    {
      if(verbose)
	{
	  if(this->m_is_colored_log)
	    out << "\x1b[31;1m";
	  out << "End Run";
	  if(this->m_is_colored_log)
	    out << "\x1b[0m";
	  out << std::endl << std::endl;
	}
    }
    
    template <class Dummy>
    void T_Module_based_workflow<Dummy>::run(bool verbose, std::ostream& out)
    {
      //Init the stack
      std::deque<Vertex> vertices;
      vertices.push_back(this->get_start_vertex());

      //While the stack is not empty
      while(!vertices.empty())
	{
	  Vertex u = vertices.back();
	  vertices.pop_back();

	  if(this->is_end_vertex(u))
	    continue;

	  if(!this->is_start_vertex(u))
	    this->run_vertex(u, verbose, out);

	  for(typename Workflow_graph_traits::out_edge_iterator it = boost::out_edges(u, this->m_graph).first;
	      it != boost::out_edges(u, this->m_graph).second; it++)
	    this->update_stack(*it, vertices);
	}

      this->finalize_run(verbose, out);
      
    }


    template <class Dummy>
    bool 
    T_Module_based_workflow<Dummy>::is_runnable(void)const 
    {
      return true;
    }

    template <class Dummy>
    void  
    T_Module_based_workflow<Dummy>::statistics(std::ostream& out)
    {   
      if(this->verbose())
	{
	  if(this->m_is_colored_log)
	    out << "\x1b[32;4m";
	  out << "General Statistics";
	  if(this->m_is_colored_log)
	    out << "\x1b[0m\x1b[32m";
	  out << ":"  << std::endl;
	  this->print_time_summary();
	  if(this->m_is_colored_log)
	    out << "\x1b[0m";
	  out << std::endl;
	}
    }

    template <class Dummy>
    T_Module_based_workflow<Dummy>*
    T_Module_based_workflow<Dummy>::clone(void)const
    {
      return new Self(this->m_application_name);
    }

    template <class Dummy>
    bool 
    T_Module_based_workflow<Dummy>::check_options(std::string& message)const
    {
      for(typename Workflow_graph_traits::vertex_iterator it = boost::vertices(this->m_graph).first;  it != boost::vertices(this->m_graph).second; it++)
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

    template <class Dummy>
    std::string 
    T_Module_based_workflow<Dummy>::get_output_prefix(void)const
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
	  

	  for(typename Workflow_graph_traits::vertex_iterator
		it = boost::vertices(this->m_graph).first;  it != boost::vertices(this->m_graph).second; it++)
	    if(this->m_graph[*it].loader != NULL)
	      prefix += this->m_graph[*it].loader->get_output_prefix();
	    else if(this->m_graph[*it].module != NULL)
	      prefix += this->m_graph[*it].module->get_output_prefix();
	      
	  return prefix;
	}
    }

    template <class Dummy>
    void 
    T_Module_based_workflow<Dummy>::report(const std::string& prefix)
    {
      //report the graph in dot format
      std::ofstream out((prefix + "_workflow.dot").c_str());
      Vertex_property_label_writer vpw(this);
      Edge_property_label_writer epw(this);
      Graph_property_label_writer gpw(this);
      boost::write_graphviz(out, this->m_graph, vpw, epw, gpw);
      out.close();
    }

    template <class Dummy>
    bool 
    T_Module_based_workflow<Dummy>::is_help(void)const
    {
      return this->m_is_help;
    }

    template <class Dummy>
    std::string 
    T_Module_based_workflow<Dummy>::get_helper(void)const
    {
      std::time_t rawtime;
      std::time(&rawtime);
      std::ostringstream oss;
      oss << this->m_helper << std::endl
	  << "Copyright Inria / Algorithms - Biology - Structure, "
	  << (std::gmtime(&rawtime)->tm_year+1900) << "." << std::endl
	  << "Version: " << SBL_VERSION << std::endl;
      return oss.str();
    }

    template <class Dummy>
    bool 
    T_Module_based_workflow<Dummy>::is_log(void)const
    {
      return this->m_is_log;
    }

    template <class Dummy>
    void 
    T_Module_based_workflow<Dummy>::open_log(void)
    {
      if(this->is_log())
	{
	  if(this->m_log_file != NULL)
	    delete this->m_log_file;
	  this->m_log_file = NULL;
	  this->m_log_file = new std::ofstream((this->get_output_prefix() + "_log.txt").c_str());
	}
  
    }

    template <class Dummy>
    void 
    T_Module_based_workflow<Dummy>::close_log(void)
    {
      if(this->is_log())
	{
	  if(this->m_log_file != NULL)
	    delete this->m_log_file;
	  this->m_log_file = NULL;
	}
    }

    template <class Dummy>
    bool
    T_Module_based_workflow<Dummy>::is_implicit_output_prefix(void)const
    {
      return this->m_default_output_prefix.compare("IMPLICIT") == 0;
    }

    template <class Dummy>
    void 
    T_Module_based_workflow<Dummy>::set_output_prefix(const std::string& prefix)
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

    template <class Dummy>
    void
    T_Module_based_workflow<Dummy>::add_output_prefix(const std::string& prefix)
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

    template <class Dummy>
    const std::string& T_Module_based_workflow<Dummy>::get_output_directory(void)const
    {
      return this->m_output_directory;
    }

    template <class Dummy>
    void 
    T_Module_based_workflow<Dummy>::make_default_options(void)
    { 

      Base::get_options() = new boost::program_options::options_description("General Options");
      Base::get_options()->add_options()
	("help,h",
	 boost::program_options::value<bool>(&this->m_is_help)->implicit_value(true)->default_value(false), 
	 "Print this help message.")
	("workflow",
	 boost::program_options::value<bool>(&this->m_print_workflow)->default_value(false)->implicit_value(true), 
	 "Print the workflow of the application without any run.")
	("log,l",
	 boost::program_options::value<bool>(&this->m_is_log)->implicit_value(true)->default_value(false), 
	 "Put the log in a file.")
	("verbose,v", 
	 boost::program_options::value<unsigned>(&this->m_verbose)->implicit_value(1)->default_value(0), 
	 "Dumps high level statistics.")
	("colored-log,c", 
	 boost::program_options::value<bool>(&this->m_is_colored_log)->implicit_value(1)->default_value(0), 
	 "Color the log (red for module and loader names, green for statistics, blue for report).")
	("directory-output,d",
	 boost::program_options::value<std::string>(&this->m_output_directory)->default_value("."),
	 "Output directory containing the output files (default is current).")
	("output-prefix,o",
	 boost::program_options::value<std::string>(&this->m_default_output_prefix)->default_value("")->implicit_value("IMPLICIT"), 
	 "Prefix to add to all output file names.");
      
    }

    template <class Dummy>
    void 
    T_Module_based_workflow<Dummy>::make_options(void)
    { 
      if(this->m_optional_modules_description != NULL)
	Base::get_options()->add(*this->m_optional_modules_description);

      for(typename Workflow_graph_traits::vertex_iterator
	    it = boost::vertices(this->m_graph).first; it != boost::vertices(this->m_graph).second; it++)
	if(this->m_graph[*it].loader != NULL && this->m_graph[*it].loader->get_options() != NULL)
	  if(Base::get_options() != NULL)
	    Base::get_options()->add(*this->m_graph[*it].loader->get_options());
	  else
	    {
	      Base::get_options() = new boost::program_options::options_description("Automaton");
	      Base::get_options()->add(*this->m_graph[*it].loader->get_options());
	    }
	else if(this->m_graph[*it].module != NULL && this->m_graph[*it].module->get_options() != NULL)
	  {
	    if(Base::get_options() != NULL)
	      Base::get_options()->add(*this->m_graph[*it].module->get_options());
	    else
	      {
		Base::get_options() = new boost::program_options::options_description("Automaton");
		Base::get_options()->add(*this->m_graph[*it].module->get_options());
	      }
	  }

    }

    template <class Dummy>
    void T_Module_based_workflow<Dummy>::add_helper(const std::string& helper)
    {
      this->m_helper += helper;
    }

    template <class Dummy>
    std::ostream& T_Module_based_workflow<Dummy>::log(void)
    {
      if(this->m_log_file == NULL)
	return std::cout;
      else
	return *this->m_log_file;
    }

    template <class Dummy>
    unsigned T_Module_based_workflow<Dummy>::verbose(void)const
    {
      return this->m_verbose;
    }

    template <class Dummy>
    void
    T_Module_based_workflow<Dummy>::set_step_name(Vertex u, const std::string& name)
    {
      this->m_step_names[u] = name;
    }

    template <class Dummy>
    std::string
    T_Module_based_workflow<Dummy>::get_step_name(Vertex u)const
    {
      if(this->is_start_vertex(u))
	return "Start";
      else if(this->is_end_vertex(u))
	return "End";
      else 
	return this->m_step_names.find(u)->second;
    }

    template <class Dummy>
    template <class InputIterator>
    std::string 
    T_Module_based_workflow<Dummy>::get_option_names_list(InputIterator begin, InputIterator end)
    {
      std::string option_names;
      for(InputIterator it = begin; it != end; it++)
	option_names += "--" + (*it)->long_name() + "<br align=\"left\"/>";

      return option_names;
    }

    template <class Dummy>
    std::string
    T_Module_based_workflow<Dummy>::get_option_names_list(Vertex u)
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

    template <class Dummy>
    void 
    T_Module_based_workflow<Dummy>::step_begin(Vertex u)
    {
      if(!this->is_logical_module_vertex(u) && this->verbose() && !this->is_start_vertex(u) && !this->is_end_vertex(u))
	{
	  if(this->m_is_colored_log)
	    this->log() << "\x1b[31;1m";
	  this->log() << this->get_step_name(u);
	  if(!this->m_loop_names[u].empty())
	    this->log() << "(" << this->m_loop_names[u][0];
	  for(unsigned i = 1; i < this->m_loop_names[u].size(); i++)
	    this->log() << ", " << this->m_loop_names[u][i];
	  if(!this->m_loop_names[u].empty())
	    this->log() << ")";
	  if(this->m_is_colored_log)
	    this->log() << "\x1b[0m";
	  this->log() << std::endl;
	}
      this->start_timer(u);
    }

    template <class Dummy>
    void
    T_Module_based_workflow<Dummy>::step_end(Vertex u)
    {
      this->stop_timer(u);
    }

    template <class Dummy>
    double
    T_Module_based_workflow<Dummy>::start_timer(Vertex u)
    {
      double t = this->m_timer.time();
      this->m_timer.start();
      return t;
    }

    template <class Dummy>
    void
    T_Module_based_workflow<Dummy>::stop_timer(Vertex u)
    {
      this->m_timer.stop();

      if(this->m_times.find(u) == this->m_times.end())
	this->m_times.insert(std::make_pair(u, this->m_timer.time()));
      else
	this->m_times[u] += this->m_timer.time();
      this->m_timer.reset();
    }

    template <class Dummy>
    unsigned
    T_Module_based_workflow<Dummy>::get_number_of_time_steps(void)const
    {
      return this->m_times.size();
    }

    template <class Dummy>
    const double&
    T_Module_based_workflow<Dummy>::get_time(Vertex u)const
    {
      return this->m_times.find(u)->second;
    }

    template <class Dummy>
    double
    T_Module_based_workflow<Dummy>::get_total_time(void)const
    {
      double t = 0;
      for(typename Workflow_graph_traits::vertex_iterator it = boost::vertices(this->m_graph).first;
	  it != boost::vertices(this->m_graph).second; it++)
	if(!this->is_start_vertex(*it) && !this->is_end_vertex(*it))
	  if(this->m_optional_modules_tags.find(*it) == this->m_optional_modules_tags.end() || 
	     this->m_optional_modules_tags.find(*it)->second)
	  t += this->get_time(*it);
      return t;
    }

    template <class Dummy>
    void
    T_Module_based_workflow<Dummy>::print_time_summary(void)
    {
      this->log() << "Times elapsed for computations (in seconds):" << std::endl;
      for(typename Workflow_graph_traits::vertex_iterator it = boost::vertices(this->m_graph).first;
	  it != boost::vertices(this->m_graph).second; it++)
	if(!this->is_logical_module_vertex(*it) && !this->is_start_vertex(*it) && !this->is_end_vertex(*it))
	  if(this->m_optional_modules_tags.find(*it) == this->m_optional_modules_tags.end() || 
	     this->m_optional_modules_tags.find(*it)->second)
	    this->log() << "-- " << this->get_step_name(*it) << ": " << this->get_time(*it) << std::endl;
      this->log() << "Total: " <<  this->get_total_time() << std::endl;
    }

    template <class Dummy>    
    void
    T_Module_based_workflow<Dummy>::make_start_vertex(void)
    {
      boost::add_vertex(this->m_graph);
    }

    template <class Dummy>    
    void
    T_Module_based_workflow<Dummy>::make_end_vertex(void)
    {
      boost::add_vertex(this->m_graph);
    }

    template <class Dummy>    
    typename T_Module_based_workflow<Dummy>::Vertex
    T_Module_based_workflow<Dummy>::get_start_vertex(void)const
    {
      return *boost::vertices(this->m_graph).first;
    }

    template <class Dummy>   
    typename T_Module_based_workflow<Dummy>::Vertex
    T_Module_based_workflow<Dummy>::get_end_vertex(void)const
    {
      return *(++boost::vertices(this->m_graph).first);
    }
      
    template <class Dummy>   
    bool
    T_Module_based_workflow<Dummy>::is_start_vertex(Vertex u)const
    {
      return u == this->get_start_vertex();
    }
      
    template <class Dummy>   
    bool
    T_Module_based_workflow<Dummy>::is_end_vertex(Vertex u)const
    {
      return u == this->get_end_vertex();
    }
      
    template <class Dummy>   
    bool
    T_Module_based_workflow<Dummy>::is_module_vertex(Vertex u)const
    {
      return this->m_graph[u].module != NULL;
    }
      
    template <class Dummy>   
    bool
    T_Module_based_workflow<Dummy>::is_logical_module_vertex(Vertex u)const
    {
      return this->is_module_vertex(u) && m_graph[u].module->is_logical_module();
    }
      
    template <class Dummy>   
    bool
    T_Module_based_workflow<Dummy>::is_loader_vertex(Vertex u)const
    {
      return this->m_graph[u].loader != NULL;
    }

    template <class Dummy> 
    void  
    T_Module_based_workflow<Dummy>::set_to_be_reported(Vertex u, bool b)
    {
      assert(this->is_module_vertex(u));
      if(b)
	this->m_reports.insert(u);
      else
	{
	  typename std::set<Vertex>::iterator find = this->m_reports.find(u);
	  if(find !=  this->m_reports.end())
	    this->m_reports.erase(find);
	}
    }

    template <class Dummy> 
    bool  
    T_Module_based_workflow<Dummy>::is_to_be_reported(Vertex u)const
    {
      return this->m_reports.find(u) != this->m_reports.end();
    }

    template <class Dummy> 
    Module_base&
    T_Module_based_workflow<Dummy>::get_module(Vertex u)
    {
      assert(this->is_module_vertex(u));
      return *this->m_graph[u].module;
    }      

    template <class Dummy> 
    Loader_base& 
    T_Module_based_workflow<Dummy>::get_loader(Vertex u)
    {
      assert(this->is_loader_vertex(u));
      return *this->m_graph[u].loader;
    }
    
    template <class Dummy> 
    typename T_Module_based_workflow<Dummy>::Vertex 
    T_Module_based_workflow<Dummy>::register_loader(Loader_base& loader, const std::string& name)
    {
      Vertex u = boost::add_vertex(this->m_graph);
      this->m_graph[u] = Vertex_property(&loader);
      boost::add_edge(this->get_start_vertex(), u, this->m_graph);

      std::ostringstream oss;
      if(name.empty())
	oss << "Step " << (this->m_step_names.size() + 1);
      else
	oss << name;
      this->set_step_name(u, oss.str());

      return u;
    }

    template <class Dummy> 
    template <class Loader>
    typename T_Module_based_workflow<Dummy>::Vertex
    T_Module_based_workflow<Dummy>::register_loader(const std::string& name)
    {
      Vertex u = boost::add_vertex(this->m_graph);
      this->m_graph[u].loader = new Loader();
      this->m_graph[u].is_internal = true;
      boost::add_edge(this->get_start_vertex(), u, this->m_graph);

      std::ostringstream oss;
      if(name.empty())
	oss << "Step " << (this->m_step_names.size() + 1);
      else
	oss << name;
      this->set_step_name(u, oss.str());

      return u;
    }

    template <class Dummy> 
    typename T_Module_based_workflow<Dummy>::Vertex 
    T_Module_based_workflow<Dummy>::register_module(Module_base& module, const std::string& name)
    {
      Vertex u = boost::add_vertex(this->m_graph);
      this->m_graph[u] = Vertex_property(&module);

      std::ostringstream oss;
      if(name.empty())
	oss << "Step " << (this->m_step_names.size() + 1);
      else
	oss << name;
      this->set_step_name(u, oss.str());

      return u;
    }

    template <class Dummy> 
    template <class Module>
    typename T_Module_based_workflow<Dummy>::Vertex
    T_Module_based_workflow<Dummy>::register_module(const std::string& name)
    {
      Vertex u = boost::add_vertex(this->m_graph);
      this->m_graph[u].module = new Module();
      this->m_graph[u].is_internal = true;

      std::ostringstream oss;
      if(name.empty())
	oss << "Step " << (this->m_step_names.size() + 1);
      else
	oss << name;
      this->set_step_name(u, oss.str());

      return u;
    }

    template <class Dummy> 
    void
    T_Module_based_workflow<Dummy>::make_optional_module(Vertex u, const std::string& option_name, const std::string& option_helper)
    {
      this->m_optional_modules_tags.insert(std::make_pair(u, false));

      if(this->m_optional_modules_description == NULL)
	this->m_optional_modules_description = new boost::program_options::options_description("Optional Modules");
      this->m_optional_modules_description->add_options()
	(option_name.c_str(),  
	 boost::program_options::value<bool>(&this->m_optional_modules_tags[u])->implicit_value(true)->default_value(false), 
	 option_helper.c_str());
    }

    template <class Dummy> 
    typename T_Module_based_workflow<Dummy>::Vertex 
    T_Module_based_workflow<Dummy>::copy_module(Vertex u, const std::string& name)
    {
      assert(this->is_module_vertex(u));
      
      Vertex v = boost::add_vertex(this->m_graph);
      this->m_graph[v].module = this->get_module(u).clone();
      this->m_graph[v].is_internal = true;

      std::ostringstream oss;
      if(name.empty())
	oss << "Step " << (this->m_step_names.size() + 1);
      else
	oss << name;
      this->set_step_name(v, oss.str());

      return v;
    }

    template <class Dummy> 
    template <class ModuleOrLoader1, class ModuleOrLoader2>
    typename T_Module_based_workflow<Dummy>::Vertex 
    T_Module_based_workflow<Dummy>::make_conjunction(Vertex u, Vertex v)
    {
      Vertex w = this->template register_module<SBL::Modules::T_Module_conjunction<ModuleOrLoader1, ModuleOrLoader2> >("AND");
      if(this->is_loader_vertex(u))
	this->make_loader_flow(u, w, T_Set_loader_or_module<ModuleOrLoader1, ModuleOrLoader2, true, true>());
      if(this->is_module_vertex(u))
	this->make_module_flow(u, w, T_Set_loader_or_module<ModuleOrLoader1, ModuleOrLoader2, true, true>());
      if(this->is_loader_vertex(v))
	this->make_loader_flow(v, w, T_Set_loader_or_module<ModuleOrLoader1, ModuleOrLoader2, true, false>());
      if(this->is_module_vertex(v))
	this->make_module_flow(v, w, T_Set_loader_or_module<ModuleOrLoader1, ModuleOrLoader2, true, false>());
      return w;
    }

    template <class Dummy> 
    template <class ModuleOrLoader1, class ModuleOrLoader2>
    typename T_Module_based_workflow<Dummy>::Vertex 
    T_Module_based_workflow<Dummy>::make_disjunction(Vertex u, Vertex v)
    {
      Vertex w = this->template register_module<SBL::Modules::T_Module_disjunction<ModuleOrLoader1, ModuleOrLoader2> >("OR");
      if(this->is_loader_vertex(u))
	this->make_loader_flow(u, w, T_Set_loader_or_module<ModuleOrLoader1, ModuleOrLoader2, false, true>());
      if(this->is_module_vertex(u))
	this->make_module_flow(u, w, T_Set_loader_or_module<ModuleOrLoader1, ModuleOrLoader2, false, true>());
      if(this->is_loader_vertex(v))
	this->make_loader_flow(v, w, T_Set_loader_or_module<ModuleOrLoader1, ModuleOrLoader2, false, false>());
      if(this->is_module_vertex(v))
	this->make_module_flow(v, w, T_Set_loader_or_module<ModuleOrLoader1, ModuleOrLoader2, false, false>());
      return w;
    }

    template <class Dummy> 
    bool
    T_Module_based_workflow<Dummy>::is_at_start_of_loop(Vertex u)const
    {
      return this->m_graph[u].is_at_start_of_loop;
    }

    template <class Dummy> 
    bool
    T_Module_based_workflow<Dummy>::is_loop_edge(Edge e)const
    {
      return this->m_graph[e].is_loop_edge;
    }

    template <class Dummy> 
    bool
    T_Module_based_workflow<Dummy>::is_conditional_edge(Edge e)const
    {
      return this->m_graph[e].is_conditional_edge;
    }

    template <class Dummy> 
    void 
    T_Module_based_workflow<Dummy>::set_edge_name(Edge e, const std::string& name)
    {
      this->m_edge_names.insert(std::make_pair(e, name));
    }

    template <class Dummy> 
    std::string 
    T_Module_based_workflow<Dummy>::get_edge_name(Edge e)const
    {
      if(this->m_edge_names.find(e) == this->m_edge_names.end())
	return "";
      else
	return this->m_edge_names.find(e)->second;
    }

    template <class Dummy>    
    void
    T_Module_based_workflow<Dummy>::set_start_module(Vertex u)
    {
      boost::add_edge(this->get_start_vertex(), u, this->m_graph);
    }

    template <class Dummy>    
    void
    T_Module_based_workflow<Dummy>::set_end_module(Vertex u)
    {
      this->set_to_be_reported(u);
      boost::add_edge(u, this->get_end_vertex(), this->m_graph);
    }

    template <class Dummy>  
    template <class Transformer>     
    void
    T_Module_based_workflow<Dummy>::make_module_flow(Vertex u, Vertex v, const Transformer& join, const std::string& name)
    {
      assert(this->is_module_vertex(u));
      assert(this->is_module_vertex(v));

      Transformer* new_join = new Transformer(join);

      Edge e = boost::add_edge(u, v, this->m_graph).first;
      this->m_graph[e] = Edge_property(Module_transformer(boost::ref(*new_join)));

      if(!name.empty())
	this->set_edge_name(e, name);
    }

    template <class Dummy>  
    template <class Transformer>     
    void
    T_Module_based_workflow<Dummy>::make_loader_flow(Vertex u, Vertex v, const Transformer& join, const std::string& name)
    {
      assert(this->is_loader_vertex(u));
      assert(this->is_module_vertex(v));

      Transformer* new_join = new Transformer(join);

      Edge e = boost::add_edge(u, v, this->m_graph).first;
      this->m_graph[e] = Edge_property(Loader_transformer(boost::ref(*new_join)));

      if(!name.empty())
	this->set_edge_name(e, name);
    }

    template <class Dummy>     
    template <class ConditionalTransformer>
    void
    T_Module_based_workflow<Dummy>::make_module_conditional_flow(Vertex init, Vertex u, const ConditionalTransformer& join, const std::string& name)
    {
      assert(this->is_module_vertex(init));
      assert(this->is_module_vertex(u));

      ConditionalTransformer* new_join = new ConditionalTransformer(join);

      Edge e = boost::add_edge(init, u, this->m_graph).first;
      this->m_graph[e] = Edge_property(Is_next_from_module(boost::ref(*new_join)), Module_transformer(boost::ref(*new_join)));
      this->m_graph[e].is_conditional_edge = true;

      if(!name.empty())
	this->set_edge_name(e, name);

    }

    template <class Dummy>     
    template <class ConditionalTransformer>
    void
    T_Module_based_workflow<Dummy>::make_loader_conditional_flow(Vertex init, Vertex u, const ConditionalTransformer& join, const std::string& name)
    {
      assert(this->is_loader_vertex(init));
      assert(this->is_module_vertex(u));

      ConditionalTransformer* new_join = new ConditionalTransformer(join);

      Edge e = boost::add_edge(init, u, this->m_graph).first;
      this->m_graph[e] = Edge_property(Is_next_from_loader(boost::ref(*new_join)), Loader_transformer(boost::ref(*new_join)));
      this->m_graph[e].is_conditional_edge = true;

      if(!name.empty())
	this->set_edge_name(e, name);

    }

    template <class Dummy>     
    template <class LoopTransformer>
    void 
    T_Module_based_workflow<Dummy>::make_module_loop_flow(Vertex init, Vertex u, const LoopTransformer& join, const std::string& name)
    {
      assert(this->is_module_vertex(init));
      assert(this->is_module_vertex(u));

      LoopTransformer* new_join = new LoopTransformer(join);

      this->m_graph[u].module_loop_name = Module_loop_name(boost::ref(*new_join));
      this->m_graph[u].is_at_start_of_loop = true;

      Edge e = boost::add_edge(init, u, this->m_graph).first;
      this->m_graph[e] = Edge_property(Is_next_from_module(boost::ref(*new_join)), Module_transformer(boost::ref(*new_join)));
      this->m_graph[e].is_loop_edge = true;
      this->m_graph[e].module_loop_specifier = new_join;

      if(!name.empty())
	this->set_edge_name(e, name);

    }

    template <class Dummy>     
    template <class LoopTransformer>
    void 
    T_Module_based_workflow<Dummy>::make_loader_loop_flow(Vertex init, Vertex u, const LoopTransformer& join, const std::string& name)
    {
      assert(this->is_loader_vertex(init));
      assert(this->is_module_vertex(u));

      LoopTransformer* new_join = new LoopTransformer(join);

      this->m_graph[u].module_loop_name = Module_loop_name(boost::ref(*new_join));
      this->m_graph[u].is_at_start_of_loop = true;

      Edge e = boost::add_edge(init, u, this->m_graph).first;
      this->m_graph[e] = Edge_property(Is_next_from_loader(boost::ref(*new_join)), Loader_transformer(boost::ref(*new_join)));
      this->m_graph[e].is_loop_edge = true;
      this->m_graph[e].module_loop_specifier = new_join;

      if(!name.empty())
	this->set_edge_name(e, name);
    }

    template <class Dummy>     
    void
    T_Module_based_workflow<Dummy>::update_stack_from_source(Vertex u, std::deque<Vertex>& vertices)
    {

      for(typename Workflow_graph_traits::out_edge_iterator it = boost::out_edges(u, this->m_graph).first;
	  it != boost::out_edges(u, this->m_graph).second; it++)
	{
	  if(this->is_module_vertex(u) && this->is_loop_edge(*it) && !this->m_graph[*it].module_loop_specifier->is_initialized())
	    this->m_graph[*it].module_loop_specifier->initialize(this->get_module(u));
	  if(this->is_loader_vertex(u) && this->is_loop_edge(*it) && !this->m_graph[*it].loader_loop_specifier->is_initialized())
	    this->m_graph[*it].loader_loop_specifier->initialize(this->get_loader(u));

	  Vertex v = boost::target(*it, this->m_graph);
	  if(!this->is_end_vertex(v))
	    {
	      if(this->is_module_vertex(v))
		{
		  if(this->is_module_vertex(u) && !this->m_graph[*it].is_next(this->get_module(u)))
		    continue;
		  if(this->is_loader_vertex(u) && !this->m_graph[*it].is_next(this->get_loader(u)))
		    continue;

		  if(this->m_optional_modules_tags.find(v) != this->m_optional_modules_tags.end() &&
		     !this->m_optional_modules_tags.find(v)->second)
		    continue;
		}

	      if(this->is_module_vertex(u) && this->is_module_vertex(v))
		this->m_graph[*it].join_modules(this->get_module(u), this->get_module(v));
	      else if(this->is_loader_vertex(u) && this->is_module_vertex(v))
		this->m_graph[*it].join_loader_to_module(this->get_loader(u), this->get_module(v));

	      //If v is in a loop, but not u, and v is not the start of a loop, let the loop discover v rather than u.
	      if(this->m_loop_levels[v] > this->m_loop_levels[u] &&
		 !this->is_at_start_of_loop(v))
		continue;

	      for(unsigned i = 0; i < this->m_loop_levels[u]; i++)
		this->m_loop_names[v][i] = this->m_loop_names[u][i];

	      //if v already exist in the stack, remove the old one and replace by the new fresh one.
	      int already_exist = -1;
	      for(unsigned i = 0; i < vertices.size(); i++)
		if(vertices[i] == v)
		  already_exist = i;

	      if(already_exist >= 0)
		vertices.erase((vertices.begin() + already_exist));
	      vertices.push_back(v);
	    }

	}//end for all out edges

    }

    template <class Dummy>     
    void
    T_Module_based_workflow<Dummy>::update_loop(Vertex u, std::deque<Vertex>& vertices)
    {
      assert(this->is_module_vertex(u));
      for(typename Workflow_graph_traits::in_edge_iterator it = boost::in_edges(u, this->m_graph).first;
	  it != boost::in_edges(u, this->m_graph).second; it++)
	{
	  if(!this->is_loop_edge(*it))
	    continue;

	  Vertex v = boost::source(*it, this->m_graph);
	  if(this->is_module_vertex(v) && this->m_graph[*it].module_loop_specifier->is_initialized())
	    {
	      do
		{
		  this->m_graph[*it].join_modules(this->get_module(v), this->get_module(u));
		}
	      while(this->m_graph[*it].module_loop_specifier->is_initialized() &&
		    !this->m_graph[*it].is_next(this->get_module(v)));
	      vertices.push_back(u);
	    }

	  if(this->is_loader_vertex(v) && this->m_graph[*it].loader_loop_specifier->is_initialized())
	    {
	      do
		{
		  this->m_graph[*it].join_loader_to_module(this->get_loader(v), this->get_module(u));
		}
	      while(this->m_graph[*it].loader_loop_specifier->is_initialized() &&
		    !this->m_graph[*it].is_next(this->get_loader(v)));
	      vertices.push_back(u);
	    }

	}//end for all in edges

    }

    template <class Dummy>     
    void
    T_Module_based_workflow<Dummy>::compute_loop_levels(void)
    {
      std::deque<Vertex> vertices;
      std::set<Vertex>   visited;
      vertices.push_back(this->get_start_vertex());
      visited.insert(vertices.back());
      this->m_loop_levels.reserve(boost::num_vertices(this->m_graph));
      this->m_loop_levels.resize(boost::num_vertices(this->m_graph), 0);
      this->m_loop_names.reserve(boost::num_vertices(this->m_graph));
      this->m_loop_names.resize(boost::num_vertices(this->m_graph));
      while(!vertices.empty())
	{
	  Vertex u = vertices.back();
	  vertices.pop_back();

	  for(typename Workflow_graph_traits::out_edge_iterator it = boost::out_edges(u, this->m_graph).first;
	      it != boost::out_edges(u, this->m_graph).second; it++)
	    {
	      Vertex v = boost::target(*it, this->m_graph);
	      bool changed_value = false;
	      int loop_level_from_u = this->m_loop_levels[u];
	      if(this->is_at_start_of_loop(v))
		loop_level_from_u++;
	      if(loop_level_from_u > this->m_loop_levels[v])
		{
		  this->m_loop_levels[v] = loop_level_from_u;
		  this->m_loop_names[v].resize(loop_level_from_u);
		  this->m_loop_names[v].reserve(loop_level_from_u);
		  changed_value = true;
		}
	      if(visited.find(v) == visited.end() ||
		 changed_value)
		{
		  visited.insert(v);
		  vertices.push_back(v);
		}
	    }
	}

    }

    template <class Dummy>    
    bool
    T_Module_based_workflow<Dummy>::
    is_connected_workflow(unsigned& n)const
    {  
      std::deque<Vertex> vertices;
      std::set<Vertex>   visited;
      visited.insert(this->get_start_vertex());
      vertices.push_back(this->get_start_vertex());
      while(!vertices.empty())
	{
	  Vertex u = vertices.back();
	  vertices.pop_back();
	  for(typename Workflow_graph_traits::out_edge_iterator it = boost::out_edges(u, this->m_graph).first;
	      it != boost::out_edges(u, this->m_graph).second; it++)
	    if(visited.find(boost::target(*it, this->m_graph)) == visited.end())
	      {
		visited.insert(boost::target(*it, this->m_graph));
		vertices.push_back(boost::target(*it, this->m_graph));
	      }
	}

      if(visited.size() != boost::num_vertices(this->m_graph))
	{
	  n = boost::num_vertices(this->m_graph) - visited.size();
	  return false;
	}
      return true;
    }

    template <class Dummy>    
    bool
    T_Module_based_workflow<Dummy>::
    is_connected_loaders_to_start_vertex(Vertex& v)const
    {  
      for(typename Workflow_graph_traits::vertex_iterator it = boost::vertices(this->m_graph).first;
	  it != boost::vertices(this->m_graph).second; it++)
	if(this->is_loader_vertex(*it))
	  if(boost::in_degree(*it, this->m_graph) != 1 ||
	     boost::source(*boost::in_edges(*it, this->m_graph).first, this->m_graph) != this->get_start_vertex())
	    {
	      v = *it;
	      return false;
	    }
      return true;
    }

    template <class Dummy>    
    bool
    T_Module_based_workflow<Dummy>::
    is_start_of_atmost_1_loop(Vertex& v)const
    {  

      for(typename Workflow_graph_traits::vertex_iterator it = boost::vertices(this->m_graph).first;
	  it != boost::vertices(this->m_graph).second; it++)
	{
	  unsigned n = 0;
	  for(typename Workflow_graph_traits::in_edge_iterator jt = boost::in_edges(*it, this->m_graph).first;
	      jt != boost::in_edges(*it, this->m_graph).second; jt++)
	    if(this->is_loop_edge(*jt))
	      n++;
	  if(n > 1)
	    {
	      v = *it;
	      return false;
	    }
	}

      return true;
    }

    //! Check the following properties :
    //! -- the workflow is connected
    //! -- loaders are only incident to the start vertex
    //! -- each module that is the start of a loop is the start of one loop
    //! -- modules in loop cannot be in not nested loops
    template <class Dummy>    
    bool
    T_Module_based_workflow<Dummy>::
    is_valid_workflow(bool verbose, std::ostream& out)const
    {
      unsigned n;
      if(!this->is_connected_workflow(n))
	{
	  if(verbose)
	    {
	      if(n > 1)
		out << "Error: workflow is not connected ! " << n << " vertices are not reachable !" << std::endl;
	      else
		out << "Error: workflow is not connected ! " << n << " vertex is not reachable !" << std::endl;
	      return false;
	    }
	}
      Vertex v;
      if(!this->is_connected_loaders_to_start_vertex(v))
	{
	  if(verbose)
	    out << "Error: flow passing through a loader not from the start vertex, or more than once ! (" << this->get_step_name(v) << ")" << std::endl;
	  return false;
	}
      if(!this->is_start_of_atmost_1_loop(v))
	{
	  if(verbose)
	    out << "Error: module is the start of more than one loop ! (" << this->get_step_name(v) << ")" << std::endl;
	  return false;
	}

      return true;
    }

    template <class Dummy>    
    void
    T_Module_based_workflow<Dummy>::parse_command_line(int argc, char *argv[])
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
    
      if(argc < 2 || this->is_help())
	{ 
	  std::cout << this->get_helper() << std::endl;
	  std::cout << *Base::get_options() << std::endl;
	  exit(EXIT_SUCCESS);
	}
      
      if(this->m_print_workflow)
	{
	  this->report(this->m_application_name + "_");
	  std::cout << "run: dot -Tpdf " << this->m_application_name << "__workflow.dot -o " << this->m_application_name << "__workflow.pdf" << std::endl;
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

    template <class Dummy>    
    void 
    T_Module_based_workflow<Dummy>::start(void)
    {
      this->compute_loop_levels();
      if(!this->is_valid_workflow(true, std::cerr))
	return;
      this->run(this->verbose(), this->log());
      if(this->verbose())
	this->statistics(this->log());
    }

    
    

  }//end namespace Modules

}//end namespace SBL


#endif
