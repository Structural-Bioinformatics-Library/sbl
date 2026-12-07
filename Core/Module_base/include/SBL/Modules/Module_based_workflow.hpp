#pragma once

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

#include <filesystem>
#include <iomanip>
#include <sstream>
#include <string>
#include <chrono>

#ifndef SBL_VERSION_MAJOR
#define  SBL_VERSION_MAJOR 0
#endif

#ifndef SBL_VERSION_MINOR
#define  SBL_VERSION_MINOR 0
#endif

#ifndef SBL_VERSION_PATCH
#define  SBL_VERSION_PATCH 0
#endif

#include <SBL/IO/Loader_base.hpp>

#include <SBL/Modules/Module_base.hpp>
#include <SBL/Modules/Module_conjunction.hpp>
#include <SBL/Modules/Module_condition.hpp>
#include <SBL/Modules/Join_functor.hpp>

#include <boost/graph/adjacency_list.hpp>
#include <boost/graph/graphviz.hpp>
#include <boost/archive/xml_oarchive.hpp>
#include <boost/serialization/nvp.hpp>

//#include <boost/date_time/posix_time/posix_time.hpp>
#ifdef __APPLE__
#include <sys/time.h>
#else
#include <boost/date_time/posix_time/posix_time.hpp>
#endif

#include <CGAL/Timer.h>

#include <time.h>
#include <deque>
#include <string>
#include <fstream>
#include <iostream>
#include <sstream>


//TODO: every module should have its parameters accessible !

namespace SBL {
  namespace Modules {

    template <class Dummy> class T_Module_based_workflow;
    class Module_based_workflow;

    /**
       \sbl_add_package_internal_class{Module_base, 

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
      
    private:

      //! Bundle property attached to a vertex principally containing a module, or nothing (as Start and End vertices).
      class Vertex_property
      {
      public:
        //! Check that the module was constructed in the workflow class.
        bool             is_internal;
	
        //! Module representation
        Module_base*     module;
	
        inline Vertex_property(void)
          : is_internal(false),
            module(NULL)
        {
        }
	
        inline Vertex_property(Module_base* m)
          : is_internal(false),
            module(m)
        {
        }
	
        inline void clear(void)
        {
          if(this->is_internal)
          {
            if(module != NULL)
              delete module;
          }
	  
          module = NULL;
        }
	
      };//end class Vertex_property;
      
      //! Bundled property attached to an edge principally containing the transformers from a module to another module.
      class Edge_property_base
      {
      public:

        inline Edge_property_base(void)
        {
        }

        virtual ~Edge_property_base(void)
        {
        }

        virtual void run(Module_base& out, Module_base& in)const = 0;

        inline void clear(void)
        {
        }
		
      };//end class Edge_property_base
      
      //! Bundled property attached to an edge principally containing the transformers from a module to another module.
      template <class Functor>
      class T_Edge_property : public Edge_property_base
      {
      public:
	
        //! Transformer from the in module to the out module.
        Functor* join_modules;

        inline T_Edge_property(Functor* join)
          : Edge_property_base(),
            join_modules(join)
        {
        }
	
        inline T_Edge_property(void)
          : Edge_property_base(),
            join_modules(NULL)
        {
        }
	
        inline ~T_Edge_property(void)
        {
        }

        void run(Module_base& out, Module_base& in)const
        {
          typename T_Join_functor_traits<Functor>::Module_1 out_cast = static_cast<typename T_Join_functor_traits<Functor>::Module_1>(&out);
          typename T_Join_functor_traits<Functor>::Module_2 in_cast  = static_cast<typename T_Join_functor_traits<Functor>::Module_2>(&in);
          (*this->join_modules)(out_cast, in_cast);
        }
		
      };//end class T_Edge_property

      class Edge_property_wrapper
      {
      public:
        Edge_property_base* edge_property;
        inline Edge_property_wrapper(void)
          : edge_property(NULL)
        {
        }
        inline ~Edge_property_wrapper(void)
        {
          if(this->edge_property != NULL)
            delete this->edge_property;
        }
      };//end class Edge_property_wrapper
      
      //! Representation of the workflow as a directed graph.
      typedef boost::adjacency_list<boost::listS, boost::vecS,
          boost::bidirectionalS,
          Vertex_property, Edge_property_wrapper>     Workflow_graph;

      typedef boost::graph_traits<Workflow_graph>                               Workflow_graph_traits;

    public:

      //! Representation of a verttex in the workflow that could be a module, or the Start or End vertices.
      typedef typename Workflow_graph_traits::vertex_descriptor                 Vertex;

      //! Representation of the flow of information in the workflow.
      typedef typename Workflow_graph_traits::edge_descriptor                   Edge;

    private:
    
      class Vertex_property_label_writer;
      
      class Edge_property_label_writer;

      class Graph_property_label_writer;

      //! \name Attributes
      //! @{

    private:

      std::vector<boost::tuple<IO::Loader_base*, std::string, bool> >      m_loaders;

      //! The workflow itself
      Workflow_graph                                                   m_graph;

      //! Name of the application.
      std::string                                                       m_application_name;

      //! Check that command line options were already parsed.
      bool                                                              m_already_parsed;

      //! Tag checking that the current application does not run and shows only the help.
      bool                                                              m_is_help;  

      //! Optional file name listing the options rather than command line options
      std::string                                                       m_configuration_file;
      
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

      //! Tag checking that the Unique ID prefix is added.      
      bool                                                              m_is_uid_prefix;

      //! Unique ID prefix, that is composed of the data of run of the
      //! program with its pid.
      std::string                                                       m_uid_prefix;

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

      static boost::program_options::options_description                s_optional_modules_description;

      std::map<Vertex, bool>                                            m_optional_modules_tags;

      bool                                                              m_is_colored_log;

      bool                                                              m_report_at_end;

      //XRT: ADDED THESE FIELDS TO ADD OPTIONS FROM WORKFLOW
      std::vector<boost::program_options::options_description*>          m_pre_module_optional_descriptions;

      std::vector<boost::program_options::options_description*>          m_post_module_optional_descriptions;

      bool                                                              m_report_options;

      bool                                                              m_quiet_collections;
      
      bool                                                              m_is_module_uid_prefix;
      
      int                                                              m_module_uid_prefix;

      //! @}
      //! \name Constructors
      //! @{

    public:

      //! Initialize this application with a name.
      inline T_Module_based_workflow(const std::string& application_name);

      //! Clear this application and close the log.
      inline ~T_Module_based_workflow(void);


      //! @}
      //! \name Mandatory Requirements
      //! @{

    public:

      inline std::string get_name(void) const override;

      inline void run(unsigned verbose, std::ostream& out) override;

      inline bool is_runnable(void)const override;

      inline void statistics(std::ostream& out) override;

      //! @}
      //! \name Optional Requirements
      //! @{

    public:

      // inline bool check_options(std::string& message) const override;

      //XRT: ADDED FUNCTION
      void add_options_xrt(boost::program_options::options_description* options, bool pre_module);

      inline std::string get_output_prefix(void) const override;

      inline void report(const std::string& prefix) override;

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

      inline bool get_report_at_end(void)const;

      //! Set the helper of the application.
      inline void add_helper(const std::string& helper);

      //! Stream for the standard output, that can be either the shell or a file.
      inline std::ostream& log(void);

      //! Return the verbosity level for the workflow : 0 (no output), 1 (output during the run), 2 (output during the statistics) or 3 (all output).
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

      template <class OptionsVector>
      inline std::string get_option_names_list(const OptionsVector& options);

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
      inline double get_time(Vertex u)const;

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
      
      inline Vertex get_end_vertex(void)const;
      
      inline bool is_start_vertex(Vertex u)const;
      
      inline bool is_end_vertex(Vertex u)const;

      inline bool is_module_vertex(Vertex u)const;

      inline bool is_logical_module_vertex(Vertex u)const;

      inline bool is_condition_module_vertex(Vertex u)const;

      inline bool is_modules_collection_vertex(Vertex u)const;

      inline void set_to_be_reported(Vertex u, bool b = true);

      inline bool is_to_be_reported(Vertex u)const;

    public:
      
      inline Vertex get_start_vertex(void)const;

      inline IO::Loader_base& get_loader(unsigned i);

      inline const IO::Loader_base& get_loader(unsigned i)const;

      inline Module_base& get_module(Vertex u);

      inline unsigned get_number_of_loaders(void)const;

      //! Registers a loader into the automaton: note that loaders are executed before the modules.
      template <class Loader>
      inline Loader* add_loader(const std::string& name = "");

      //! Registers a loader into the automaton: note that loaders are executed before the modules.
      template <class Loader>
      inline Loader* add_loader(Loader& loader, const std::string& name = "");

      //! Registers a module with an input: note that modules are executed in a FIFO manner.
      template <class Module>
      inline Vertex register_module(const std::string& name = "");

      //! Registers a module without any input: note that modules are executed in a FIFO manner.
      inline Vertex register_module(Module_base& module, const std::string& name = "");

      //! Registers a module with an input: note that modules are executed in a FIFO manner.
      inline void make_optional_module(Vertex u, const std::string& option_name, const std::string& option_helper);

      //! Make a module that is the conjunction of the two input modules.
      template <class Module1, class Module2>
      inline Vertex make_conjunction(Vertex u, Vertex v);

      /*
      //! Make a condition module with exactly one possible outflow, and a predicate for checking if it is followed.
      template <class ModuleOut, class Predicate, class UpdateIfTrue>
      inline void make_start_condition(const Predicate& P, Vertex v, const UpdateIfTrue& update_true, const std::string& predicate_name, const std::string& update_name = "");

      //! Make a condition module with exactly two possible outflows, and a predicate for checking which one to follow.      
      template <class ModuleOutTrue, class ModuleOutFalse, class Predicate, class UpdateIfTrue, class UpdateIfFalse>
      inline void make_start_condition(const Predicate& P, Vertex v, const UpdateIfTrue& update_true, Vertex w, const UpdateIfFalse& update_false, const std::string& predicate_name, const std::string& update_name = "");
*/
      
      //! Make a condition module with exactly one possible outflow, and a predicate for checking if it is followed.
      template <class ModuleIn, class ModuleOut, class Predicate, class UpdateIfTrue>
      inline void make_condition(Vertex u, const Predicate& P, Vertex v, const UpdateIfTrue& update_true, const std::string& predicate_name, const std::string& update_name = "");

      //! Make a condition module with exactly two possible outflows, and a predicate for checking which one to follow.      
      template <class ModuleIn, class ModuleOutTrue, class ModuleOutFalse, class Predicate, class UpdateIfTrue, class UpdateIfFalse>
      inline void make_condition(Vertex u, const Predicate& P, Vertex v, const UpdateIfTrue& update_true, Vertex w, const UpdateIfFalse& update_false, const std::string& predicate_name, const std::string& update_name = "");

    private:

      template <class Module1, class Module2, bool IsFirst>
      static inline void set_conjunction_module(SBL::Modules::Module_base* in, SBL::Modules::T_Module_conjunction<Module1, Module2>* out);
      

      //! @}
      //! \name Flows
      //! @{

    private:

      inline void set_edge_name(Edge e, const std::string& name);

      inline std::string get_edge_name(Edge e)const;

    public:

      //! Modules connected to the start vertex will be first executed; in case of multiple vertices, the modules are executed in an arbitrary order.
      inline void set_start_module(Vertex u);
      
      //! The results of all modules connected to the end vertex are reported.
      inline void set_end_module(Vertex u);
    
      //! Connect the modules represented by the vertices u (source output) and v (target input); if any output data from u should be passed to the input data of v, it is done through the join functor; the optional name is displayed over the edge of the graph when printing the workflow.
      // template <class Transformer>
      // inline void make_module_flow(Vertex u, Vertex v, Transformer* join, const std::string& name = "");
      template <class Transformer>
      inline void make_module_flow(Vertex u, Vertex v, const Transformer& join, const std::string& name = "");

      //! @}
      //! \name Running the workflow
      //! @{

    private:

      inline void run_loader(IO::Loader_base& loader, unsigned verbose, std::ostream& out);

      inline void run_module(Vertex u, unsigned verbose, std::ostream& out);

      inline void run_vertex(Vertex u, unsigned verbose, std::ostream& out);

      inline void update_stack(Edge e, std::deque<Vertex>& vertices);

      inline void finalize_run(unsigned verbose, std::ostream& out);

      //! Checks that the workflow is connected from start to end vertex
      inline bool is_connected_workflow(unsigned& n)const;

    public:

      inline bool is_valid_workflow(unsigned verbose, std::ostream& out)const;

      //! Parses the command line options and store the values of the options: the check_options method is called for all loaders and all modules.
      inline void parse_command_line(int argc, char *argv[]);

      //! Load the data using the loaders.
      inline void load(std::size_t i);

      //! Load the data using the loaders.
      inline void load(void);

      //! Runs the application by pushing into the stack the Start vertex.
      inline void start(void);

      //! @}
  
    };//end class T_Module_based_workflow

    /**
       \sbl_add_package_main_class{Module_base, Module_based_workflow,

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
      
    //! Writer of properties of a vertex of the graph in .dot format
    template <class Dummy>
    class T_Module_based_workflow<Dummy>::Vertex_property_label_writer
    {

    private:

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
          if(!T_Module_based_workflow<Dummy>::s_optional_modules_description.options().empty())
            out << "<br/><font color=\"black\">" << this->m_self->get_option_names_list(T_Module_based_workflow<Dummy>::s_optional_modules_description.options()) << "</font> ";
          out <<  ">, shape=diamond, fillcolor=gray, style=filled]";
        }

        else if(this->m_self->is_end_vertex(v))
          out <<  ">, shape=diamond, fillcolor=gray, style=filled]";

        else if(this->m_self->is_logical_module_vertex(v) || this->m_self->is_condition_module_vertex(v))
          out <<  ">, shape=triangle, fillcolor=gray, style=filled]";
	
        else if(this->m_self->is_module_vertex(v))
        {
          if(this->m_self->get_option_names_list(v).compare("") != 0)
            out << "<br/><font color=\"black\">" << this->m_self->get_option_names_list(v)  << "</font> ";
          out << ">";
          if(this->m_self->m_optional_modules_tags.find(v) != this->m_self->m_optional_modules_tags.end())
            out << ", style=\"dashed\"";

          if(this->m_self->is_modules_collection_vertex(v))
            out << "shape=\"tripleoctagon\"";

          std::string url_name = "group_" + this->m_self->get_module(v).get_name()  + "-package.html";
          int i = url_name.size() - 1;
          while(i >= 0)
          {
            if(url_name[i] == '_')
              url_name.insert(i+1, 1, '_');
            i--;
          }
          out << ", URL=\"" << url_name << "\"]";
        }
        else
          assert(false);
      }
    };//end class Vertex_property_label_writer
      
    //! Writer of properties of an edge of the graph in .dot format
    template <class Dummy>
    class T_Module_based_workflow<Dummy>::Edge_property_label_writer
    {

    private:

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
            out << "[fontsize=10, label=\"" << this->m_self->get_edge_name(e) << "\"]";
          }
		  
        }
        //If the edge is the output of a condition module
        if(this->m_self->is_condition_module_vertex(boost::source(e, this->m_self->m_graph)))
        {
          //it it is the first, it is the true one (solid arrow), otherwise it is the false one (dashed arrow)
          if(*boost::out_edges(boost::source(e, this->m_self->m_graph), this->m_self->m_graph).first != e)
            out << "[style=dashed]";
        }
      }
    };//end class Edge_property_label_writer

    //! Writer of properties of the graph in .dot format
    template <class Dummy>
    class T_Module_based_workflow<Dummy>::Graph_property_label_writer
    {

    private:

      Self* m_self;
	
    public:
	
      inline Graph_property_label_writer(Self* self)
        : m_self(self)
      {
      }
      inline void operator()(std::ostream& out)const {
        //Name of the graph, do not allow overlapping edges, allowsto make edges between clusters
        out << "graph [label=< <font color=\"black\"><b>Workflow</b></font> >, overlap=false, compound=true];" << std::endl;

        //View the legend
        out << "subgraph cluster_Legend" << std::endl;
        out << "{" << std::endl;
        out << "graph [label=< <font color=\"black\"><i>Legend</i></font> >, color=gray];" << std::endl;

        //legend for start vertex
        out << "l0Out[style=invis];" << std::endl;
        out << "l0[fontsize=10, label=< <font color=\"black\"><b>Workflow start</b><br/><i>options to launch <br/> optional modules</i></font> >, shape=diamond, style=filled];" << std::endl;
        out << "{rank=same l0 l0Out};" << std::endl;
        out << "l0 -> l0Out[fontsize=10, label=< <font color=\"black\"><i>first module</i></font> >];" << std::endl;

        //legend for end vertex
        out <<  "l1[fontsize=10, label=< <font color=\"black\"><b>Workflow end</b></font> >, shape=diamond, style=filled];" << std::endl;
        out << "l1In[style=invis];" << std::endl;
        out <<  "{rank=same l1 l1In};" << std::endl;
        out << "l1In -> l1 [fontsize=10, label=< <font color=\"black\"><i>report module</i></font> >];" << std::endl;

        out << "l0 -> l1 [style=invis];" << std::endl;

        //legend for modules, if any
        std::string last_vertex_name = "l1";
        if(this->m_self->m_optional_modules_tags.size() != this->m_self->m_step_names.size())
        {
          out <<  "l2Out[style=invis];" << std::endl;
          out <<  "l2[fontsize=10, label=< <font color=\"black\"><b>Compulsory module</b><br/><i>options of the module</i></font> >, shape=ellipse];" << std::endl;
          out <<  "l2In[style=invis];" << std::endl;
          out <<  "{rank=same l2 l2In l2Out};" << std::endl;
          out <<  "l2In -> l2[fontsize=10, label=< <font color=\"black\"><i>Input</i></font> >];" << std::endl;
          out <<  "l2 -> l2Out[fontsize=10, label=< <font color=\"black\"><i>Output</i></font> >];" << std::endl;
          out <<  last_vertex_name << " -> l2[style=invis];" << std::endl;
          last_vertex_name = "l2";
        }

        //legend for optional modules, if any
        if(!this->m_self->m_optional_modules_tags.empty())
        {
          out <<  "l3Out[style=invis];" << std::endl;
          out <<  "l3[fontsize=10, label=< <font color=\"black\"><b>Optional module</b><br/><i>options of the module</i></font> >, shape=ellipse, style=dashed];" << std::endl;
          out <<  "l3In[style=invis];" << std::endl;
          out <<  "{rank=same l3 l3In l3Out};" << std::endl;
          out <<  "l3In -> l3[fontsize=10, label=< <font color=\"black\"><i>Input</i></font> >];" << std::endl;
          out <<  "l3 -> l3Out[fontsize=10, label=< <font color=\"black\"><i>Output</i></font> >];" << std::endl;
          out <<  last_vertex_name << " -> l3[style=invis];" << std::endl;
          last_vertex_name = "l3";
        }

        //legend for collections of modules, if any
        bool has_collection = false;
        for(typename Workflow_graph_traits::vertex_iterator
                it = boost::vertices(this->m_self->m_graph).first; it != boost::vertices(this->m_self->m_graph).second && !has_collection; it++)
          if(this->m_self->is_modules_collection_vertex(*it))
            has_collection = true;
        if(has_collection)
        {
          out <<  "l4Out[style=invis];" << std::endl;
          out <<  "l4[fontsize=10, label=< <font color=\"black\"><b>Modules collection</b><br/><i>options of the module</i></font> >, shape=tripleoctagon];" << std::endl;
          out <<  "l4In[style=invis];" << std::endl;
          out <<  "{rank=same l4 l4In l4Out};" << std::endl;
          out <<  "l4In -> l4[fontsize=10, label=< <font color=\"black\"><i>Input</i></font> >];" << std::endl;
          out <<  "l4 -> l4Out[fontsize=10, label=< <font color=\"black\"><i>Output</i></font> >];" << std::endl;
          out <<  last_vertex_name << " -> l4[style=invis];" << std::endl;
          last_vertex_name = "l4";
        }
	
        //legend for logical operators, if any
        bool has_logical_operator = false;
        for(typename Workflow_graph_traits::vertex_iterator
                it = boost::vertices(this->m_self->m_graph).first; it != boost::vertices(this->m_self->m_graph).second && !has_collection; it++)
          if(this->m_self->is_logical_module_vertex(*it) || this->m_self->is_condition_module_vertex(*it))
            has_logical_operator = true;
        if(has_logical_operator)
        {
          out <<  "l6Ina[style=invis];" << std::endl;
          out <<  "l6Inb[style=invis];" << std::endl;
          out <<  "l7Ina[style=invis];" << std::endl;
          out <<  "{rank=same l6Ina l6Inb, l7Ina};" << std::endl;

          out <<  last_vertex_name << " -> l6Ina [style=invis];" << std::endl;
          out <<  last_vertex_name << " -> l6Inb [style=invis];" << std::endl;
          out <<  last_vertex_name << " -> l7Ina [style=invis];" << std::endl;

          out <<  "l6[fontsize=10, label=< <font color=\"black\"><b>AND</b></font> >, shape=triangle, style=filled];" << std::endl;
          out <<  "l7[fontsize=10, label=< <font color=\"black\"><b>IF</b></font> >, shape=triangle, style=filled];" << std::endl;
          out <<  "{rank=same l6 l7};" << std::endl;
          out <<  "l6Ina -> l6;" << std::endl;
          out <<  "l6Inb -> l6;" << std::endl;
          out <<  "l7Ina -> l7;" << std::endl;

          out <<  "l6Out [style=invis];" << std::endl;
          out <<  "l7Outa [style=invis];" << std::endl;
          out <<  "l7Outb [style=invis];" << std::endl;

          out <<  "l6 -> l6Out;" << std::endl;
          out <<  "l7 -> l7Outa[fontsize=10, label=< <font color=\"black\"><i>true</i></font> >];" << std::endl;
          out <<  "l7 -> l7Outb[style=dashed, fontsize=10, label=< <font color=\"black\"><i>false</i></font> >];" << std::endl;
        }

        out <<  "}" << std::endl;
	
        //Declare  the workflow of the cluster:
        out << "subgraph cluster_Workflow" << std::endl;
        out << "{" << std::endl;
        //No label and no border for this cluster
        out << "graph[color=white, label=\"\"]" << std::endl;
        out << "}" << std::endl;
	
        //Link the clusters with an invisible edge such that Legend is after Workflow
        out << "0 -> l0[weight=0.001, ltail=cluster_Workflow, lhead=cluster_Legend, style=invis]" << std::endl;

        //Re-open the Workflow cluster for vertices and edges definition.
        out << "subgraph cluster_Workflow" << std::endl;
        out << "{" << std::endl;

	
      }
    };//end class Graph_property_label_writer

    template <class Dummy>
    boost::program_options::options_description
    T_Module_based_workflow<Dummy>::s_optional_modules_description("Optional Modules");

    template <class Dummy>
    T_Module_based_workflow<Dummy>::T_Module_based_workflow(const std::string& application_name)
      : m_application_name(application_name),
        m_already_parsed(false),
        m_is_help(false),
        m_configuration_file(""),
        m_print_workflow(false),
        m_verbose(0),
        m_is_log(false),
        m_log_file(NULL),
        m_default_output_prefix(""),
        m_is_uid_prefix(false),
        m_uid_prefix(""),
        m_output_directory("."),
        m_is_colored_log(false),
        m_report_at_end(false),
        m_report_options(false),
        m_quiet_collections(false),
        m_is_module_uid_prefix(false),
        m_module_uid_prefix(1)

    {
      this->make_start_vertex();
      this->make_end_vertex();
    }

    template <class Dummy>
    T_Module_based_workflow<Dummy>::~T_Module_based_workflow(void)
    {
      if(this->is_log())
        this->close_log();

      for(unsigned i = 0; i < this->get_number_of_loaders(); i++)
        if(boost::get<2>(this->m_loaders[i]))
          delete boost::get<0>(this->m_loaders[i]);
      this->m_loaders.clear();

      for(typename Workflow_graph_traits::vertex_iterator 
              it = boost::vertices(this->m_graph).first; it != boost::vertices(this->m_graph).second; it++)
        this->m_graph[*it].clear();

      for(typename Workflow_graph_traits::edge_iterator 
              it = boost::edges(this->m_graph).first; it != boost::edges(this->m_graph).second; it++)
        this->m_graph[*it].edge_property->clear();

      Self::delete_options() ;
    }

    template <class Dummy>
    std::string  T_Module_based_workflow<Dummy>::get_name(void)const
    {
      return "T_Module_based_workflow";
    }

    template <class Dummy>
    void T_Module_based_workflow<Dummy>::run_loader(IO::Loader_base& loader, unsigned verbose, std::ostream& out)
    {
      if(verbose > 1)
      {
        if(this->m_is_colored_log)
          out << "\x1b[32;4m";
        out << "Statistics";
        if(this->m_is_colored_log)
          out << "\x1b[0m" << "\x1b[32m";
        out << ":"  << std::endl << std::flush;
      }
      bool b = loader.load(verbose, out);
      if(verbose > 1)
      {
        if(this->m_is_colored_log)
          out << "\x1b[0m";
        out << std::endl << std::flush;
      }
      if(!b)
        exit(EXIT_FAILURE);
    }

    template <class Dummy>
    void T_Module_based_workflow<Dummy>::run_module(Vertex u, unsigned verbose, std::ostream& out)
    {
      assert(this->is_module_vertex(u) && this->get_module(u).is_runnable());

      //To display a start and end to module run
      if(verbose > 0)
        out << "Starting module " << this->get_module(u).get_name() << "..." << std::endl << std::flush;

      if(verbose == 2)
        this->get_module(u).run(0, out);
      else{
        if(this->is_modules_collection_vertex(u) && this->m_quiet_collections)
          this->get_module(u).run(0, out);
        else
          this->get_module(u).run(verbose, out);
      }
      
      if(!this->is_modules_collection_vertex(u) || !this->m_quiet_collections){
        if(!this->is_logical_module_vertex(u) && !this->is_condition_module_vertex(u) && verbose > 1)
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
      }
      
      if(!this->m_report_at_end)
        if(!this->is_logical_module_vertex(u) && !this->is_condition_module_vertex(u) && this->is_to_be_reported(u))
        {
          if(verbose > 1)
          {
            if(this->m_is_colored_log)
              out << "\x1b[34m";
            out << "Report";
            if(this->m_is_colored_log)
              out << "\x1b[0m" << "\x1b[0m";
            out << "..."  << std::endl << std::endl << std::flush;
          }
	    
          std::string prefix = this->get_output_prefix();
          if(this->m_is_module_uid_prefix)
          {
            std::ostringstream oss;
            oss << "_" << this->m_module_uid_prefix << "_";
            prefix += oss.str();
            this->m_module_uid_prefix++;
          }
          this->get_module(u).report(prefix);
        }

      if(verbose > 0)
        out << "Ending module " << this->get_module(u).get_name() << "..." << std::endl << std::endl << std::flush;
    }

    template <class Dummy>
    void T_Module_based_workflow<Dummy>::run_vertex(Vertex u, unsigned verbose, std::ostream& out)
    {
      //run the module in the vertex, dump statistics, and report if necessary
      this->step_begin(u);
      this->run_module(u, verbose, out);
      this->step_end(u);

    }

    template <class Dummy>
    void T_Module_based_workflow<Dummy>::update_stack(Edge e, std::deque<Vertex>& vertices)
    {
      Vertex u = boost::source(e, this->m_graph);
      Vertex v = boost::target(e, this->m_graph);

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
      if(this->is_module_vertex(u))
      {
        this->m_graph[e].edge_property->run(this->get_module(u), this->get_module(v));
      }
	
      //push v if it is runnable
      if(this->get_module(v).is_runnable())
      {
        vertices.push_back(v);
      }
      
    }

    template <class Dummy>
    void T_Module_based_workflow<Dummy>::finalize_run(unsigned verbose, std::ostream& out)
    {
      if(verbose > 1)
      {
        if(this->m_is_colored_log)
          out << "\x1b[31;1m";
        out << "End Run";
        if(this->m_is_colored_log)
          out << "\x1b[0m";
        out << std::endl << std::endl << std::flush;
      }
      if(this->m_report_at_end)
      {
        for(typename std::set<Vertex>::const_iterator it = this->m_reports.begin(); it != this->m_reports.end(); it++)
        {
          if(verbose > 1)
          {
            if(this->m_is_colored_log)
              out << "\x1b[34m";
            out << "Report " << this->get_step_name(*it);
            if(this->m_is_colored_log)
              out << "\x1b[0m" << "\x1b[0m";
            out << "..."  << std::endl << std::endl << std::flush;
          }
          std::string prefix = this->get_output_prefix();
          if(this->m_is_module_uid_prefix)
          {
            std::ostringstream oss;
            oss << "_" << this->m_module_uid_prefix << "_";
            prefix += oss.str();
            this->m_module_uid_prefix++;
          }
          this->get_module(*it).report(prefix);
        }
      }
    }
    
    template <class Dummy>
    void T_Module_based_workflow<Dummy>::run(unsigned verbose, std::ostream& out)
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

        //The first out-flow of a condition module is followed iff the predicate returns true.
        if(this->is_condition_module_vertex(u))
        {
          typename Workflow_graph_traits::out_edge_iterator it = boost::out_edges(u, this->m_graph).first;
          if(!this->get_module(u)())
            it++;
          if(it != boost::out_edges(u, this->m_graph).second)
            this->update_stack(*it, vertices);
        }
        else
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
      if(this->verbose() > 1)
      {
        if(this->m_is_colored_log)
          out << "\x1b[32;4m";
        out << "General Statistics";
        if(this->m_is_colored_log)
          out << "\x1b[0m\x1b[32m";
        out << ":"  << std::endl;
      }
      if(this->verbose() > 1)
        this->print_time_summary();
      if(this->verbose() > 1)
      {
        if(this->m_is_colored_log)
          out << "\x1b[0m";
        out << std::endl;
      }
    }

    //   template <class Dummy>
    //   bool
    //   T_Module_based_workflow<Dummy>::check_options(std::string& message)const
    //   {
    //     for(unsigned i = 0; i < this->get_number_of_loaders(); i++)
    // if(!this->get_loader(i).check_options(message))
    //   return false;
    //     for(typename Workflow_graph_traits::vertex_iterator it = boost::vertices(this->m_graph).first;  it != boost::vertices(this->m_graph).second; it++)
    // if(this->m_graph[*it].module != NULL)
    //   {
    //     if(!this->m_graph[*it].module->check_options(message))
    //       return false;
    //   }
    //     return true;
    //   }

    //XRT: THIS FUNCTION WAS ADDED TO ADD OPTIONS DIRECTLY FROM THE WORKFLOW
    template <class Dummy>
    void
    T_Module_based_workflow<Dummy>::add_options_xrt(boost::program_options::options_description* options, bool pre_module)
    {
      if(pre_module)
        Self::m_pre_module_optional_descriptions.push_back(options);
      else
        Self::m_post_module_optional_descriptions.push_back(options);
    }

    template <class Dummy>
    std::string 
    T_Module_based_workflow<Dummy>::get_output_prefix(void)const
    {
      std::string prefix;
      if(!this->is_implicit_output_prefix())
      {
        if(this->m_default_output_prefix.compare("") == 0)
          prefix = this->get_output_directory() + "/" + this->m_application_name + "_";
        else
          prefix = this->get_output_directory() + "/" + this->m_default_output_prefix  + "_";
      }
      else  
      {
        prefix = this->get_output_directory() + "/" + this->m_application_name + "_";
	  
        for(unsigned i = 0; i < this->get_number_of_loaders(); i++)
          prefix += this->get_loader(i).get_output_prefix();


        std::set<std::string> individual_prefixes;
        for(typename Workflow_graph_traits::vertex_iterator
                it = boost::vertices(this->m_graph).first;  it != boost::vertices(this->m_graph).second; it++)
          if(this->m_graph[*it].module != NULL)
          {
            std::string individual_prefix = this->m_graph[*it].module->get_output_prefix();
            if(individual_prefixes.find(individual_prefix) == individual_prefixes.end())
            {
              prefix += individual_prefix;
              individual_prefixes.insert(individual_prefix);
            }
          }
      }
      if(this->m_is_uid_prefix)
        prefix += "_" + this->m_uid_prefix + "_";
      
      return prefix;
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
      //close the graph since the last bracket closed the cluster Workflow, see graph property label writer
      out << "}" << std::endl;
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
          << "Version: " << SBL_VERSION_MAJOR << "." << SBL_VERSION_MINOR << "." << SBL_VERSION_PATCH << "." << std::endl;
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
      std::size_t i = p.find_first_of('.');
      while(i != std::string::npos)
      {
        p.replace(i, 1, "dot");
        i = p.find_first_of('.');
      }
      this->m_output_prefix = p;
    }

    template <class Dummy>
    void
    T_Module_based_workflow<Dummy>::add_output_prefix(const std::string& prefix)
    {
      std::string p = prefix;
      std::size_t i = p.find_first_of('.');
      while(i != std::string::npos)
      {
        p.replace(i, 1, "dot");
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
    bool T_Module_based_workflow<Dummy>::get_report_at_end(void)const
    {
      return this->m_report_at_end;
    }
                                           
    template <class Dummy>
    void 
    T_Module_based_workflow<Dummy>::make_default_options(void)
    { 
      Self::initialize_options("General Options");
      Self::get_options()->add_options()
          ("help,h",
              boost::program_options::bool_switch(&this->m_is_help)->default_value(false),
              "Print this help message.")
          ("config-file,c",
              boost::program_options::value<std::string>(&this->m_configuration_file),
              "Read options from a configuration file after those in command line.")
          ("workflow,w",
              boost::program_options::bool_switch(&this->m_print_workflow)->default_value(false),
              "Print the workflow of the application without any run.")
          ("verbose,v",
              boost::program_options::value<unsigned>(&this->m_verbose)->implicit_value(3)->default_value(0),
              "Dumps high level statistics:\n-- 0 (default) : no output gets printed on the console.\n-- 1 (run level): the program prints intermediate statistics on the tasks performed.\n-- 2 (final statistics): the program prints the final statistics.\n-- 3 (all, implicit behavior if -v is used): run level + final statistics.")
          ("log,l",
              boost::program_options::bool_switch(&this->m_is_log)->default_value(false),
              "Redirects the standard output into a log file (except for the help and the workflow). It sets the verbose level to final statistics, unless the verbose level is specified separately.")
          ("colored-log,C",
              boost::program_options::bool_switch(&this->m_is_colored_log)->default_value(false),
              "Color the log (red for module and loader names, green for statistics, blue for report).")
          ("directory-output,d",
              boost::program_options::value<std::string>(&this->m_output_directory)->default_value("."),
              "Output directory containing the output files (default is current).")
          ("output-prefix,o",
              boost::program_options::value<std::string>(&this->m_default_output_prefix)->default_value("")->implicit_value("IMPLICIT"),
              "Prefix to add to all output file names.")
          ("uid,u",
              boost::program_options::bool_switch(&this->m_is_uid_prefix)->default_value(false),
              "Add a unique identifier to file prefixes based on local time.")
          ("module-uid",
              boost::program_options::bool_switch(&this->m_is_module_uid_prefix)->default_value(false),
              "Add a unique identifier to file prefixes for each reported module.")
          // ("indices-from-1,i",
          //  boost::program_options::bool_switch(&SBL::IO::T_Index_wrapper<>::is_starting_at_1())->default_value(false),
          //  "Printed indices start from 1 rather than 0.")
          ("report-at-end,r",
              boost::program_options::bool_switch(&this->m_report_at_end)->default_value(false),
              "Make all reports at the end rather than at each step.")
          ("report-options",
              boost::program_options::bool_switch(&this->m_report_options)->default_value(false),
              "Creates a XML file listing the value of all options used for this run.")
          ("quiet-collection",
              boost::program_options::bool_switch(&this->m_quiet_collections)->default_value(false),
              "If set, collections of modules do not print any statistics during and after the run.");
      
    }

    template <class Dummy>
    void 
    T_Module_based_workflow<Dummy>::make_options(void)
    { 
      if(!Self::s_optional_modules_description.options().empty())
        Self::get_options()->add(Self::s_optional_modules_description);

      for(unsigned i = 0; i < this->get_number_of_loaders(); i++)
      {
        boost::program_options::options_description options = this->get_loader(i).add_options();
        if(!options.options().empty() && Self::get_options()->find_nothrow((*options.options().begin())->long_name(), false) == NULL)
          Self::get_options()->add(options);
      }

      //XRT: ADD THE PRE MODULE OPTIONS
      for(typename std::vector<boost::program_options::options_description*>::iterator
              it = Self::m_pre_module_optional_descriptions.begin();
          it != Self::m_pre_module_optional_descriptions.end(); it++)
        Self::get_options()->add(**it);
      
      for(typename Workflow_graph_traits::vertex_iterator
              it = boost::vertices(this->m_graph).first; it != boost::vertices(this->m_graph).second; it++)
        if(this->m_graph[*it].module != NULL)
        {
          boost::program_options::options_description options = this->m_graph[*it].module->add_options();
          if(!options.options().empty() && Self::get_options()->find_nothrow((*options.options().begin())->long_name(), false) == NULL)
            Self::get_options()->add(options);
        }

      //XRT: ADD THE POST MODULE OPTIONS
      for(typename std::vector<boost::program_options::options_description*>::iterator
              it = Self::m_post_module_optional_descriptions.begin();
          it != Self::m_post_module_optional_descriptions.end(); it++)
        Self::get_options()->add(**it);
      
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
    template <class OptionsVector>
    std::string 
    T_Module_based_workflow<Dummy>::get_option_names_list(const OptionsVector& options)
    {
      std::string option_names;
      for(unsigned i = 0; i < options.size(); i++)
      {
        option_names += "--" + options[i]->long_name() + "<br align=\"left\"/>";
      }

      return option_names;
    }

    template <class Dummy>
    std::string
    T_Module_based_workflow<Dummy>::get_option_names_list(Vertex u)
    {
      assert(!this->is_start_vertex(u) && !this->is_end_vertex(u));
      
      if(this->is_module_vertex(u) && !this->get_module(u).add_options().options().empty())
      {
        return this->get_option_names_list(this->get_module(u).add_options().options());
      }
      else
        return "";
    }

    template <class Dummy>
    void 
    T_Module_based_workflow<Dummy>::step_begin(Vertex u)
    {
      if(!this->is_logical_module_vertex(u) && !this->is_condition_module_vertex(u) && this->verbose() > 1 && !this->is_start_vertex(u) && !this->is_end_vertex(u))
      {
        if(this->m_is_colored_log)
          this->log() << "\x1b[31;1m";
        this->log() << this->get_step_name(u);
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
    double
    T_Module_based_workflow<Dummy>::get_time(Vertex u)const
    {
      if(this->m_times.find(u) != this->m_times.end())
        return this->m_times.find(u)->second;
      else
        return 0;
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
      this->log() << std::endl << "Times elapsed for computations (in seconds):" << std::endl;
      for(typename Workflow_graph_traits::vertex_iterator it = boost::vertices(this->m_graph).first;
          it != boost::vertices(this->m_graph).second; it++)
        if(!this->is_logical_module_vertex(*it) && !this->is_condition_module_vertex(*it) && !this->is_start_vertex(*it) && !this->is_end_vertex(*it))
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
    T_Module_based_workflow<Dummy>::is_condition_module_vertex(Vertex u)const
    {
      return this->is_module_vertex(u) && m_graph[u].module->is_condition_module();
    }
      
    template <class Dummy>   
    bool
    T_Module_based_workflow<Dummy>::is_modules_collection_vertex(Vertex u)const
    {
      return this->is_module_vertex(u) && m_graph[u].module->is_modules_collection();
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
    IO::Loader_base& 
    T_Module_based_workflow<Dummy>::get_loader(unsigned i)
    {
      assert(i < this->get_number_of_loaders() && boost::get<0>(this->m_loaders[i]) != NULL);
      return *boost::get<0>(this->m_loaders[i]);
    }

    template <class Dummy> 
    const IO::Loader_base& 
    T_Module_based_workflow<Dummy>::get_loader(unsigned i)const
    {
      assert(i < this->get_number_of_loaders() && boost::get<0>(this->m_loaders[i]) != NULL);
      return *boost::get<0>(this->m_loaders[i]);
    }

    template <class Dummy> 
    unsigned
    T_Module_based_workflow<Dummy>::get_number_of_loaders(void)const
    {
      return this->m_loaders.size();
    }
    
    template <class Dummy> 
    template <class Loader>
    Loader*
    T_Module_based_workflow<Dummy>::add_loader(Loader& loader, const std::string& name)
    {
      this->m_loaders.push_back(boost::make_tuple(&loader, name, false));

      return dynamic_cast<Loader*>(boost::get<0>(this->m_loaders.back()));
    }

    template <class Dummy> 
    template <class Loader>
    Loader*
    T_Module_based_workflow<Dummy>::add_loader(const std::string& name)
    {
      this->m_loaders.push_back(boost::make_tuple(new Loader(), name, true));

      return dynamic_cast<Loader*>(boost::get<0>(this->m_loaders.back()));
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

      Self::s_optional_modules_description.add_options()
          (option_name.c_str(),
              boost::program_options::bool_switch(&this->m_optional_modules_tags[u])->implicit_value(true)->default_value(false),
              option_helper.c_str());
    }

    template <class Dummy> 
    template <class Module1, class Module2, bool IsFirst>
    void
    T_Module_based_workflow<Dummy>::set_conjunction_module(SBL::Modules::Module_base* in, SBL::Modules::T_Module_conjunction<Module1, Module2>* out)
    {
      if(IsFirst)
      {
        Module1* module_1 = dynamic_cast<Module1*>(in);
        assert(module_1 != NULL);
        out->get_conjunction_1() = module_1;
      }
      else
      {
        Module2* module_2 = dynamic_cast<Module2*>(in);
        assert(module_2 != NULL);
        out->get_conjunction_2() = module_2;
      }
    }
    
    template <class Dummy> 
    template <class Module1, class Module2>
    typename T_Module_based_workflow<Dummy>::Vertex 
    T_Module_based_workflow<Dummy>::make_conjunction(Vertex u, Vertex v)
    {
      assert(!this->is_start_vertex(u) && !this->is_start_vertex(v));
      
      Vertex w = this->template register_module<SBL::Modules::T_Module_conjunction<Module1, Module2> >("AND");
      if(this->is_module_vertex(u))
        this->make_module_flow(u, w, &set_conjunction_module<Module1, Module2, true>);
      if(this->is_module_vertex(v))
        this->make_module_flow(v, w, &set_conjunction_module<Module1, Module2, false>);
      return w;
    }
    
    /* xfc april 2025: unused => commented out
    template <class Dummy> 
    template <class ModuleOut, class Predicate, class UpdateIfTrue>
    void
    T_Module_based_workflow<Dummy>::make_start_condition(const Predicate& P, Vertex v, const UpdateIfTrue& update_true, const std::string& predicate_name, const std::string& update_name)
    {
      Vertex if_vertex = this->template register_module<SBL::Modules::T_Module_condition<void, Predicate> >("IF : " + predicate_name);
      ((SBL::Modules::T_Module_condition<void, Predicate>&)this->get_module(if_vertex)).set_predicate(P);
      this->make_module_flow(if_vertex, v,
          SBL::Modules::T_Join_functor<SBL::Modules::T_Module_condition<void, Predicate>, ModuleOut>(update_true), "true");
      this->set_start_vertex(if_vertex);
    }
    
    template <class Dummy> 
    template <class ModuleOutTrue, class ModuleOutFalse, class Predicate, class UpdateIfTrue, class UpdateIfFalse>
    void
    T_Module_based_workflow<Dummy>::make_start_condition(const Predicate& P, Vertex v, const UpdateIfTrue& update_true, Vertex w, const UpdateIfFalse& update_false, const std::string& predicate_name, const std::string& update_name)
    {
      Vertex if_vertex = this->template register_module<SBL::Modules::T_Module_condition<void, Predicate> >("IF : " + predicate_name);
      ((SBL::Modules::T_Module_condition<void, Predicate>&)this->get_module(if_vertex)).set_predicate(P);
      this->make_module_flow(if_vertex, v,
          SBL::Modules::T_Join_functor<SBL::Modules::T_Module_condition<void, Predicate>, ModuleOutTrue>(update_true), "true");
      this->make_module_flow(if_vertex, w,
          SBL::Modules::T_Join_functor<SBL::Modules::T_Module_condition<void, Predicate>, ModuleOutFalse>(update_false), "false");
      this->set_start_vertex(if_vertex);
    }
    */
    
    template <class Dummy> 
    template <class ModuleIn, class ModuleOut, class Predicate, class UpdateIfTrue>
    void
    T_Module_based_workflow<Dummy>::make_condition(Vertex u, const Predicate& P, Vertex v, const UpdateIfTrue& update_true, const std::string& predicate_name, const std::string& update_name)
    {
      Vertex if_vertex = this->template register_module<SBL::Modules::T_Module_condition<ModuleIn, Predicate> >("IF : " + predicate_name);
      ((SBL::Modules::T_Module_condition<ModuleIn, Predicate>&)this->get_module(if_vertex)).set_predicate(P);
      this->make_module_flow(u, if_vertex, &SBL::Modules::T_Module_condition<ModuleIn, Predicate>::set_input_module, update_name);
      this->make_module_flow(if_vertex, v,
          SBL::Modules::T_Join_functor<SBL::Modules::T_Module_condition<ModuleIn, Predicate>, ModuleOut>(update_true), "true");
    }
    
    template <class Dummy> 
    template <class ModuleIn, class ModuleOutTrue, class ModuleOutFalse, class Predicate, class UpdateIfTrue, class UpdateIfFalse>
    void
    T_Module_based_workflow<Dummy>::make_condition(Vertex u, const Predicate& P, Vertex v, const UpdateIfTrue& update_true, Vertex w, const UpdateIfFalse& update_false, const std::string& predicate_name, const std::string& update_name)
    {
      Vertex if_vertex = this->template register_module<SBL::Modules::T_Module_condition<ModuleIn, Predicate> >("IF : " + predicate_name);
      ((SBL::Modules::T_Module_condition<ModuleIn, Predicate>&)this->get_module(if_vertex)).set_predicate(P);

      this->make_module_flow(u, if_vertex, &SBL::Modules::T_Module_condition<ModuleIn, Predicate>::set_input_module, update_name);
      this->make_module_flow(if_vertex, v,
          SBL::Modules::T_Join_functor<SBL::Modules::T_Module_condition<ModuleIn, Predicate>, ModuleOutTrue>(update_true), "true");
      this->make_module_flow(if_vertex, w,
          SBL::Modules::T_Join_functor<SBL::Modules::T_Module_condition<ModuleIn, Predicate>, ModuleOutFalse>(update_false), "false");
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
      if(!this->is_condition_module_vertex(u))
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
      assert(!this->is_logical_module_vertex(v) || boost::in_degree(v, this->m_graph) < 2);
      assert(!this->is_condition_module_vertex(u) || boost::out_degree(u, this->m_graph) < 2);

      Transformer* new_join = new Transformer(join);
      Edge e = boost::add_edge(u, v, this->m_graph).first;
      //this->m_graph[e].edge_property = new T_Edge_property<Transformer>(join);
      this->m_graph[e].edge_property = new T_Edge_property<Transformer>(boost::ref(new_join));
      
      if(!name.empty())
        this->set_edge_name(e, name);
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
      bool is_end_vertex_visited = false;
      if(boost::num_vertices(this->m_graph) == 1 && this->is_end_vertex(this->get_start_vertex()))
        is_end_vertex_visited = true;
      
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
            if(this->is_end_vertex(boost::target(*it, this->m_graph)))
              is_end_vertex_visited = true;
          }
      }
      
      if(is_end_vertex_visited)
      {
        if(visited.size() != boost::num_vertices(this->m_graph))
        {
          n = boost::num_vertices(this->m_graph) - visited.size();
          return false;
        }
      }
      else
      {
        if(visited.size()+1 != boost::num_vertices(this->m_graph))
        {
          n = boost::num_vertices(this->m_graph) - visited.size();
          return false;
        }
      }
      return true;
    }

    //! Check the following properties :
    //! -- the workflow is connected
    //! -- each module that is not logical or condition has exactly one input
    //! -- each logical operator has exactly two input
    //! -- each condition operator has exactly one input and one to two output
    template <class Dummy>    
    bool
    T_Module_based_workflow<Dummy>::
    is_valid_workflow(unsigned verbose, std::ostream& out)const
    {
      unsigned n;
      if(!this->is_connected_workflow(n))
      {
        if(verbose)
        {
          if(n > 1)
            out << "Error: workflow is not connected ! " << n << " vertices are not reachable !" << std::endl;
          else
            out << "Error: workflow is not connected ! " << n << " vertex is not reachable !" << std::endl << std::flush;
        }
        return false;
      }

      for(typename Workflow_graph_traits::vertex_iterator 
              it = boost::vertices(this->m_graph).first; it != boost::vertices(this->m_graph).second; it++)
      {
        if(this->is_start_vertex(*it) || this->is_end_vertex(*it))
          continue;
        if(this->is_logical_module_vertex(*it) && boost::in_degree(*it, this->m_graph) != 2)
        {
          if(verbose)
            out << "Error: " << *it << " is a logical operator with " << boost::in_degree(*it, this->m_graph) << " in-edges !" << std::endl << std::flush;
          return false;
        }
        if(this->is_condition_module_vertex(*it) && (boost::out_degree(*it, this->m_graph) > 2 || boost::out_degree(*it, this->m_graph) == 0))
        {
          if(verbose)
            out << "Error: " << *it << " is a condition operator and has " << boost::out_degree(*it, this->m_graph) << " out-edges !" << std::endl << std::flush;
          return false;
        }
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
      parser.allow_unregistered().options(*Self::get_options());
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

      //Read options from input file.
      if(this->m_configuration_file.compare("") != 0)
      {
        std::ifstream in(this->m_configuration_file.c_str());
        boost::program_options::store(boost::program_options::parse_config_file(in, *Self::get_options(), true), vm);
        in.close();
        boost::program_options::notify(vm); // recognized options
      }

    
      if(argc < 2 || this->is_help())
      {
        std::cout << this->get_helper() << std::endl;
        std::cout << *Self::get_options() << std::endl;
        exit(EXIT_SUCCESS);
      }
      
      if(this->m_is_uid_prefix)
      {
// local time with microsecond precision
#if __APPLE__
	auto now = std::chrono::system_clock::now();
	std::time_t in_time_t = std::chrono::system_clock::to_time_t(now); // conversion to std::time_t
	std::chrono::microseconds microseconds = 
	  std::chrono::duration_cast<std::chrono::microseconds>(now.time_since_epoch()) % std::chrono::seconds(1);
	std::ostringstream oss;
	oss << std::put_time(std::localtime(&in_time_t), "%Y%m%dT%H%M%S");
	oss << std::setw(6) << std::setfill('0') << microseconds.count();
	this->m_uid_prefix =  oss.str();  // Example: "20250718T164215123456"
#else	  
        this->m_uid_prefix = boost::posix_time::to_iso_string(boost::posix_time::microsec_clock::local_time());
#endif
        std::size_t pos = this->m_uid_prefix.find(".");
        if(pos != std::string::npos)
          this->m_uid_prefix = this->m_uid_prefix.replace(pos, 1, "");
      }
      if(this->m_print_workflow)
      {
        this->report(this->m_application_name + "_");
        std::cout << "For the workflow as pdf, run:\ndot -Tpdf " << this->m_application_name << "__workflow.dot -o " << this->m_application_name << "__workflow.pdf" << std::endl;
        exit(EXIT_SUCCESS);
      }

      std::string message;
      if(!this->check_options(message))
      {
        std::cerr  << message << std::endl;
        exit(EXIT_FAILURE);
      }

      this->open_log();  
      
      if(this->m_is_log && this->m_verbose == 0)
      {
        this->log() << "Verbose mode automatically set to 2" << std::endl;
        this->m_verbose = 2;
      }
      
      if(this->verbose())
      {
        this->log() << "Running: ";
        for(int i = 0; i < argc; i++)
          this->log() << " " << argv[i];
        this->log() << std::endl << std::endl;
      }
      
      if(this->m_report_options)
      {
        std::ofstream out((this->get_output_prefix() + "_options.xml").c_str());
        boost::archive::xml_oarchive* xml = new boost::archive::xml_oarchive(out);
        for(typename boost::program_options::variables_map::const_iterator it = vm.begin(); it != vm.end(); it++)
        {
          try{*xml & boost::serialization::make_nvp(it->first.c_str(), it->second.as<bool>());}catch(std::exception e){}
          try{*xml & boost::serialization::make_nvp(it->first.c_str(), it->second.as<int>());}catch(std::exception e){}
          try{*xml & boost::serialization::make_nvp(it->first.c_str(), it->second.as<unsigned>());}catch(std::exception e){}
          try{*xml & boost::serialization::make_nvp(it->first.c_str(), it->second.as<double>());}catch(std::exception e){}
          try{*xml & boost::serialization::make_nvp(it->first.c_str(), it->second.as<std::string>());}catch(std::exception e){}
        }

        delete xml;
        out.close();
      }
      
    }
    
    template <class Dummy>
    void T_Module_based_workflow<Dummy>::load(std::size_t i)
    {
      if(this->verbose() > 1)
      {
        if(this->m_is_colored_log)
          this->log() << "\x1b[31;1m";
        this->log() << boost::get<1>(this->m_loaders[i]);
        if(this->m_is_colored_log)
          this->log() << "\x1b[0m";
        this->log() << std::endl;
      }
      this->run_loader(this->get_loader(i), this->verbose(), this->log());
    }

    
    template <class Dummy>
    void T_Module_based_workflow<Dummy>::load(void)
    {

      //First, load the data
      for(std::size_t i = 0; i < this->get_number_of_loaders(); i++)
        this->load(i);

    }

    template <class Dummy>    
    void 
    T_Module_based_workflow<Dummy>::start(void)
    {
      if(!this->is_valid_workflow(true, std::cerr))
        return;
      this->log() << std::fixed;
      this->run(this->verbose(), this->log());
      if(this->verbose())
        this->statistics(this->log());
    }

  }//end namespace Modules
}//end namespace SBL
