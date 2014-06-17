#ifndef _SBL_MODULES_MODULE_MANAGER_BASE_HPP_
#define _SBL_MODULES_MODULE_MANAGER_BASE_HPP_

/** \file Module_manager_base.hpp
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

#ifndef _CGAL_TIMER_H_
#define _CGAL_TIMER_H_
#include <CGAL/Timer.h>
#endif

#ifndef _STL_TIME_H_
#define _STL_TIME_H_
#include <time.h> 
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

namespace SBL
{

  namespace Modules
  {

    /**
       \addPackageComponent{Module_base, Module_manager_base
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
    class Module_manager_base : public SBL::Modules::Module_base
    {
      //Types

    public:

      typedef Module_manager_base Self;

      typedef Module_base         Base;

      //! \name Attributes
      //! @{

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

      std::vector<SBL::Modules::Loader_base*>                           m_loaders;

      std::vector<SBL::Modules::Module_base*>                           m_modules;

      std::vector<SBL::Modules::Module_base::Module_input*>             m_inputs;

      std::vector<bool>                                                 m_is_reportings;

      //! @}
      //! \name Constructors
      //! @{

    public:

      //! Initialize this application with a name.
      inline Module_manager_base(const std::string& application_name = "no-application-name");

      //! Clear this application and close the log.
      inline ~Module_manager_base(void);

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

    public:

      //! Registers a loader into the manager: note that loaders are executed before the modules.
      inline void register_loader(Loader_base& loader);


      //! Registers a module with an input: note that modules are executed in a FIFO manner.
      template <class ModuleType>
      inline void register_module(ModuleType& module, const typename ModuleType::Module_input& input, 
			     const std::string& step_name = "", bool is_reporting = false);

      //! Registers a module without any input: note that modules are executed in a FIFO manner.
      inline void register_module(Module_base& module, const std::string& step_name = "", bool is_reporting = false);

      //! Parses the command line options and store the values of the options: the check_options method is called for all loaders and all modules.
      inline void parse_command_line(int argc, char *argv[]);

      inline void run(typename Base::Module_input& input, bool verbose, std::ostream& out);

      inline void run(bool verbose, std::ostream& out);

      inline void statistics(std::ostream& out);

      inline void report(const std::string& prefix);

      //! Runs the application by first running the laoders, then running the modules.
      inline void run_application(void);

      //! @}
  
    };//end class Module_manager_base

    //Implementation

    Module_manager_base::Module_manager_base(const std::string& application_name)
      : Base("General Options"),
	m_application_name(application_name),
	m_log_file(NULL),
	m_is_help(false)
    {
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

    Module_manager_base::~Module_manager_base(void)
    {
      if(this->is_log())
	this->close_log();
      for(unsigned i = 0; i < this->m_inputs.size(); i++)
	if(this->m_inputs[i] != NULL)
	  delete this->m_inputs[i];
      this->m_inputs.clear();
    }

    bool Module_manager_base::is_help(void)const
    {
      return this->m_is_help;
    }

    void Module_manager_base::add_helper(const std::string& helper)
    {
      this->m_helper += helper;
    }

    std::string Module_manager_base::get_helper(void)const
    {
      std::time_t rawtime;
      std::time(&rawtime);
      std::ostringstream oss;
      oss << this->m_helper << std::endl << std::endl
	  << "Copyright Inria / Algorithms - Biology - Structure, "
	  << (std::gmtime(&rawtime)->tm_year+1900) << "." << std::endl;
      return oss.str();
    }

    unsigned Module_manager_base::verbose(void)const
    {
      return this->m_verbose;
    }

    bool Module_manager_base::is_log(void)const
    {
      return this->m_is_log;
    }

    std::ostream& Module_manager_base::log(void)
    {
      if(this->m_log_file == NULL)
	return std::cout;
      else
	return *this->m_log_file;
    }

    void Module_manager_base::open_log(void)
    {
      if(this->is_log())
	{
	  if(this->m_log_file != NULL)
	    delete this->m_log_file;
	  this->m_log_file = NULL;
	  this->m_log_file = new std::ofstream((this->get_output_prefix() + "_log.txt").c_str());
	}
  
    }

    void Module_manager_base::close_log(void)
    {
      if(this->is_log())
	{
	  if(this->m_log_file != NULL)
	    delete this->m_log_file;
	  this->m_log_file = NULL;
	}
    }

    bool Module_manager_base::is_implicit_output_prefix(void)const
    {
      return this->m_default_output_prefix.compare("IMPLICIT") == 0;
    }

    std::string Module_manager_base::get_output_prefix(void)const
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
	    prefix += this->m_loaders[i]->get_output_prefix();
	  for(unsigned i = 0; i < this->m_modules.size(); i++)
	    prefix += this->m_modules[i]->get_output_prefix();
	  return prefix;
	}
    }

    const std::string& Module_manager_base::get_output_directory(void)const
    {
      return this->m_output_directory;
    }

    double Module_manager_base::start_timer(void)
    {
      double t = this->m_timer.time();
      this->m_timer.start();
      return t;
    }

    double Module_manager_base::stop_timer(void)
    {
      this->m_timer.stop();
      return this->m_timer.time();
    }

    double Module_manager_base::reset_timer(void)
    {
      double t = this->m_timer.time();
      this->m_times.push_back(t);
      this->m_timer.reset();
      return t;
    }

    unsigned Module_manager_base::get_number_of_time_steps(void)const
    {
      return this->m_times.size();
    }


    const double& Module_manager_base::get_time(unsigned i)const
    {
      assert(i > 0 && i <= this->m_times.size());
      return this->m_times[i - 1];
    }

    double Module_manager_base::get_total_time(void)const
    {
      double t = 0;
      for(unsigned i  = 1; i <= this->get_number_of_time_steps(); i++)
	t += this->get_time(i);
      return t;
    }
    void Module_manager_base::print_time_summary(void)
    {
      this->log() << std::endl << "Times elapsed for computations (in seconds):" << std::endl;
      for(unsigned i = 1; i <= this->m_step_names.size(); i++)
	this->log() << "-- " << this->get_step_name(i) << ": " << this->get_time(i) << std::endl;
      this->log() << "Total: " <<  this->get_total_time() << std::endl;
      
      
    }

    void Module_manager_base::add_step_name(const std::string& name)
    {
      this->m_step_names.push_back(name);
    }

    const std::string& Module_manager_base::get_step_name(unsigned i)const
    {
      assert(i > 0 && i <= this->m_step_names.size());
      return this->m_step_names[i - 1];
    }

    void Module_manager_base::step_begin(unsigned i)
    {
      if(this->verbose())
	this->log() << "Begin step " << i << ": " << this->get_step_name(i) << std::endl;
      this->start_timer();
    }

    void Module_manager_base::step_end(unsigned i)
    {
      this->stop_timer();
      this->reset_timer();
      if(this->verbose())
	this->log() << "End step " << i << std::endl << std::endl;
    }

    bool Module_manager_base::check_options(std::string& message)const
    {
      for(unsigned i = 0; i < this->m_loaders.size(); i++)
	if(!this->m_loaders[i]->check_options(message))
	  return false;
      for(unsigned i = 0; i < this->m_modules.size(); i++)
	if(!this->m_modules[i]->check_options(message))
	  return false;
      return true;
    }

    void Module_manager_base::set_output_prefix(const std::string& prefix)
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

    void Module_manager_base::add_output_prefix(const std::string& prefix)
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

    void Module_manager_base::register_loader(Loader_base& loader)
    {
      this->m_loaders.push_back(&loader);
      if(loader.get_options() != NULL)
	Base::get_options()->add(*loader.get_options());
    }

    template <class ModuleType>
    void Module_manager_base::register_module(ModuleType& module, const typename ModuleType::Module_input& input, 
					      const std::string& step_name, bool is_reporting)
    {
      this->m_modules.push_back(&module);
      this->m_inputs.push_back(new typename ModuleType::Module_input(input));
      this->m_step_names.push_back(step_name);
      if(module.get_options() != NULL)
	Base::get_options()->add(*module.get_options());
      this->m_is_reportings.push_back(is_reporting);
    }

    void Module_manager_base::register_module(Module_base& module, const std::string& step_name, bool is_reporting)
    {
      this->m_modules.push_back(&module);
      this->m_inputs.push_back(NULL);
      this->m_step_names.push_back(step_name);
      if(module.get_options() != NULL)
	Base::get_options()->add(*module.get_options());
      this->m_is_reportings.push_back(is_reporting);
    }

    void Module_manager_base::run(bool verbose, std::ostream& out)
    {
      for(unsigned i = 0; i < this->m_modules.size(); i++)
	{
	  this->step_begin(i + 1);
	  if(this->m_inputs[i] != NULL)
	    {
	      this->m_inputs[i]->build();
	      this->m_modules[i]->run(*this->m_inputs[i], verbose, out);
	    }
	  else
	    this->m_modules[i]->run(verbose, out);
	    
	  this->step_end(i + 1);	  
	}
    }

    void Module_manager_base::run(typename Base::Module_input& input, bool verbose, std::ostream& out)
    {
      this->run(verbose, out);
    }

    void  Module_manager_base::parse_command_line(int argc, char *argv[])
    {   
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

    void  Module_manager_base::statistics(std::ostream& out)
    {   
      if(this->verbose())
	{
	  out << "Statistics: " << std::endl;
	  for(unsigned i = 0; i < this->m_modules.size(); i++)
	    {
	      out << "Step " << (i+1) << ": " << this->m_step_names[i] << std::endl;
	      this->m_modules[i]->statistics(out);
	      out << std::endl;
	    }
	  this->print_time_summary();
	  out << std::endl;
	}
    }

    void Module_manager_base::report(const std::string& prefix)
    {
      for(unsigned i = 0; i < this->m_modules.size(); i++)
	if(this->m_is_reportings[i])
	  {
	    if(this->verbose())
	      this->log() << "Reporting output for step " << (i+1) << ": " << this->m_step_names[i] << std::endl;
	    this->m_modules[i]->report(prefix);
	  }
    }

    void Module_manager_base::run_application(void)
    {
      for(unsigned i = 0; i < this->m_loaders.size(); i++)
	if(!this->m_loaders[i]->load(this->verbose(), this->log()))
	  {
	    std::cerr << "Problem while loading files: exiting" << std::endl;
	    exit(EXIT_FAILURE);	    
	  }
      if(this->verbose())
	this->log() << std::endl;
      this->run(this->verbose(), this->log());
      this->statistics(this->log());
      this->report(this->get_output_prefix());
    }

  }//end namespace Modules

}//end namespace SBL


#endif
