#ifndef _APPLICATION_OPTIONS_MANAGER_DEFAULT_HPP_
#define _APPLICATION_OPTIONS_MANAGER_DEFAULT_HPP_

/**
\file Application_options_manager_default.hpp

\brief As the name say...

\details blablabla
 */

#include <boost/program_options.hpp>
#include <time.h> 
#include <string>
#include <iostream>
#include <sstream>


//Implementation

struct Application_options_manager_default
{

  //! \name Functor
  //! @{

private: 

  std::string                           m_application_name;

  std::ostream*                         m_log_file;   

  std::string                           m_output_prefix;

  std::string                           m_output_directory;

  boost::program_options::variables_map m_vm;      

public:

  Application_options_manager_default(const std::string& application_name)
    : m_application_name(application_name),
      m_log_file(NULL),
      m_output_prefix(application_name),
      m_output_directory(".")
  {
  }

  ~Application_options_manager_default(void)
  {
    if(this->m_log_file != NULL)
      delete this->m_log_file;
  }

  //Help

public:

  bool is_help(void)const
  {
    return this->m_vm.count("help");
  }

  //Log

public:

  bool is_log(void)const
  {
    return this->m_vm.count("log");
  }

  std::ostream& log(void)
  {
    if(this->m_log_file == NULL)
      return std::cout;
    else
      return *this->m_log_file;
  }

  void open_log(void)
  {
    if(this->is_log())
      this->m_log_file = new std::ofstream((this->get_output_prefix() + ".log").c_str());
  }

  void close_log(void)
  {
    if(this->m_log_file != NULL)
      delete this->m_log_file;
  }

  //Verbose

public:

  bool is_verbose(void)const
  {
    return this->m_vm.count("verbose");
  }

  //Output Prefix

public:

  bool is_implicit_output_prefix(void)const
  {
    return this->m_output_prefix.compare("IMPLICIT") == 0;
  }

  //Output Directory

public:

  const std::string& get_output_directory(void)const
  {
    return this->m_output_directory;
  }

  //Variables Map

public:

  const boost::program_options::variables_map& get_variables_map(void)const
  {
    return this->m_vm;
  }

 //Parse Command Line

public:

  void parse_command_line(int argc, char*argv[],
			  boost::program_options::options_description& description)
  {  
    boost::program_options::store
      (boost::program_options::parse_command_line(argc, argv, description), 
       this->m_vm);
    boost::program_options::notify(this->m_vm);

    if(this->is_help())
      {
	std::cerr << description << std::endl;
	exit(EXIT_FAILURE);
      }
  }

 //Make description: reimplements this for adding options

public:

  //! Create the options for the command line parser
  virtual boost::program_options::options_description get_options_description(void)const
  {
    boost::program_options::options_description default_desc("Default");
    default_desc.add_options()
      ("help,h", "Print this help message")
      ("log,l", "Put the log in a file")
      ("verbose,v", "The application speaks a lot")
      ("directory-output,d", boost::program_options::value<std::string>(), "Output directory containing the output files (default is current)")
      ("output-prefix,o", boost::program_options::value<std::string>()->implicit_value("IMPLICIT"), "Output prefix to add to all file names");
   
    return default_desc;
  }

  virtual void set_options(void)
  {  
    if(this->get_variables_map().count("output-prefix"))
      this->m_output_prefix = this->get_variables_map()["output-prefix"].as<std::string>();
    if(this->get_variables_map().count("directory-output"))
      this->m_output_directory = this->get_variables_map()["directory-output"].as<std::string>();
  }

  virtual std::string get_output_prefix(void)const
  {
    if(!this->is_implicit_output_prefix())
      return this->get_output_directory() + "/" + this->m_application_name + this->m_output_prefix;
    
    std::string output_prefix = this->get_output_directory() + "/" + this->m_application_name;

    std::time_t timer;
    time(&timer);
    std::tm* date = localtime(&timer);
    std::ostringstream date_oss;
    date_oss << "_date_" << date->tm_mday << "_" << date->tm_mon << "_" << (date->tm_year-100);
    
    output_prefix += date_oss.str();
    if(this->is_log())
      output_prefix += "_l";
    if(this->is_verbose())
      output_prefix += "_v";

    return output_prefix;
  }

  virtual bool is_valid(std::string& message)const
  {
    return true;
  }
  
};//end struct Application_options_manager_default


#endif
