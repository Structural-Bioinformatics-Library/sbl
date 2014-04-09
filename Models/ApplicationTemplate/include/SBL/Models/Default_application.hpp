#ifndef _SBL_MODELS_DEFAULT_APPLICATION_HPP_
#define _SBL_MODELS_DEFAULT_APPLICATION_HPP_

/** \file Default_application.hpp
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

#ifndef _BOOST_PROGRAM_OPTIONS_HPP_
#define _BOOST_PROGRAM_OPTIONS_HPP_
#include <boost/program_options.hpp>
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

  namespace Models
  {


    /**
       \addPackageComponent{ApplicationTemplate,
   
       \struct Default_application

       \brief Application class with basic command line options and variables for a default application.
       }
    */
    class Default_application
    {

      //! \name Attributes
      //! @{

    private: 

      boost::program_options::options_description m_description;

      std::string                                 m_application_name;

      bool                                        m_is_help;  

      unsigned                                    m_verbose;

      bool                                        m_is_log;

      std::ostream*                               m_log_file; 

      std::string                                 m_default_output_prefix;

      std::string                                 m_output_prefix;

      std::string                                 m_output_directory;

      CGAL::Timer                                 m_timer;

      std::vector<double>                         m_times;

      //! @}
      //! \name Constructors
      //! @{

    public:

      inline Default_application(const std::string& application_name);

      inline ~Default_application(void);

      //! @}
      //! \name Accessors
      //! @{

    public:

      inline bool is_help(void)const;

      inline unsigned verbose(void)const;

      inline bool is_implicit_output_prefix(void)const;

      inline std::string get_output_prefix(void)const;

      inline const std::string& get_output_directory(void)const;

      //timer

      inline double start_timer(void);

      inline double stop_timer(void);

      inline double reset_timer(void);

      inline unsigned get_number_of_time_steps(void)const;

      inline const double& get_time(unsigned i)const;

      inline double get_total_time(void)const;

      //log

      inline bool is_log(void)const;

      inline std::ostream& log(void);

      inline void open_log(void);

      inline void close_log(void);

      //options description

      inline const boost::program_options::options_description& get_options_description(void)const;

      inline boost::program_options::options_description& get_options_description(void);

      //! @}
      //! \name Query
      //! @{
    
    public:

      inline bool is_valid_options(std::string& message)const;

      //! @}
      //! \name Build Output Prefix
      //! @{
    
    public:

      inline void set_output_prefix(const std::string& prefix);

      inline void add_output_prefix(const std::string& prefix);
  
    };//end class Default_application

    //Implementation

    Default_application::Default_application(const std::string& application_name)
      : m_description("General Options"),
	m_application_name(application_name),
	m_log_file(NULL)
    {
      this->m_description.add_options()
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

    Default_application::~Default_application(void)
    {
      if(this->is_log())
	this->close_log();
    }

    bool Default_application::is_help(void)const
    {
      return this->m_is_help;
    }

    unsigned Default_application::verbose(void)const
    {
      return this->m_verbose;
    }

    bool Default_application::is_log(void)const
    {
      return this->m_is_log;
    }

    std::ostream& Default_application::log(void)
    {
      if(this->m_log_file == NULL)
	return std::cout;
      else
	return *this->m_log_file;
    }

    void Default_application::open_log(void)
    {
      if(this->is_log())
	{
	  if(this->m_log_file != NULL)
	    delete this->m_log_file;
	  this->m_log_file = NULL;
	  this->m_log_file = new std::ofstream((this->get_output_prefix() + "_log.txt").c_str());
	}
  
    }

    void Default_application::close_log(void)
    {
      if(this->is_log())
	{
	  if(this->m_log_file != NULL)
	    delete this->m_log_file;
	  this->m_log_file = NULL;
	}
    }

    bool Default_application::is_implicit_output_prefix(void)const
    {
      return this->m_default_output_prefix.compare("IMPLICIT") == 0;
    }

    std::string Default_application::get_output_prefix(void)const
    {
      if(!this->is_implicit_output_prefix())
	{
	  if(this->m_default_output_prefix.compare("") == 0)
	    return this->get_output_directory() + "/" + this->m_application_name + "_";
	  else
	    return this->get_output_directory() + "/" + this->m_default_output_prefix;
	}
      else  
	return this->get_output_directory() + "/" + this->m_application_name + "_" + this->m_output_prefix;
    }

    const std::string& Default_application::get_output_directory(void)const
    {
      return this->m_output_directory;
    }

    double Default_application::start_timer(void)
    {
      double t = this->m_timer.time();
      this->m_timer.start();
      return t;
    }

    double Default_application::stop_timer(void)
    {
      this->m_timer.stop();
      return this->m_timer.time();
    }

    double Default_application::reset_timer(void)
    {
      double t = this->m_timer.time();
      this->m_times.push_back(t);
      this->m_timer.reset();
      return t;
    }

    unsigned Default_application::get_number_of_time_steps(void)const
    {
      return this->m_times.size();
    }


    const double& Default_application::get_time(unsigned i)const
    {
      return this->m_times[i];
    }

    double Default_application::get_total_time(void)const
    {
      double t = 0;
      for(unsigned i  = 0; i < this->get_number_of_time_steps(); i++)
	t += this->get_time(i);
      return t;
    }
    
    const boost::program_options::options_description&
    Default_application::get_options_description(void)const
    {
      return this->m_description;
    }
    
    boost::program_options::options_description&
    Default_application::get_options_description(void)
    {
      return this->m_description;
    }

    bool Default_application::is_valid_options(std::string& message)const
    {
      return true;
    }

    void Default_application::set_output_prefix(const std::string& prefix)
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

    void Default_application::add_output_prefix(const std::string& prefix)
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

  }//end namespace Models

}//end namespace SBL


#endif
