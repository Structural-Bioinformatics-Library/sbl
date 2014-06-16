#ifndef _APPLICATION_MODULE_BASE_HPP_
#define _APPLICATION_MODULE_BASE_HPP_

/**
   \file Application_module_base.hpp

   \brief Application's module base declaring requirements for modules.

   \author Tom Dreyfus
 */

#ifndef _BOOST_PROGRAM_OPTIONS_HPP_
#define _BOOST_PROGRAM_OPTIONS_HPP_
#include <boost/program_options.hpp>
#endif

#ifndef _STL_STRING_
#define _STL_STRING_
#include <string>
#endif

#ifndef _STL_IOSTREAM_
#define _STL_IOSTREAM_
#include <iostream>
#endif

namespace SBL
{

  namespace Modules
  {

    //List of classes
    class Application_module_base;

    /**
       \addPackageComponent{Application_module_base, Application_module_base,
       Application's module base declaring requirements for modules.,
       
       Requirements are...
       }
    */
    class  Application_module_base
    {

      //Types

    public:

      typedef Application_module_base Self;

      //!Structure collecting the input data of a module (empty by default)
      struct Module_input
      {
	virtual void build(void)
	{
	}
      };

      //Attributes

    private:

      boost::program_options::options_description* m_description;

    public:

      inline Application_module_base(const std::string& module_display_name = "");

      inline ~Application_module_base(void);

      //! Const access to the options' description of the module.
      virtual const boost::program_options::options_description* get_options(void)const;

      //! Access to the options' description of the module.
      virtual boost::program_options::options_description* get_options(void);

      //! Check that the input options' values are coherent.
      virtual bool check_options(std::string& message)const;

      //! run the model following the input options.
      virtual void run(Module_input* input = NULL, bool verbose = true, std::ostream& out = std::cout);

      virtual std::string get_output_prefix(void)const;

      //! Report high-level statistics on the module.
      virtual void statistics(std::ostream& out);

      //! Report the output and statistics in output files.
      virtual void report(const std::string& prefix);

      //! @}

    };//end class Application_module_base

    //Implementation

    Application_module_base::
    Application_module_base(const std::string& module_display_name)
      : m_description(NULL)
    {
      if(module_display_name.compare("") != 0)
	m_description = new boost::program_options::options_description(module_display_name);
    }

    Application_module_base::
    ~Application_module_base(void)
    {
      if(m_description != NULL)
	delete m_description;
      m_description = NULL;
    }

    const boost::program_options::options_description* 
    Application_module_base::get_options(void)const
    {
      return this->m_description;
    }

    boost::program_options::options_description* 
    Application_module_base::get_options(void)
    {
      return this->m_description;
    }

    bool 
    Application_module_base::check_options(std::string& message)const
    {
      return true;
    }

    void 
    Application_module_base::run(Module_input* input, bool verbose, std::ostream& out)
    {
    }

    std::string 
    Application_module_base::get_output_prefix(void)const
    {
      return "";
    }

    void 
    Application_module_base::statistics(std::ostream& out)
    {
    }

    void 
    Application_module_base::report(const std::string& report)
    {

    }
    
  
  }//end namespace Modules

}//end namespace SBL

#endif
