#ifndef _SBL_MODULES_MODULE_BASE_HPP_
#define _SBL_MODULES_MODULE_BASE_HPP_

/**
   \file Module_base.hpp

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
    class Module_input;
    class Module_base;

    /**
       \addPackageComponent{Module_base, Module_input,
       An empty class from each any input should be inherited,
       
       The input data should be defined in the inherited classes and accessible via accessors.
       A virtual biuld method allows to build the input if necessary before a run
       }
    */
    class Module_input
    {
    public:
      virtual void build(void)
      {
      }
    };

    /**
       \addPackageComponent{Module_base, Module_base,
       Application's module base declaring requirements for modules.,
       
       Requirements are...
       }
    */
    class  Module_base
    {

      //Types

    public:

      typedef Module_base Self;

      //Attributes

    private:

      boost::program_options::options_description* m_description;

    public:

      inline Module_base(const std::string& module_display_name = "");

      inline ~Module_base(void);

      //! Const access to the options' description of the module.
      virtual const boost::program_options::options_description* get_options(void)const;

      //! Access to the options' description of the module.
      virtual boost::program_options::options_description* get_options(void);

      //! Check that the input options' values are coherent.
      virtual bool check_options(std::string& message)const;

      //! run the model following the input options.
      virtual void run(Module_input& input, bool verbose = true, std::ostream& out = std::cout);

      //! run the model following the input options.
      virtual void run(bool verbose = true, std::ostream& out = std::cout);

      virtual std::string get_output_prefix(void)const;

      //! Report high-level statistics on the module.
      virtual void statistics(std::ostream& out);

      //! Report the output and statistics in output files.
      virtual void report(const std::string& prefix);

      //! @}

    };//end class Module_base

    //Implementation

    Module_base::
    Module_base(const std::string& module_display_name)
      : m_description(NULL)
    {
      if(module_display_name.compare("") != 0)
	m_description = new boost::program_options::options_description(module_display_name);
    }

    Module_base::
    ~Module_base(void)
    {
      if(m_description != NULL)
	delete m_description;
      m_description = NULL;
    }

    const boost::program_options::options_description* 
    Module_base::get_options(void)const
    {
      return this->m_description;
    }

    boost::program_options::options_description* 
    Module_base::get_options(void)
    {
      return this->m_description;
    }

    bool 
    Module_base::check_options(std::string& message)const
    {
      return true;
    }

    void 
    Module_base::run(Module_input& input, bool verbose, std::ostream& out)
    {
    }

    void 
    Module_base::run(bool verbose, std::ostream& out)
    {
    }

    std::string 
    Module_base::get_output_prefix(void)const
    {
      return "";
    }

    void 
    Module_base::statistics(std::ostream& out)
    {
    }

    void 
    Module_base::report(const std::string& report)
    {

    }
    
  
  }//end namespace Modules

}//end namespace SBL

#endif
