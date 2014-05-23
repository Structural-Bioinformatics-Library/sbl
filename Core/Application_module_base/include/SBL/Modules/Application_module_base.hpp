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

      //! Const access to the options' description of the module.
      virtual const boost::program_options::options_description* get_options(void)const;

      //! Access to the options' description of the module.
      virtual boost::program_options::options_description* get_options(void);

      virtual std::string get_output_prefix(void)const;

      //! Check that the input options' values are coherent.
      virtual bool check_options(std::string& message)const;

      //! Report high-level statistics on the module.
      virtual void statistics(std::ostream& out);

      //! Report the output of the module in an output file.
      virtual void report(std::ostream& out);

      //! @}

    };//end class Application_module_base

    //Implementation

    const boost::program_options::options_description* 
    Application_module_base::get_options(void)const
    {
      return NULL;
    }

    boost::program_options::options_description* 
    Application_module_base::get_options(void)
    {
      return NULL;
    }

    std::string 
    Application_module_base::get_output_prefix(void)const
    {
      return "";
    }

    bool 
    Application_module_base::check_options(std::string& message)const
    {
      return true;
    }

    void 
    Application_module_base::statistics(std::ostream& out)
    {
    }

    void 
    Application_module_base::report(std::ostream& out)
    {
    }

    
  
  }//end namespace Modules

}//end namespace SBL

#endif
