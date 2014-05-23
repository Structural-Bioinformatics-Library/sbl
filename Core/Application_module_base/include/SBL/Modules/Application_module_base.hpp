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
      virtual const boost::program_options::options_description& get_options(void)const = 0;

      //! Access to the options' description of the module.
      virtual boost::program_options::options_description& get_options(void) = 0;

      virtual std::string get_output_prefix(void)const = 0;

      //! Check that the input options' values are coherent.
      virtual bool check_options(std::string& message)const = 0;

      //! Report high-level statistics on the module.
      virtual void statistics(std::ostream& out) = 0;

      //! Report the output of the module in an output file.
      virtual void report(std::ostream& out) = 0;

      //! @}

    };//end class Application_module_base
  
  }//end namespace Modules

}//end namespace SBL

#endif
