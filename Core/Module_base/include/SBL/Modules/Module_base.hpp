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
    class Module_base;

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

      inline Module_base(const std::string& module_display_name = "")
	: m_description(NULL)
      {
	if(module_display_name.compare("") != 0)
	  m_description = new boost::program_options::options_description(module_display_name);
      }

      inline Module_base(const Self& other)
	: m_description(NULL)
      {
      }

      inline ~Module_base(void)
      {
	if(m_description != NULL) delete m_description;
      }

      //! Const access to the options' description of the module.
      virtual const boost::program_options::options_description* get_options(void)const {return this->m_description;}

      //! Access to the options' description of the module.
      virtual boost::program_options::options_description*& get_options(void) {return this->m_description;}

      //! Check that the input options' values are coherent.
      virtual bool check_options(std::string& message)const {return true;}

      //! Check that al the input options were set
      virtual bool is_runnable(void)const {return true;}

      //! run the model following the input options.
      virtual void run(bool verbose = true, std::ostream& out = std::cout) {}

      //! Reset all input data
      virtual void reset(void) {}

      virtual std::string get_output_prefix(void)const {return "";}

      //! Report high-level statistics on the module.
      virtual void statistics(std::ostream& out) {}

      //! Report the output and statistics in output files.
      virtual void report(const std::string& prefix) {}

      //! TODO: pure virtual methods sould be : clone, run, is_runnable and reset 
      virtual Self* clone(void)const {std::cout << "Base clone" << std::endl; return new Self(*this);}

      //! @}

    };//end class Module_base
    
  
  }//end namespace Modules

}//end namespace SBL

#endif
