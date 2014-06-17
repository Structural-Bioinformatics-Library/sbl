#ifndef _LOADER_BASE_HPP_
#define _LOADER_BASE_HPP_

/**
   \file Loader_base.hpp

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

namespace SBL
{

  namespace Modules
  {

    //List of classes
    class Loader_base;

    /**
       \addPackageComponent{Module_base, Loader_base,
       Application's module base declaring requirements for modules.,
       
       Requirements are...
       }
    */
    class  Loader_base
    {

      //Types

    public:

      typedef Loader_base Self;

      //!Structure collecting the input data of a module (empty by default)
      struct Module_input
      {
	virtual void build(void) = 0;
      };

      //Attributes

    protected:

      boost::program_options::options_description* m_description;

    public:

      inline Loader_base(const std::string& module_display_name = "");

      inline ~Loader_base(void);

      //! Const access to the options' description of the module.
      virtual const boost::program_options::options_description* get_options(void)const;

      //! Access to the options' description of the module.
      virtual boost::program_options::options_description* get_options(void);

      //! Check that the input options' values are coherent.
      virtual bool check_options(std::string& message)const;

      //! run the model following the input options.
      virtual bool load(bool verbose, std::ostream& out);

      virtual std::string get_output_prefix(void)const;

      //! @}

    };//end class Loader_base

    //Implementation

    Loader_base::
    Loader_base(const std::string& module_display_name)
      : m_description(NULL)
    {
      if(module_display_name.compare("") != 0)
	m_description = new boost::program_options::options_description(module_display_name);
    }

    Loader_base::
    ~Loader_base(void)
    {
      if(m_description != NULL)
	delete m_description;
      m_description = NULL;
    }

    const boost::program_options::options_description* 
    Loader_base::get_options(void)const
    {
      return this->m_description;
    }

    boost::program_options::options_description* 
    Loader_base::get_options(void)
    {
      return this->m_description;
    }

    bool 
    Loader_base::check_options(std::string& message)const
    {
      return true;
    }

    bool
    Loader_base::load(bool verbose, std::ostream& out)
    {
      return true;
    }

    std::string 
    Loader_base::get_output_prefix(void)const
    {
      return "";
    }
    
  
  }//end namespace Modules

}//end namespace SBL

#endif
