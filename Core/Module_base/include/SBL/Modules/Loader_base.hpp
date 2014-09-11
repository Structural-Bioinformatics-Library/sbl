#ifndef _SBL_MODULES_LOADER_BASE_HPP_
#define _SBL_MODULES_LOADER_BASE_HPP_

/**
   \file Loader_base.hpp

   \brief Base loader from which any loader should inherit.

   \author Frederic Cazals and Tom Dreyfus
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
       Base loader from which any loader should inherit.,
       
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

      inline Loader_base(const std::string& module_display_name = "")
	: m_description(NULL)
      {
	if(module_display_name.compare("") != 0)
	  m_description = new boost::program_options::options_description(module_display_name);
      }


      inline virtual ~Loader_base(void)
      {
	if(m_description != NULL)
	  delete m_description;
      }

      //! \name Mandatory Requirements
      //! @{

    public:

      //! Loads the data.
      virtual bool load(bool verbose, std::ostream& out) = 0;

      //! Checks that the input options' values are coherent.
      virtual bool check_options(std::string& message)const = 0;

      //! Returns a prefix that concatains the input line options used when running the module.
      virtual std::string get_output_prefix(void)const = 0;

      //! Return the name of the class itself.
      virtual std::string get_name(void)const = 0;

      //! @}
      //! \name Optional Requirements
      //! @{

    public:

      //! Const access to the options' description of the module.
      virtual const boost::program_options::options_description* get_options(void)const {return this->m_description;}

      //! Access to the options' description of the module.
      virtual boost::program_options::options_description*& get_options(void) {return this->m_description;}

      //! @}

    };//end class Loader_base
  
  }//end namespace Modules

}//end namespace SBL

#endif
