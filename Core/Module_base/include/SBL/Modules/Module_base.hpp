// Copyright (c) 2008-2014 Inria Sophia Antipolis - Méditerranée (France).
// All rights reserved.
//
// This file is part of the STRUCTURAL BIOINFORMATICS LIBRARY (SBL, see http://sbl.inria.fr).
// Inria freely grants, for the duration of the copyright, the worldwide non-exclusive right
// to use this file for non-commercial research purposes only.
// This file remains at your institution and is not published, distributed, 
// or otherwise transferred or made available to other than institution employees
// and students involved in research under your supervision.
//
// NO COMMERCIAL USE, EXPLOITATION NOR DISTRIBUTION IS AUTHORIZED BY THIS LICENSE. 
// PLEASE CONTACT Inria IF SUCH USE IS DESIRED (sbl-contact@inria.fr).
//
// This file is provided "as is" and user undertakes to use the file on its own and entire liability. 
// Any express or implied warranties, including, but not limited to, the implied warranties of merchantability 
// and fitness for a particular purpose are disclaimed.
//
// You should have received a copy of the license along with SBL (see LICENSE.txt). 
// If not, see <http://sbl.inria.fr/license>
//
// Author(s)     : Frédéric Cazals <frederic.cazals@inria.fr>
//                 Tom Dreyfus <tom.dreyfus@inria.fr>
//                
//                
#ifndef _SBL_MODULES_MODULE_BASE_HPP_
#define _SBL_MODULES_MODULE_BASE_HPP_

/**
   \file Module_base.hpp

   \brief Base module from which any module should inherit.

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

#ifndef _STL_IOSTREAM_
#define _STL_IOSTREAM_
#include <iostream>
#endif

namespace SBL
{

  namespace Modules
  {

    //List of classes
    template <class Dummy>
    class T_Module_option_description;

    //List of classes
    class Module_base;

    /**
       \sbl_add_package_internal_class{Module_base, 

       \class T_Module_option_description

       \brief Base module from which any module should inherit.
       
       \details
       Requirements are...
       }
    */
    template <class Dummy = void>
    class T_Module_option_description
    {

    public:

      typedef T_Module_option_description<Dummy> Self;

    private:

      static boost::program_options::options_description* s_description;

    public:

      //! Access to the options' description of the module.
      static boost::program_options::options_description*& get_options(void) 
      {
	return Self::s_description;
      }

      static bool has_options(void) 
      {
	return Self::get_options() != NULL;
      }

      static void delete_options(void) 
      {
	if(Self::has_options())
	  delete Self::get_options();
	Self::get_options() = NULL;
      }

      static void initialize_options(const std::string& caption) 
      {
	if(!Self::has_options())
	  Self::get_options() = new boost::program_options::options_description(caption);
      }

      //! Virtual method for adding options to the module.
      virtual boost::program_options::options_description add_options(void)const 
      {
	return boost::program_options::options_description();
      }

      //! Checks that the input options' values are coherent.
      virtual bool check_options(std::string& message)const
      {
	return true;
      }

      //! Returns a prefix that concatains the input line options used when running the module.
      virtual std::string get_output_prefix(void)const
      {
	return "";
      }
      
    };

    template <class Dummy>
    boost::program_options::options_description*
    T_Module_option_description<Dummy>::s_description = NULL;
    

    /**
       \sbl_add_package_main_class{Module_base, Module_base,
       Base module from which any module should inherit.,
       
       Requirements are...
       }
    */
    class  Module_base : public T_Module_option_description<>
    {

      template <class Dummy>
      friend class T_Module_based_workflow;

      //Types

    public:

      typedef Module_base                   Self;

      typedef T_Module_option_description<> Base;

      //Attributes

    private:

      std::string              m_module_instance_name;

      std::ios_base::openmode m_report_mode;

    public:

      inline Module_base(void)
	: Base(),
	  m_module_instance_name(""),
	  m_report_mode(std::ios_base::out)
      {
      }

      inline virtual ~Module_base(void)
      {
      }

      //! \name Modules Management
      //! @{

    public:

      void set_module_instance_name(const std::string& module_instance_name)
      {
	this->m_module_instance_name = module_instance_name;
      }

      const std::string& get_module_instance_name(void)const
      {
	return this->m_module_instance_name;
      }

      void set_report_mode(std::ios_base::openmode report_mode)
      {
	this->m_report_mode = report_mode;
      }

      const std::ios_base::openmode get_report_mode(void)const
      {
	return this->m_report_mode;
      }

      //! @}
      //! \name Mandatory Requirements
      //! @{

    public:

      //! Runs the module following the input options.
      virtual void run(unsigned verbose = 0, std::ostream& out = std::cout) = 0;

      //! @}
      //! \name Optional Requirements
      //! @{

    public:
      
      //! Checks that all the input options were set
      virtual bool is_runnable(void)const {return true;}

      //! Reports high-level statistics on the module.
      virtual void statistics(std::ostream& out) {}

      //! Returns the name of the package.
      virtual std::string get_name(void)const {return "SBL::Modules::Module_base";}

      //! Reports the output and statistics in output files.
      virtual void report(const std::string& prefix) {}

      //! @}
      //! \name Others
      //! @{

    public:
      
      //! Clones the object using the copy constructor.
      template <class Self_>
      Self_* clone(const Self_* s)const{return new Self_();}

    protected:

      //! Checks that this module defines a logical operator.
      virtual bool is_logical_module(void)const {return false;}

      //! Checks that this module defines a condition operator.
      virtual bool is_condition_module(void)const {return false;}

      //! Only for condition modules, for returning the predicate value.
      virtual bool operator()(void) {return false;}

      //! Checks that this module defines a collection of modules.
      virtual bool is_modules_collection(void)const {return false;}

      //! @}

    };//end class Module_base
    
  
  }//end namespace Modules

}//end namespace SBL

#endif
