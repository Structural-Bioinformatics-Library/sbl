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
    class Module_base;

    /**
       \addPackageComponent{Module_base, Module_base,
       Base module from which any module should inherit.,
       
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

      std::string                                  m_module_instance_name;

      Self*                                        m_next_module;

    public:

      inline Module_base(const std::string& module_display_name = "")
	: m_description(NULL),
	  m_module_instance_name(""),
	  m_next_module(NULL)
      {
	if(module_display_name.compare("") != 0)
	  m_description = new boost::program_options::options_description(module_display_name);
      }

      inline virtual ~Module_base(void)
      {
	if(m_description != NULL) 
	  delete m_description;
	this->m_description = NULL;
	if(this->m_next_module != NULL)
	  delete this->m_next_module;
	this->m_next_module = NULL;
      }

      //! \name Next Modules Management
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

      bool has_next_module(void)const
      {
	return this->m_next_module != NULL;
      }

      Self* add_next_module(void)
      {
	Self* other = this->clone();
	this->m_next_module = other;
	other->m_next_module = NULL;
	return other;
      }

      Self* get_next_module(void)
      {
	return this->m_next_module;
      }

      //! @}
      //! \name Mandatory Requirements
      //! @{

    public:

      //! Runs the module following the input options.
      virtual void run(bool verbose = true, std::ostream& out = std::cout) = 0;

      //! Checks that all the input options were set
      virtual bool is_runnable(void)const = 0;

      //! Reports high-level statistics on the module.
      virtual void statistics(std::ostream& out) = 0;

      //! Clones the object using the copy constructor.
      virtual Self* clone(void)const = 0;

      //! Returns the name of the package.
      virtual std::string get_name(void)const = 0;

      //! @}
      //! \name Optional Requirements
      //! @{

    public:

      //! Const access to the options' description of the module.
      virtual const boost::program_options::options_description* get_options(void)const {return this->m_description;}

      //! Access to the options' description of the module.
      virtual boost::program_options::options_description*& get_options(void) {return this->m_description;}

      //! Checks that the input options' values are coherent.
      virtual bool check_options(std::string& message)const {return true;}

      //! Returns a prefix that concatains the input line options used when running the module.
      virtual std::string get_output_prefix(void)const {return "";}

      //! Reports the output and statistics in output files.
      virtual void report(const std::string& prefix) {}

      //! Checks that this module defiens a logical operator.
      virtual bool is_logical_module(void)const {return false;}

      //! @}

    };//end class Module_base
    
  
  }//end namespace Modules

}//end namespace SBL

#endif
