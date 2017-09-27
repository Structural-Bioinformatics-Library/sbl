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
#ifndef _SBL_MODULES_MODULES_COLLECTION_HPP_
#define _SBL_MODULES_MODULES_COLLECTION_HPP_

/**
   \file Modules_collection.hpp

   \brief Base module from which any module should inherit.

   \author Frederic Cazals and Tom Dreyfus
 */

#ifndef _SBL_MODULES_MODULE_BASE_HPP_
#define _SBL_MODULES_MODULE_BASE_HPP_
#include <SBL/Modules/Module_base>
#endif

#ifndef _STL_VECTOR_
#define _STL_VECTOR_
#include <vector>
#endif

namespace SBL
{

  namespace Modules
  {

    //List of classes
    template <class Module, class SetIndividualInput>
    class T_Modules_collection;

    /**
       \sbl_add_package_main_class{Module_base, Modules_collection,
       Base module from which any module should inherit.,
       
       Requirements are...
       }
    */
    template <class Module, class SetIndividualInput>
    class T_Modules_collection : public SBL::Modules::Module_base
    {

      //Types

    public:

      typedef T_Modules_collection<Module, SetIndividualInput> Self;

      typedef SBL::Modules::Module_base                        Base;

      typedef typename std::vector<Module*>::iterator          Modules_iterator;

      //Attributes

    private:

      std::vector<Module*> m_modules;

      bool                 m_is_initialized;

    public:

      inline T_Modules_collection(void)
	: Base(),
	  m_is_initialized(false)
      {
	this->m_modules.push_back(new Module());
      }

      inline T_Modules_collection(const Self& other)
	: Base()
      {
	assert(false);
      }

      inline virtual ~T_Modules_collection(void)
      {
	for(unsigned i = 0; i < this->m_modules.size(); i++)
	  delete this->m_modules[i];
	this->m_modules.clear();
	this->m_is_initialized = false;
      }

      //! \name Collection Management
      //! @{

    public:

      Module* get_template_module(void)
      {
	return this->m_modules[0];
      }

      const Module* get_template_module(void)const
      {
	return this->m_modules[0];
      }

      unsigned get_number_of_modules(void)const
      {
	return this->m_modules.size();
      }

      Module* get_module(unsigned i)
      {
	assert(i < this->get_number_of_modules());
	return this->m_modules[i];
      }

      Modules_iterator modules_begin(void)
      {
	return this->m_modules.begin();
      }

      Modules_iterator modules_end(void)
      {
	return this->m_modules.end();
      }

      const Module* get_module(unsigned i)const
      {
	assert(i < this->get_number_of_modules());
	return this->m_modules[i];
      }

      template <class InputIterator>
      void set_individual_inputs(InputIterator begin, InputIterator end)
      {
	if(begin == end)
	  return;

	this->m_is_initialized = true;
	SetIndividualInput set_individual_input;
	InputIterator it = begin;
	set_individual_input(*this->get_template_module(), *it);
	it++;
	for(; it != end; it++)
	  {
	    this->m_modules.push_back(this->get_template_module()->clone(this->get_template_module()));
	    set_individual_input(*this->m_modules.back(), *it);	    
	  }
      }

      /*void set_report_mode(std::ios_base::openmode report_mode)
      {
	Base::set_report_mode(report_mode);
	}*/
                                                                                   

      //! @}
      //! \name Mandatory Requirements
      //! @{

    public:

      //! Runs the module following the input options.
      void run(unsigned verbose = 0, std::ostream& out = std::cout)
      {
	if(!this->m_is_initialized)
	  return;
	int n = this->get_number_of_modules();

#ifdef SBL_OPENMP
#pragma omp parallel for
#endif
	for(int i = 0; i < n; i++)
	  {
// #pragma omp master
// 	    {
	      if(verbose)
		out << "Running instance " << this->m_modules[i]->get_module_instance_name() << std::endl;
// 	    }
// #pragma omp atomic
	    this->m_modules[i]->run(verbose, out);
	  }
      }

      //! Reports high-level statistics on the module.
      void statistics(std::ostream& out)
      {
	if(!this->m_is_initialized)
	  return;
	for(unsigned i = 0; i < this->get_number_of_modules(); i++)
	  {
	    out << "Statistics for instance " << this->get_module(i)->get_module_instance_name() << std::endl;
	    this->get_module(i)->statistics(out);
	  }
      }
      
      //! Returns the name of the package.
      std::string get_name(void)const
      {
	return this->get_template_module()->get_name();
      }

      //! @}
      //! \name Optional Requirements
      //! @{

    public:

      //! Const access to the options' description of the module.
      boost::program_options::options_description add_options(void)const 
      {
      	return this->get_template_module()->add_options();
      }

      //! Checks that the input options' values are coherent.
      bool check_options(std::string& message)const
      {
	return this->get_template_module()->check_options(message);
      }

      //! Returns a prefix that concatains the input line options used when running the module.
      std::string get_output_prefix(void)const
      {
	return this->get_template_module()->get_output_prefix();
      }

      //! Reports the output and statistics in output files.
      void report(const std::string& prefix) 
      {
	if(!this->m_is_initialized)
	  return;
	for(unsigned i = 0; i < this->get_number_of_modules(); i++)
	  {
	    if(Base::get_report_mode() == std::ios_base::app)
	      {
		if(i == 0)
		  this->get_module(0)->set_report_mode(std::ios_base::out);
		else
		  this->get_module(i)->set_report_mode(std::ios_base::app);
		this->get_module(i)->report(prefix);
	      }
	    else
	      this->get_module(i)->report(prefix + "_" + this->get_module(i)->get_module_instance_name());
	  }
      }

    private:

      bool is_modules_collection(void)const
      {
	return true;
      }

      //! @}

    };//end class T_Modules_collection
    
  
  }//end namespace Modules

}//end namespace SBL

#endif
