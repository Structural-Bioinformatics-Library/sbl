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
#ifndef _SBL_MODULES_MODULE_CONDITION_HPP_
#define _SBL_MODULES_MODULE_CONDITION_HPP_

/**
   \file Module_condition.hpp

   \brief Condition module for selecting one of two possible outflows.

   \author Frederic Cazals and Tom Dreyfus
 */

#ifndef _SBL_MODULES_MODULE_BASE_HPP_
#include <SBL/Modules/Modules_base.hpp>
#endif

namespace SBL
{

  namespace Modules
  {

    //List of classes
    template <class Module, class Predicate>
    class T_Module_condition;

    /**
       \sbl_add_package_main_class{Module_base, T_Module_condition,
       Condition module for selecting one of two possible outflows.,
       
       Requirements are...
       }
    */
    template <class Module, class Predicate>
    class T_Module_condition : public SBL::Modules::Module_base
    {

      //Types

    public:

      typedef T_Module_condition<Module, Predicate> Self;
      
      typedef SBL::Modules::Module_base             Base;

      //! \name Attributes
      //! @{

    private:

      Module*    m_module;

      Predicate* m_predicate;

      std::string m_predicate_name;

      //! \cond INTERNAL_PUBLIC_METHODS

      //! @}
      //! \name Constructors / Destructors
      //! @{

    public:

      inline T_Module_condition(void);

      inline T_Module_condition(const Self& other);

      inline ~T_Module_condition(void);

      //! \endcond

      //! @}
      //! \name Accessors
      //! @{

      //! Access to the input module.
      inline Module*& get_module(void);

      //! Access to the predicate.
      inline Predicate*& get_predicate(void);  

      //! Access the predicate name.
      inline const std::string& get_predicate_name(void)const;
      
      //! Set the predicate name.
      inline void set_predicate_name(const std::string& predicate_name);   

      //! @}
      //! \name Mandatory Requirements
      //! @{
    
    public:

      //! \copydoc SBL::Modules::Module_base::run
      inline void run(unsigned verbose, std::ostream& out);

      //! \copydoc SBL::Modules::Module_base::is_runnable
      inline bool is_runnable(void)const;

      //! \copydoc SBL::Modules::Module_base::statistics
      inline void statistics(std::ostream& out);

      //! \copydoc SBL::Modules::Module_base::clone
      inline Self* clone(void)const;

      //! \copydoc SBL::Modules::Module_base::get_name
      inline std::string get_name(void)const;

      //! @}
      //! \name Optional Requirements
      //! @{
    
    public:

      //! \copydoc SBL::Modules::Module_base::check_options
      inline bool check_options(std::string& message)const;

      //! \copydoc SBL::Modules::Module_base::get_output_prefix
      inline std::string get_output_prefix(void)const;

      //! \copydoc SBL::Modules::Module_base::report
      inline void report(const std::string& prefix);      

      //! Returns the predicate value.
      inline bool operator()(void);   

      //! \copydoc SBL::Modules::Module_base::is_condition_module
      inline bool is_condition_module(void)const;

      //! @}

    };//end class Module_condition
  
    //Implementation

    //! \cond INTERNAL_PUBLIC_METHODS

    template <class Module, class Predicate>
    T_Module_condition<Module, Predicate>::
    T_Module_condition(void)
      : Base(),
	m_module(NULL),
	m_predicate(NULL),
	m_predicate_name("no name")
    {
    }

    template <class Module, class Predicate>
    T_Module_condition<Module, Predicate>::
    T_Module_condition(const Self& other)
      : Base(),
	m_module(NULL),
	m_predicate(NULL),
	m_predicate_name("no name")
    {
    }

    template <class Module, class Predicate>
    T_Module_condition<Module, Predicate>::
    ~T_Module_condition(void)
    {
    }

    //! \endcond

    template <class Module, class Predicate>
    Module*&
    T_Module_condition<Module, Predicate>::
    get_module(void)
    {
      return this->m_module;
    }

    template <class Module, class Predicate>
    Predicate*&
    T_Module_condition<Module, Predicate>::
    get_predicate(void)
    {
      return this->m_predicate;
    }

    template <class Module, class Predicate>
    const std::string&
    T_Module_condition<Module, Predicate>::
    get_predicate_name(void)const
    {
      return this->m_predicate_name;
    }

    template <class Module, class Predicate>
    void
    T_Module_condition<Module, Predicate>::
    set_predicate_name(const std::string& predicate_name)
    {
      this->m_predicate_name = predicate_name;
    }

    template <class Module, class Predicate>
    bool
    T_Module_condition<Module, Predicate>::
    operator()(void)
    {
      return (*this->m_predicate)();
    }


    template <class Module, class Predicate>
    void
    T_Module_condition<Module, Predicate>::
    run(unsigned verbose, std::ostream& out)
    {
    }

    template <class Module, class Predicate>
    bool
    T_Module_condition<Module, Predicate>::
    is_runnable(void)const
    {
      return this->m_predicate != NULL;
    }

    template <class Module, class Predicate>
    void
    T_Module_condition<Module, Predicate>::
    statistics(std::ostream& out)
    {
    }

    template <class Module, class Predicate>
    T_Module_condition<Module, Predicate>*
    T_Module_condition<Module, Predicate>::
    clone(void)const
    {
      return new Self(*this);
    }

    template <class Module, class Predicate>
    std::string
    T_Module_condition<Module, Predicate>::
    get_name(void)const
    {
      return "SBL::Modules::T_Module_condition";
    }

    template <class Module, class Predicate>
    bool 
    T_Module_condition<Module, Predicate>::
    check_options(std::string& message)const
    {
      return Base::check_options(message);
    }

    template <class Module, class Predicate>
    std::string
    T_Module_condition<Module, Predicate>::
    get_output_prefix(void)const
    {
      return Base::get_output_prefix();
    }

    template <class Module, class Predicate>
    void
    T_Module_condition<Module, Predicate>::
    report(const std::string& prefix)
    {
      Base::report(prefix);
    }

    template <class Module, class Predicate>
    bool
    T_Module_condition<Module, Predicate>::
    is_condition_module(void)const
    {
      return true;
    }
  
  }//end namespace Modules

}//end namespace SBL

#endif
