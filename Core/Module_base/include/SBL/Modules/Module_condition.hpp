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

#ifndef _SBL_MODULES_JOIN_FUNCTOR_HPP_
#include <SBL/Modules/Join_functor.hpp>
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

      Module*    m_input_module;

      Predicate* m_predicate;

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
      //! \name Accessors / Modifiers
      //! @{

      //! Access to the input module.
      inline Module*& get_input_module(void);

      //! Access to the predicate.
      inline Predicate*& get_predicate(void);  

      //! Set the predicate.
      inline void set_predicate(const Predicate& predicate);  

      //! Method to make the flow between the input and this module
      static inline void set_input_module(Module* module_in, Self* other);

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

    private:

      //! Returns the predicate value.
      inline bool operator()(void);   

      //! \copydoc SBL::Modules::Module_base::is_condition_module
      inline bool is_condition_module(void)const;

      //! @}

    };//end class T_Module_condition

    template <class Predicate>
    class T_Module_condition<void, Predicate> : public SBL::Modules::Module_base
    {

      //Types

    public:

      typedef T_Module_condition<void, Predicate>   Self;
      
      typedef SBL::Modules::Module_base             Base;

      //! \name Attributes
      //! @{

    private:

      Predicate* m_predicate;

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
      //! \name Accessors / Modifiers
      //! @{

      //! Access to the predicate.
      inline Predicate*& get_predicate(void);  

      //! Set the predicate.
      inline void set_predicate(const Predicate& predicate);  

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

    private:

      //! Returns the predicate value.
      inline bool operator()(void);   

      //! \copydoc SBL::Modules::Module_base::is_condition_module
      inline bool is_condition_module(void)const;

      //! @}

    };//end class Module_condition

    template <class ModuleIn, class ModuleOut, class Predicate>
    class T_Join_functor<T_Module_condition<ModuleIn, Predicate>, ModuleOut>
      {
      public:
	typedef void   (*Updater)(ModuleIn*, ModuleOut*);
	typedef T_Join_functor<T_Module_condition<ModuleIn, Predicate>, ModuleOut> Self;
       	Updater m_updater;
	T_Join_functor(const Updater& updater)
	  : m_updater(updater)
       	{
       	}
	T_Join_functor(const Self& other)
	  : m_updater(other.m_updater)
       	{
       	}
      public:
	void operator()(T_Module_condition<ModuleIn, Predicate>* other, ModuleOut* out)
	{
	  this->m_updater(other->get_input_module(), out);
	}
      };
  
    //Implementation

    //! \cond INTERNAL_PUBLIC_METHODS

    template <class Module, class Predicate>
    T_Module_condition<Module, Predicate>::
    T_Module_condition(void)
      : Base(),
	m_input_module(NULL),
	m_predicate(new Predicate())
    {
    }

    template <class Module, class Predicate>
    T_Module_condition<Module, Predicate>::
    T_Module_condition(const Self& other)
      : Base(),
	m_input_module(NULL),
	m_predicate(new Predicate(other.m_predicate))
    {
    }

    template <class Module, class Predicate>
    T_Module_condition<Module, Predicate>::
    ~T_Module_condition(void)
    {
      if(this->m_predicate != NULL)
	delete this->m_predicate;
      this->m_predicate = NULL;
    }

    //! \endcond

    template <class Module, class Predicate>
    Module*&
    T_Module_condition<Module, Predicate>::
    get_input_module(void)
    {
      return this->m_input_module;
    }

    template <class Module, class Predicate>
    Predicate*&
    T_Module_condition<Module, Predicate>::
    get_predicate(void)
    {
      return this->m_predicate;
    }

    template <class Module, class Predicate>
    void
    T_Module_condition<Module, Predicate>::
    set_predicate(const Predicate& predicate)
    {
      if(this->m_predicate != NULL)
	delete this->m_predicate;
      this->m_predicate = new Predicate(predicate);
    }

    template <class Module, class Predicate>
    void
    T_Module_condition<Module, Predicate>::
    set_input_module(Module* module_in, Self* other)
    {
      other->m_input_module = module_in;
    }

    template <class Module, class Predicate>
    bool
    T_Module_condition<Module, Predicate>::
    operator()(void)
    {
      return (*this->m_predicate)(this->m_input_module);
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
  
    //! \cond INTERNAL_PUBLIC_METHODS
    template <class Predicate>
    T_Module_condition<void, Predicate>::
    T_Module_condition(void)
      : Base(),
	m_predicate(new Predicate())
    {
    }

    template <class Predicate>
    T_Module_condition<void, Predicate>::
    T_Module_condition(const Self& other)
      : Base(),
	m_predicate(new Predicate(other.m_predicate))
    {
    }

    template <class Predicate>
    T_Module_condition<void, Predicate>::
    ~T_Module_condition(void)
    {
      if(this->m_predicate != NULL)
	delete this->m_predicate;
      this->m_predicate = NULL;
    }

    //! \endcond

    template <class Predicate>
    Predicate*&
    T_Module_condition<void, Predicate>::
    get_predicate(void)
    {
      return this->m_predicate;
    }

    template <class Predicate>
    void
    T_Module_condition<void, Predicate>::
    set_predicate(const Predicate& predicate)
    {
      if(this->m_predicate != NULL)
	delete this->m_predicate;
      this->m_predicate = new Predicate(predicate);
    }

    template <class Predicate>
    bool
    T_Module_condition<void, Predicate>::
    operator()(void)
    {
      return (*this->m_predicate)();
    }


    template <class Predicate>
    void
    T_Module_condition<void, Predicate>::
    run(unsigned verbose, std::ostream& out)
    {
    }

    template <class Predicate>
    bool
    T_Module_condition<void, Predicate>::
    is_runnable(void)const
    {
      return this->m_predicate != NULL;
    }

    template <class Predicate>
    void
    T_Module_condition<void, Predicate>::
    statistics(std::ostream& out)
    {
    }

    template <class Predicate>
    std::string
    T_Module_condition<void, Predicate>::
    get_name(void)const
    {
      return "SBL::Modules::T_Module_condition";
    }

    template <class Predicate>
    bool 
    T_Module_condition<void, Predicate>::
    check_options(std::string& message)const
    {
      return Base::check_options(message);
    }

    template <class Predicate>
    std::string
    T_Module_condition<void, Predicate>::
    get_output_prefix(void)const
    {
      return Base::get_output_prefix();
    }

    template <class Predicate>
    void
    T_Module_condition<void, Predicate>::
    report(const std::string& prefix)
    {
      Base::report(prefix);
    }

    template <class Predicate>
    bool
    T_Module_condition<void, Predicate>::
    is_condition_module(void)const
    {
      return true;
    }
  
  }//end namespace Modules

}//end namespace SBL

#endif
