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
#ifndef _SBL_MODULES_MODULE_DISJUNCTION_HPP_
#define _SBL_MODULES_MODULE_DISJUNCTION_HPP_

/**
   \file Module_disjunction.hpp

   \brief Disjunction module linking two input modules or loaders with an and operator.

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
    template <class ModuleOrLoader1, class ModuleOrLoader2>
    class T_Module_disjunction;

    /**
       \sbl_add_package_main_class{Module_base, T_Module_disjunction,
       Disjunction module linking two input modules or loaders with an or operator.,
       
       Requirements are...
       }
    */
    template <class ModuleOrLoader1, class ModuleOrLoader2>
    class T_Module_disjunction : public SBL::Modules::Module_base
    {

      //Types

    public:

      typedef T_Module_disjunction<ModuleOrLoader1, ModuleOrLoader2> Self;
      
      typedef SBL::Modules::Module_base                              Base;

      //! \name Attributes
      //! @{

    private:

      ModuleOrLoader1* m_disjunction_1;

      ModuleOrLoader2* m_disjunction_2;

      //! \cond INTERNAL_PUBLIC_METHODS

      //! @}
      //! \name Constructors / Destructors
      //! @{

    public:

      inline T_Module_disjunction(void);

      inline T_Module_disjunction(const Self& other);

      inline ~T_Module_disjunction(void);

      //! \endcond

      //! @}
      //! \name Accessors
      //! @{

      //! Access to the first element of the disjunction.
      inline ModuleOrLoader1*& get_disjunction_1(void);

      //! Set the first element of the disjunction and reset the second one.
      inline void set_disjunction_1(ModuleOrLoader1* module);

      //! Access to the first element of the disjunction.
      inline ModuleOrLoader2*& get_disjunction_2(void);

      //! Set the second element of the disjunction and reset the first one.
      inline void set_disjunction_2(ModuleOrLoader2* module);
      

      //! @}
      //! \name Mandatory Requirements
      //! @{
    
    public:

      //! \copydoc SBL::Modules::Module_base::run
      inline void run(bool verbose, std::ostream& out);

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

      //! \copydoc SBL::Modules::Module_base::is_logical_module
      inline bool is_logical_module(void)const;

      //! @}

    };//end class Module_disjunction
  
    //Implementation

    //! \cond INTERNAL_PUBLIC_METHODS

    template <class ModuleOrLoader1, class ModuleOrLoader2>
    T_Module_disjunction<ModuleOrLoader1, ModuleOrLoader2>::
    T_Module_disjunction(void)
      : Base(),
	m_disjunction_1(NULL),
	m_disjunction_2(NULL)
    {
    }

    template <class ModuleOrLoader1, class ModuleOrLoader2>
    T_Module_disjunction<ModuleOrLoader1, ModuleOrLoader2>::
    T_Module_disjunction(const Self& other)
      : Base(),
	m_disjunction_1(NULL),
	m_disjunction_2(NULL)
    {
    }

    template <class ModuleOrLoader1, class ModuleOrLoader2>
    T_Module_disjunction<ModuleOrLoader1, ModuleOrLoader2>::
    ~T_Module_disjunction(void)
    {
    }

    //! \endcond

    template <class ModuleOrLoader1, class ModuleOrLoader2>
    ModuleOrLoader1*&
    T_Module_disjunction<ModuleOrLoader1, ModuleOrLoader2>::
    get_disjunction_1(void)
    {
      return this->m_disjunction_1;
    }

    template <class ModuleOrLoader1, class ModuleOrLoader2>
    void
    T_Module_disjunction<ModuleOrLoader1, ModuleOrLoader2>::
    set_disjunction_1(ModuleOrLoader1* module)
    {
      this->m_disjunction_1 = module;
      this->m_disjunction_2 = NULL;
    }

    template <class ModuleOrLoader1, class ModuleOrLoader2>
    ModuleOrLoader2*&
    T_Module_disjunction<ModuleOrLoader1, ModuleOrLoader2>::
    get_disjunction_2(void)
    {
      return this->m_disjunction_2;
    }

    template <class ModuleOrLoader1, class ModuleOrLoader2>
    void
    T_Module_disjunction<ModuleOrLoader1, ModuleOrLoader2>::
    set_disjunction_2(ModuleOrLoader2* module)
    {
      this->m_disjunction_2 = module;
      this->m_disjunction_1 = NULL;
    }

    template <class ModuleOrLoader1, class ModuleOrLoader2>
    void
    T_Module_disjunction<ModuleOrLoader1, ModuleOrLoader2>::
    run(bool verbose, std::ostream& out)
    {
    }

    template <class ModuleOrLoader1, class ModuleOrLoader2>
    bool
    T_Module_disjunction<ModuleOrLoader1, ModuleOrLoader2>::
    is_runnable(void)const
    {
      return this->m_disjunction_1 != NULL || this->m_disjunction_2 != NULL;
    }

    template <class ModuleOrLoader1, class ModuleOrLoader2>
    void
    T_Module_disjunction<ModuleOrLoader1, ModuleOrLoader2>::
    statistics(std::ostream& out)
    {
    }

    template <class ModuleOrLoader1, class ModuleOrLoader2>
    T_Module_disjunction<ModuleOrLoader1, ModuleOrLoader2>*
    T_Module_disjunction<ModuleOrLoader1, ModuleOrLoader2>::
    clone(void)const
    {
      return new Self(*this);
    }

    template <class ModuleOrLoader1, class ModuleOrLoader2>
    std::string
    T_Module_disjunction<ModuleOrLoader1, ModuleOrLoader2>::
    get_name(void)const
    {
      return "SBL::Modules::T_Module_disjunction";
    }

    template <class ModuleOrLoader1, class ModuleOrLoader2>
    bool 
    T_Module_disjunction<ModuleOrLoader1, ModuleOrLoader2>::
    check_options(std::string& message)const
    {
      return Base::check_options(message);
    }

    template <class ModuleOrLoader1, class ModuleOrLoader2>
    std::string
    T_Module_disjunction<ModuleOrLoader1, ModuleOrLoader2>::
    get_output_prefix(void)const
    {
      return Base::get_output_prefix();
    }

    template <class ModuleOrLoader1, class ModuleOrLoader2>
    void
    T_Module_disjunction<ModuleOrLoader1, ModuleOrLoader2>::
    report(const std::string& prefix)
    {
      Base::report(prefix);
    }

    template <class ModuleOrLoader1, class ModuleOrLoader2>
    bool
    T_Module_disjunction<ModuleOrLoader1, ModuleOrLoader2>::
    is_logical_module(void)const
    {
      return true;
    }
  
  }//end namespace Modules

}//end namespace SBL

#endif
