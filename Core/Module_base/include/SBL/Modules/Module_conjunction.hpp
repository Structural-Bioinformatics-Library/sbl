#pragma once

/**
   \file Module_conjunction.hpp

   \brief Conjunction module linking two input modules or loaders with an and operator.

   \author Frederic Cazals and Tom Dreyfus
 */

#include <SBL/Modules/Module_base.hpp>

namespace SBL {
  namespace Modules {

    //List of classes
    template <class ModuleOrLoader1, class ModuleOrLoader2>
    class T_Module_conjunction;

    /**
       \sbl_add_package_main_class{Module_base, T_Module_conjunction,
       Conjunction module linking two input modules or loaders with an and operator.,
       
       Requirements are...
       }
    */
    template <class ModuleOrLoader1, class ModuleOrLoader2>
    class T_Module_conjunction : public SBL::Modules::Module_base
    {

      //Types

    public:

      typedef T_Module_conjunction<ModuleOrLoader1, ModuleOrLoader2> Self;
      
      typedef SBL::Modules::Module_base                              Base;

      //! \name Attributes
      //! @{

    private:

      ModuleOrLoader1* m_conjunction_1;

      ModuleOrLoader2* m_conjunction_2;

      //! \cond INTERNAL_PUBLIC_METHODS

      //! @}
      //! \name Constructors / Destructors
      //! @{

    public:

      inline T_Module_conjunction(void);

      inline T_Module_conjunction(const Self& other);

      inline ~T_Module_conjunction(void);

      //! \endcond

      //! @}
      //! \name Accessors
      //! @{

      //! Access to the first element of the conjunction.
      inline ModuleOrLoader1*& get_conjunction_1(void);

      //! Access to the second element of the conjunction.
      inline ModuleOrLoader2*& get_conjunction_2(void);
      

      //! @}
      //! \name Mandatory Requirements
      //! @{
    
    public:

      //! \copydoc SBL::Modules::Module_base::run
      inline void run(unsigned verbose, std::ostream& out) override;

      //! \copydoc SBL::Modules::Module_base::is_runnable
      inline bool is_runnable(void) const override;

      //! \copydoc SBL::Modules::Module_base::statistics
      inline void statistics(std::ostream& out) override;

      //! \copydoc SBL::Modules::Module_base::get_name
      inline std::string get_name(void) const override;

      //! @}
      //! \name Optional Requirements
      //! @{
    
    public:

      //! \copydoc SBL::Modules::Module_base::check_options
      inline bool check_options(std::string& message) const override;

      //! \copydoc SBL::Modules::Module_base::get_output_prefix
      inline std::string get_output_prefix(void) const override;

      //! \copydoc SBL::Modules::Module_base::report
      inline void report(const std::string& prefix) override;

    private:

      //! \copydoc SBL::Modules::Module_base::is_logical_module
      inline bool is_logical_module(void) const override;

      //! @}

    };//end class Module_conjunction
  
    //Implementation

    //! \cond INTERNAL_PUBLIC_METHODS

    template <class ModuleOrLoader1, class ModuleOrLoader2>
    T_Module_conjunction<ModuleOrLoader1, ModuleOrLoader2>::
    T_Module_conjunction(void)
      : Base(),
	m_conjunction_1(NULL),
	m_conjunction_2(NULL)
    {
    }

    template <class ModuleOrLoader1, class ModuleOrLoader2>
    T_Module_conjunction<ModuleOrLoader1, ModuleOrLoader2>::
    T_Module_conjunction(const Self& other)
      : Base(),
	m_conjunction_1(NULL),
	m_conjunction_2(NULL)
    {
    }

    template <class ModuleOrLoader1, class ModuleOrLoader2>
    T_Module_conjunction<ModuleOrLoader1, ModuleOrLoader2>::
    ~T_Module_conjunction(void)
    {
    }

    //! \endcond

    template <class ModuleOrLoader1, class ModuleOrLoader2>
    ModuleOrLoader1*&
    T_Module_conjunction<ModuleOrLoader1, ModuleOrLoader2>::
    get_conjunction_1(void)
    {
      return this->m_conjunction_1;
    }

    template <class ModuleOrLoader1, class ModuleOrLoader2>
    ModuleOrLoader2*&
    T_Module_conjunction<ModuleOrLoader1, ModuleOrLoader2>::
    get_conjunction_2(void)
    {
      return this->m_conjunction_2;
    }

    template <class ModuleOrLoader1, class ModuleOrLoader2>
    void
    T_Module_conjunction<ModuleOrLoader1, ModuleOrLoader2>::
    run(unsigned verbose, std::ostream& out)
    {
    }

    template <class ModuleOrLoader1, class ModuleOrLoader2>
    bool
    T_Module_conjunction<ModuleOrLoader1, ModuleOrLoader2>::
    is_runnable(void)const
    {
      return this->m_conjunction_1 != NULL && this->m_conjunction_2 != NULL;
    }

    template <class ModuleOrLoader1, class ModuleOrLoader2>
    void
    T_Module_conjunction<ModuleOrLoader1, ModuleOrLoader2>::
    statistics(std::ostream& out)
    {
    }

    template <class ModuleOrLoader1, class ModuleOrLoader2>
    std::string
    T_Module_conjunction<ModuleOrLoader1, ModuleOrLoader2>::
    get_name(void)const
    {
      return "SBL::Modules::T_Module_conjunction";
    }

    template <class ModuleOrLoader1, class ModuleOrLoader2>
    bool 
    T_Module_conjunction<ModuleOrLoader1, ModuleOrLoader2>::
    check_options(std::string& message)const
    {
      return Base::check_options(message);
    }

    template <class ModuleOrLoader1, class ModuleOrLoader2>
    std::string
    T_Module_conjunction<ModuleOrLoader1, ModuleOrLoader2>::
    get_output_prefix(void)const
    {
      return Base::get_output_prefix();
    }

    template <class ModuleOrLoader1, class ModuleOrLoader2>
    void
    T_Module_conjunction<ModuleOrLoader1, ModuleOrLoader2>::
    report(const std::string& prefix)
    {
      Base::report(prefix);
    }

    template <class ModuleOrLoader1, class ModuleOrLoader2>
    bool
    T_Module_conjunction<ModuleOrLoader1, ModuleOrLoader2>::
    is_logical_module(void)const
    {
      return true;
    }
  
  }//end namespace Modules

}//end namespace SBL
