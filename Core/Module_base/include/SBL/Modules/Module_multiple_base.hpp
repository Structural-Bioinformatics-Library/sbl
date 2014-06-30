#ifndef _SBL_MODULES_MODULE_MULTIPLE_BASE_HPP_
#define _SBL_MODULES_MODULE_MULTIPLE_BASE_HPP_

/**
   \file Module_multiple_base.hpp

   \brief Application's module base declaring requirements for modules.

   \author Tom Dreyfus
 */

#ifndef _SBL_MODULES_MODULE_BASE_HPP_
#define _SBL_MODULES_MODULE_BASE_HPP_
#include <SBL/Modules/Module_base.hpp>
#endif

namespace SBL
{

  namespace Modules
  {

    //List of classes
    template <class ModuleInput, class ModuleSingle>
    class T_Module_multiple_base;

    /**
       \addPackageComponent{Module_base, Module_multiple_base,
       Application's module base declaring requirements for modules.,
       
       Requirements are...

       \tparam ModuleInput should define the methods get_name and get_number_of_inputs. One can use the build method for iterating
       }
    */
    template <class ModuleInput, class ModuleSingle>
    class T_Module_multiple_base : public SBL::Modules::Module_base
    {

      //Types

    public:

      typedef T_Module_multiple_base<ModuleInput, ModuleSingle> Self;

      typedef SBL::Modules::Module_base            Base;

      //Attributes

    private:

      ModuleSingle               m_module_base;

      std::vector<ModuleSingle*> m_modules;

      std::vector<std::string>   m_names;

    public:

      inline T_Module_multiple_base(void);

      inline T_Module_multiple_base(const ModuleSingle& module);

      inline ~T_Module_multiple_base(void);

      //! Const access to the options' description of the module.
      virtual const boost::program_options::options_description* get_options(void)const;

      //! Access to the options' description of the module.
      virtual boost::program_options::options_description* get_options(void);

      //! Check that the input options' values are coherent.
      virtual bool check_options(std::string& message)const;

      //! run the model following the input options.
      virtual void run(SBL::Modules::Module_input& input, bool verbose = true, std::ostream& out = std::cout);

      virtual std::string get_output_prefix(void)const;

      //! Report high-level statistics on the module.
      virtual void statistics(std::ostream& out);

      //! Report the output and statistics in output files.
      virtual void report(const std::string& prefix);

      inline unsigned get_number_of_modules(void)const;

      inline ModuleSingle& get_ith_module(unsigned i);

      inline const std::string& get_ith_name(unsigned i);

      //! @}

    };//end class T_Module_multiple_base

    //Implementation

    template <class ModuleInput, class ModuleSingle>
    T_Module_multiple_base<ModuleInput, ModuleSingle>::
    T_Module_multiple_base(void)
      : Base(),
	m_module_base()
    {
    }

    template <class ModuleInput, class ModuleSingle>
    T_Module_multiple_base<ModuleInput, ModuleSingle>::
    T_Module_multiple_base(const ModuleSingle& module)
      : Base(),
	m_module_base(module)
    {
    }

    template <class ModuleInput, class ModuleSingle>
    T_Module_multiple_base<ModuleInput, ModuleSingle>::
    ~T_Module_multiple_base(void)
    {
      for(unsigned i = 0; i < this->m_modules.size(); i++)
	delete this->m_modules[i];
      this->m_modules.clear();
    }

    template <class ModuleInput, class ModuleSingle>
    const boost::program_options::options_description* 
    T_Module_multiple_base<ModuleInput, ModuleSingle>::get_options(void)const
    {
      return this->m_module_base.get_options();
    }

    template <class ModuleInput, class ModuleSingle>
    boost::program_options::options_description* 
    T_Module_multiple_base<ModuleInput, ModuleSingle>::get_options(void)
    {
      return this->m_module_base.get_options();
    }

    template <class ModuleInput, class ModuleSingle>
    bool 
    T_Module_multiple_base<ModuleInput, ModuleSingle>::check_options(std::string& message)const
    {
      return this->m_module_base.check_options(message);
    }

    template <class ModuleInput, class ModuleSingle>
    void 
    T_Module_multiple_base<ModuleInput, ModuleSingle>::run(SBL::Modules::Module_input& input, bool verbose, std::ostream& out)
    {
      ModuleInput& input_spe = (ModuleInput&)input;
      for(unsigned i = 0; i < input_spe.get_number_of_inputs(); i++)
	{
	  //do not build the first time since it was already in the manager 
	  if(i > 0)
	    input_spe.build();
	  this->m_names.push_back(input_spe.get_name());
	  this->m_modules.push_back(new ModuleSingle(this->m_module_base));
	  this->m_modules[i]->run(input_spe, verbose, out);
	}
    }

    template <class ModuleInput, class ModuleSingle>
    std::string 
    T_Module_multiple_base<ModuleInput, ModuleSingle>::get_output_prefix(void)const
    {
      return this->m_module_base.get_output_prefix();
    }

    template <class ModuleInput, class ModuleSingle>
    void 
    T_Module_multiple_base<ModuleInput, ModuleSingle>::statistics(std::ostream& out)
    {
      for(unsigned i = 0; i < this->m_modules.size(); i++)
	{
	  out << "Statistics for " << this->m_names[i] << ": " << std::endl; 
	  this->m_modules[i]->statistics(out);
	}
    }

    template <class ModuleInput, class ModuleSingle>
    void 
    T_Module_multiple_base<ModuleInput, ModuleSingle>::report(const std::string& prefix)
    {
      for(unsigned i = 0; i < this->m_modules.size(); i++)
	this->m_modules[i]->report(prefix + "_" + this->m_names[i] + "_");
    }

    template <class ModuleInput, class ModuleSingle>
    unsigned
    T_Module_multiple_base<ModuleInput, ModuleSingle>::get_number_of_modules(void)const
    {
      return this->m_modules.size();
    }

    template <class ModuleInput, class ModuleSingle>
    ModuleSingle&
    T_Module_multiple_base<ModuleInput, ModuleSingle>::get_ith_module(unsigned i)
    {
      assert(i < this->m_modules.size());
      return *this->m_modules[i];
    }

    template <class ModuleInput, class ModuleSingle>
    const std::string&
    T_Module_multiple_base<ModuleInput, ModuleSingle>::get_ith_name(unsigned i)
    {
      assert(i < this->m_modules.size());
      return this->m_names[i];
    }
  
  }//end namespace Modules

}//end namespace SBL

#endif
