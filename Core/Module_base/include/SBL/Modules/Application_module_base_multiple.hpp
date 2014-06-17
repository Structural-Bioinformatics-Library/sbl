#ifndef _SBL_MODULES_APPLICATION_MODULE_BASE_MULTIPLE_HPP_
#define _SBL_MODULES_APPLICATION_MODULE_BASE_MULTIPLE_HPP_

/**
   \file Application_module_base_multiple.hpp

   \brief Application's module base declaring requirements for modules.

   \author Tom Dreyfus
 */

#ifndef _SBL_MODULES_APPLICATION_MODULE_BASE_HPP_
#define _SBL_MODULES_APPLICATION_MODULE_BASE_HPP_
#include <SBL/Modules/Application_module_base.hpp>
#endif

namespace SBL
{

  namespace Modules
  {

    //List of classes
    template <class ModuleSingle>
    class T_Application_module_base_multiple;

    /**
       \addPackageComponent{Application_module_base, Application_module_base_multiple,
       Application's module base declaring requirements for modules.,
       
       Requirements are...
       }
    */
    template <class ModuleSingle>
    class T_Application_module_base_multiple : public SBL::Modules::Application_module_base
    {

      //Types

    public:

      typedef T_Application_module_base_multiple<ModuleSingle> Self;

      typedef SBL::Modules::Application_module_base            Base;

      typedef typename ModuleSingle::Module_input              Module_input_base;

      struct Module_input;

      //Attributes

    private:

      ModuleSingle               m_module_base;

      std::vector<ModuleSingle*> m_modules;

      std::vector<std::string>   m_names;

    public:

      inline T_Application_module_base_multiple(const ModuleSingle& module = ModuleSingle());

      inline ~T_Application_module_base_multiple(void);

      //! Const access to the options' description of the module.
      virtual const boost::program_options::options_description* get_options(void)const;

      //! Access to the options' description of the module.
      virtual boost::program_options::options_description* get_options(void);

      //! Check that the input options' values are coherent.
      virtual bool check_options(std::string& message)const;

      //! run the model following the input options.
      virtual void run(typename Base::Module_input* input = NULL, bool verbose = true, std::ostream& out = std::cout);

      virtual std::string get_output_prefix(void)const;

      //! Report high-level statistics on the module.
      virtual void statistics(std::ostream& out);

      //! Report the output and statistics in output files.
      virtual void report(const std::string& prefix);

      inline unsigned get_number_of_modules(void)const;

      inline ModuleSingle& get_ith_module(unsigned i);

      inline const std::string& get_ith_name(unsigned i);

      //! @}

    };//end class T_Application_module_base_multiple

    //Implementation

    template <class ModuleSingle>
    struct T_Application_module_base_multiple<ModuleSingle>::
      Module_input : public Base::Module_input
    {

    private:

      Module_input_base               m_input_base;

      std::vector<std::pair<std::string, Module_input_base> >  m_inputs;

    public:

      inline Module_input(const Module_input_base& input_base)
	: m_input_base(input_base)
      {
      }

      inline unsigned get_number_of_inputs(void)const
      {
	return this->m_inputs.size();
      }

      inline const std::string& get_name(unsigned i)
      {
	assert(i < this->m_inputs.size());
	return this->m_inputs[i].first;
      }

      inline Module_input_base* get_input(unsigned i)
      {
	assert(i < this->m_inputs.size());
	return &this->m_inputs[i].second;
      }

      virtual void build(void)
      {
	this->m_input_base.build(std::back_inserter(this->m_inputs));
      }
    };//end struct Module_input

    template <class ModuleSingle>
    T_Application_module_base_multiple<ModuleSingle>::
    T_Application_module_base_multiple(const ModuleSingle& module)
      : Base(),
	m_module_base(module)
    {
    }

    template <class ModuleSingle>
    T_Application_module_base_multiple<ModuleSingle>::
    ~T_Application_module_base_multiple(void)
    {
      for(unsigned i = 0; i < this->m_modules.size(); i++)
	delete this->m_modules[i];
      this->m_modules.clear();
    }

    template <class ModuleSingle>
    const boost::program_options::options_description* 
    T_Application_module_base_multiple<ModuleSingle>::get_options(void)const
    {
      return this->m_module_base.get_options();
    }

    template <class ModuleSingle>
    boost::program_options::options_description* 
    T_Application_module_base_multiple<ModuleSingle>::get_options(void)
    {
      return this->m_module_base.get_options();
    }

    template <class ModuleSingle>
    bool 
    T_Application_module_base_multiple<ModuleSingle>::check_options(std::string& message)const
    {
      return this->m_module_base.check_options(message);
    }

    template <class ModuleSingle>
    void 
    T_Application_module_base_multiple<ModuleSingle>::run(typename Base::Module_input* input, bool verbose, std::ostream& out)
    {
      Module_input* input_spe = (Module_input*)input;
      for(unsigned i = 0; i < input_spe->get_number_of_inputs(); i++)
	{
	  this->m_names.push_back(input_spe->get_name(i));
	  this->m_modules.push_back(new ModuleSingle(this->m_module_base));
	  this->m_modules[i]->run(input_spe->get_input(i), verbose, out);
	}
    }

    template <class ModuleSingle>
    std::string 
    T_Application_module_base_multiple<ModuleSingle>::get_output_prefix(void)const
    {
      return this->m_module_base.get_output_prefix();
    }

    template <class ModuleSingle>
    void 
    T_Application_module_base_multiple<ModuleSingle>::statistics(std::ostream& out)
    {
      for(unsigned i = 0; i < this->m_modules.size(); i++)
	{
	  out << "Statistics for " << this->m_names[i] << ": " << std::endl; 
	  this->m_modules[i]->statistics(out);
	}
    }

    template <class ModuleSingle>
    void 
    T_Application_module_base_multiple<ModuleSingle>::report(const std::string& prefix)
    {
      for(unsigned i = 0; i < this->m_modules.size(); i++)
	this->m_modules[i]->report(prefix + "_" + this->m_names[i] + "_");
    }

    template <class ModuleSingle>
    unsigned
    T_Application_module_base_multiple<ModuleSingle>::get_number_of_modules(void)const
    {
      return this->m_modules.size();
    }

    template <class ModuleSingle>
    ModuleSingle&
    T_Application_module_base_multiple<ModuleSingle>::get_ith_module(unsigned i)
    {
      assert(i < this->m_modules.size());
      return *this->m_modules[i];
    }

    template <class ModuleSingle>
    const std::string&
    T_Application_module_base_multiple<ModuleSingle>::get_ith_name(unsigned i)
    {
      assert(i < this->m_modules.size());
      return this->m_names[i];
    }
  
  }//end namespace Modules

}//end namespace SBL

#endif
