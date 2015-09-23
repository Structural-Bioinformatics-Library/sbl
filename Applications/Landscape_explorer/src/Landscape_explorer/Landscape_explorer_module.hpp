#ifndef _SBL_MODULES_LANDSCAPE_EXPLORER_MODULE_HPP_
#define _SBL_MODULES_LANDSCAPE_EXPLORER_MODULE_HPP_


#include <SBL/Modules/Module_base.hpp>
#include <SBL/Models/Sample_manipulators.hpp>
#include "Landscape_explorer.hpp"

namespace SBL
{
  namespace Modules
  {

    //List of classes
    template<class ModuleTraits>
    class T_Landscape_explorer_module;

    template<class ModuleTraits>
    class T_Landscape_explorer_module: public SBL::Modules::Module_base
    {

    public:

      typedef T_Landscape_explorer_module<ModuleTraits>        Self;
      
      typedef SBL::Modules::Module_base                        Base;
      
      typedef typename ModuleTraits::EL_sample                EL_sample;

      typedef typename ModuleTraits::Landscape_rep            Landscape_rep;
      
      typedef typename Landscape_rep::FT                      FT;
      
      typedef typename ModuleTraits::Sample_generator         Sample_generator;
      
      typedef typename ModuleTraits::Sample_selector          Sample_selector;
      
      typedef typename ModuleTraits::Sample_extender          Sample_extender;

      typedef typename ModuleTraits::Acceptance_test          Acceptance_test;

      typedef typename ModuleTraits::Stop_criterion           Stop_criterion;

      typedef T_Landscape_explorer<ModuleTraits>              Landscape_explorer;
      
      //Attributes

    private:

      Sample_generator    m_sample_gen;

      Sample_extender     m_extend;

      Sample_selector     m_select;

      Acceptance_test     m_accept;

      Stop_criterion      m_stop;

      Landscape_rep       m_landscape;

      Landscape_explorer  m_landscape_explorer;

      unsigned            m_nb_samples;

      static std::string  s_landscape_sampler_file_name;

      static std::string  s_quench;

      static std::string  s_mode;

      std::string         m_prefix;

    public:

      inline T_Landscape_explorer_module(void);

      inline T_Landscape_explorer_module(const Self& other);

      //! @}
      //! \name Input Accessors
      //! @{
    
    public:
      
      //! @}
      //! \name Mandatory Requirements
      //! @{
    
    public:

      //! \copydoc SBL::Modules::Module_base::run
      inline void run(unsigned verbose, std::ostream& out);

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

      inline boost::program_options::options_description add_options(void)const;

      inline bool check_options(std::string& message)const;

      inline std::string get_output_prefix(void)const;

      inline void report(const std::string& prefix);

      //! @}
      //! \name Accessors
      //! @{
    
    public:
      
      inline Sample_extender& get_extender(void)
      {
	return this->m_extend;
      }

      inline Sample_selector& get_selector(void)
      {
	return this->m_select;
      }

      inline Acceptance_test& get_acceptor(void)
      {
	return this->m_accept;
      }

      inline Stop_criterion& get_stopper(void)
      {
	return this->m_stop;
      }

      inline unsigned& get_maximal_number_of_samples(void)
      {
	return this->m_nb_samples;
      }
      
      inline void set_prefix(const std::string& prefix)
      {
	this->m_prefix = prefix;
      }

    };//end T_Landscape_explorer_module

    //Implementation

    template<class ModuleTraits>
    std::string T_Landscape_explorer_module<ModuleTraits>::s_landscape_sampler_file_name = "";

    template<class ModuleTraits>
    std::string T_Landscape_explorer_module<ModuleTraits>::s_quench = "";

    template<class ModuleTraits>
    std::string T_Landscape_explorer_module<ModuleTraits>::s_mode = "";

    template<class ModuleTraits>
    T_Landscape_explorer_module<ModuleTraits>::
    T_Landscape_explorer_module(void)  
      : Base(),
	m_sample_gen(),
	m_extend(),
	m_select(),
	m_accept(),
	m_stop(),
	m_landscape(),
	m_landscape_explorer(this->m_select, this->m_extend, this->m_accept,this->m_stop, this->m_landscape),
	m_nb_samples(0)
    {
      this->m_select.set_sample_gen(this->m_sample_gen);
    }

    template<class ModuleTraits>
    T_Landscape_explorer_module<ModuleTraits>::
    T_Landscape_explorer_module(const Self& other)  
      : Base(),
	m_sample_gen(),
	m_extend(),
	m_select(),
	m_accept(),
	m_stop(),
	m_landscape(),
	m_landscape_explorer(this->m_select, this->m_extend, this->m_accept,this->m_stop, this->m_landscape),
	m_nb_samples(0)
    {
      this->m_select.set_sample_gen(this->m_sample_gen);
    }
  
    template<class ModuleTraits>
    void
    T_Landscape_explorer_module<ModuleTraits>::
    run(unsigned verbose, std::ostream& out)
    {
      this->m_accept.set_log(verbose, out);
      this->m_stop.set_log(verbose, out);
      this->m_select.set_log(verbose, out);
      this->m_extend.set_log(verbose, out);
      this->m_sample_gen.set_log(verbose, out);
      this->m_landscape.set_log(verbose, out);   
      this->m_landscape_explorer.set_log(verbose, out);
      this->m_landscape.set_prefix(m_prefix);   
      
      do
	{
	  // unsigned nb_samples = this->m_landscape.number_of_samples();
	  this->m_landscape_explorer.explore_landscape_unit();
	  if(verbose)
	    {
	      if(out == std::cout)
		{
		  out << "\33[2K\r#samples: " << this->m_landscape.number_of_samples();
		  if(this->m_landscape.number_of_samples() > 0)
		    out << ", last energy: " << SBL::Models::get_sample(this->m_landscape.get_last_sample()).get_height();
		  out << ", temperature: " << this->m_accept.get_temperature()
		      << ", displace delta: " << this->m_extend.get_displace_delta()
		      << std::flush;
		}
	      else
		{
		  out << "#samples: " << this->m_landscape.number_of_samples();
		  if(this->m_landscape.number_of_samples() > 0)
		    out << ", last energy: " << SBL::Models::get_sample(this->m_landscape.get_last_sample()).get_height();
		  out << ", temperature: " << this->m_accept.get_temperature()
		      << ", displace delta: " << this->m_extend.get_displace_delta()
		      << std::endl;
		}
	    }
	}
      while(!this->m_landscape_explorer.is_stopping());

      if(verbose)
	out << std::endl;
    }
	       
  template<class ModuleTraits>
  void
  T_Landscape_explorer_module<ModuleTraits>::
  statistics(std::ostream& out)
  {
  }
  
  template<class ModuleTraits>
  T_Landscape_explorer_module<ModuleTraits>*
  T_Landscape_explorer_module<ModuleTraits>::
  clone(void)const
  {
    return new Self(*this);
  }
  
  template<class ModuleTraits>
  std::string
  T_Landscape_explorer_module<ModuleTraits>::
  get_name(void)const
  {
    return "SBL::Modules::T_Landscape_explorer_module";
  }

  template <class ModuleTraits>
  boost::program_options::options_description
  T_Landscape_explorer_module<ModuleTraits>::
  add_options(void)const
  {
    boost::program_options::options_description options("Landscape Explorer");
    options.add_options()
      ("landscape-filename,L", boost::program_options::value<std::string>(&Self::s_landscape_sampler_file_name), "Load a landscape rep from file to perform analysis")
      ("quench,q", boost::program_options::value<std::string>(&Self::s_quench), "Quench all points issued from a sampling")
      ("mode,m", boost::program_options::value<std::string>(&Self::s_mode), "Operating mode: explore or connect");

  
    boost::program_options::options_description select_options("Sample Selector");
    this->m_select.set_options(select_options);
    options.add(select_options);

    boost::program_options::options_description gen_options("Sample Generator");
    this->m_sample_gen.set_options(gen_options);
    options.add(gen_options);
  
    boost::program_options::options_description stop_options("Stop Criterion");
    this->m_stop.set_options(stop_options);
    options.add(stop_options);

    boost::program_options::options_description accept_options("Acceptance Test");
    this->m_accept.set_options(accept_options);
    options.add(accept_options);

    return options;
  }

  template <class ModuleTraits>
  bool
  T_Landscape_explorer_module<ModuleTraits>::
  check_options(std::string& message)const
  {
    if(!this->m_select.check_options(message))
      return false;

    if(!this->m_sample_gen.check_options(message))
      return false;

    if(!this->m_stop.check_options(message))
      return false;

    if(!this->m_accept.check_options(message))
      return false;


    return true;
  }
    
  template<class ModuleTraits>
  std::string
  T_Landscape_explorer_module<ModuleTraits>::
  get_output_prefix(void)const
  {
    return "";
  }    
  
  template<class ModuleTraits>
  void
  T_Landscape_explorer_module<ModuleTraits>::
  report(const std::string& prefix)
  { 
    // std::string filename_min = prefix + "_minima.txt";
    // std::ofstream out_min(filename_min.c_str());
    // this->m_landscape.dump_mins(out_min);
    // out_min.close();

    // std::string filename_bin = prefix + "_samples.txt";
    // std::ofstream out_bin(filename_bin.c_str());

    std::string filename_land = prefix + "_landscape_sampler.xml";
    std::ofstream out_land(filename_land.c_str());


    //    typename ModuleTraits::Output_archive* ar_landscape = new  typename ModuleTraits::Output_archive(out_land, out_bin);
    typename ModuleTraits::Output_archive* ar_landscape = new  typename ModuleTraits::Output_archive(out_land);
    this->m_landscape.dump_xml(*ar_landscape);

    *ar_landscape << boost::serialization::make_nvp("extend", this->m_extend);
    *ar_landscape << boost::serialization::make_nvp("stop",   this->m_stop);
    *ar_landscape << boost::serialization::make_nvp("accept", this->m_accept);
    *ar_landscape << boost::serialization::make_nvp("select", this->m_select);

    delete ar_landscape;
    out_land.close();
    // out_bin.close();
  }

}//end namespace Modules
  
}//end namespace SBL


#endif
