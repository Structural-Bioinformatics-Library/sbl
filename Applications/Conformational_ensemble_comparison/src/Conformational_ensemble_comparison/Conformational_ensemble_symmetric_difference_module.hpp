#ifndef _SBL_MODULES_CONFORMATIONAL_ENSEMBLE_SYMMETRIC_DIFFERENCE_MODULE_HPP_
#define _SBL_MODULES_CONFORMATIONAL_ENSEMBLE_SYMMETRIC_DIFFERENCE_MODULE_HPP_

#include <SBL/Modules/Module_base.hpp>

#include <boost/progress.hpp>

namespace SBL
{
  namespace Modules
  {

    //List of classes
    template<class ModuleTraits>
    class T_Conformational_ensemble_symmetric_difference_module;

    template<class ModuleTraits>
    class T_Conformational_ensemble_symmetric_difference_module: public SBL::Modules::Module_base
    {

    public:

      typedef T_Conformational_ensemble_symmetric_difference_module<ModuleTraits>         Self;

      typedef SBL::Modules::Module_base                                                Base;

      typedef typename ModuleTraits::Conformation                                      Conformation;
  
      //! \name Attributes
      //! @{

    private:

      std::vector<Conformation>*                m_source;

      std::vector<Conformation>*                m_target;

      //! Output matches
      std::set<std::pair<unsigned, unsigned> >  m_matches;
  
      //! Parametere controlling the error on the matching of two conformations.
      static double                             s_epsilon;

      //! @}
      //! \name Constructors / Destructors
      //! @{

    public:

      // Third, re-implement the required functions, which are virtual in the base class

      //Construction by initializing the Base class: there is no argument given to
      //the constructor of the base class, meaning that there is no command line option associated to this module
      inline T_Conformational_ensemble_symmetric_difference_module(void);

      inline T_Conformational_ensemble_symmetric_difference_module(const Self& other);

      //! @}
      //! \name Input Accessors
      //! @{
    
    public:

      inline std::vector<Conformation>*& get_source(void);

      inline std::vector<Conformation>*& get_target(void);

      //! @}
      //! \name Mandatory Requirements
      //! @{
    
    public:

      inline boost::program_options::options_description add_options(void)const;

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

      inline std::string get_output_prefix(void)const;

      inline void report(const std::string& prefix);

      //! @}
      //! \name Serialization
      //! @{    
    
    public:

      //! @}
      //! \name Internal Methods
      //! @{    
    
    private:

      template <class InputIterator1, class InputIterator2, class OutputIterator>
      inline OutputIterator collect_common_conformations(InputIterator1 begin1, InputIterator1 end1,
							 InputIterator2 begin2, InputIterator2 end2,
							 OutputIterator out, unsigned verbose, std::ostream& log);

      //! @}

    };//end T_Conformational_ensemble_symmetric_difference_module

    //Implementation

    template<class ModuleTraits>
    double T_Conformational_ensemble_symmetric_difference_module<ModuleTraits>::s_epsilon = 0.00001;
  
    template<class ModuleTraits>
    T_Conformational_ensemble_symmetric_difference_module<ModuleTraits>::
    T_Conformational_ensemble_symmetric_difference_module(void)  
      : Base(),
	m_source(NULL),
	m_target(NULL)
    {
    }
  
    template<class ModuleTraits>
    T_Conformational_ensemble_symmetric_difference_module<ModuleTraits>::
    T_Conformational_ensemble_symmetric_difference_module(const Self& other)  
      : Base(),
	m_source(other.m_source),
	m_target(other.m_target)
    {
    }
  
    template<class ModuleTraits>
    std::vector<typename T_Conformational_ensemble_symmetric_difference_module<ModuleTraits>::Conformation>*&
    T_Conformational_ensemble_symmetric_difference_module<ModuleTraits>::
    get_source(void)
    {
      return this->m_source;
    }
  
    template<class ModuleTraits>
    std::vector<typename T_Conformational_ensemble_symmetric_difference_module<ModuleTraits>::Conformation>*&
    T_Conformational_ensemble_symmetric_difference_module<ModuleTraits>::
    get_target(void)
    {
      return this->m_target;
    }
  
    template<class ModuleTraits>
    boost::program_options::options_description
    T_Conformational_ensemble_symmetric_difference_module<ModuleTraits>::
    add_options(void)const
    {
      boost::program_options::options_description options("Symmetric Difference");
      options.add_options()
	("identity-threshold", boost::program_options::value<double>(&Self::s_epsilon)->default_value(0.00001), "Threshold below which two conformations are considered identical for the considered distance (e.g. least-RMSD).");
      return options;
    }
  
    template<class ModuleTraits>
    void
    T_Conformational_ensemble_symmetric_difference_module<ModuleTraits>::
    run(unsigned verbose, std::ostream& out)
    {
      assert(this->m_source != NULL && this->m_target != NULL);
      this->m_matches.clear();

      this->collect_common_conformations(this->m_source->begin(), this->m_source->end(),
					 this->m_target->begin(), this->m_target->end(),
					 std::inserter(this->m_matches, this->m_matches.begin()), verbose, out);
    }
  
    template<class ModuleTraits>
    bool
    T_Conformational_ensemble_symmetric_difference_module<ModuleTraits>::
    is_runnable(void)const
    {
      return true;
    }
  
    template<class ModuleTraits>
    void
    T_Conformational_ensemble_symmetric_difference_module<ModuleTraits>::
    statistics(std::ostream& out)
    {
      std::set<unsigned> first_indices;
      for(typename std::set<std::pair<unsigned, unsigned> >::const_iterator
	    it = this->m_matches.begin(); it != this->m_matches.end(); it++)
	first_indices.insert(it->first);
      std::set<unsigned> second_indices;
      for(typename std::set<std::pair<unsigned, unsigned> >::const_iterator 
	    it = this->m_matches.begin(); it != this->m_matches.end(); it++)
	second_indices.insert(it->second);

      out << "-- " << this->m_matches.size() << " common conformations."<< std::endl;
      out << "-- " << (this->m_source->size() - first_indices.size()) << " conformations in first not in second ensemble."<< std::endl;
      out << "-- " << (this->m_target->size() - second_indices.size()) << " conformations in second not in first ensemble."<< std::endl;
      
    }
  
    template<class ModuleTraits>
    T_Conformational_ensemble_symmetric_difference_module<ModuleTraits>*
    T_Conformational_ensemble_symmetric_difference_module<ModuleTraits>::
    clone(void)const
    {
      return new Self(*this);
    }
  
    template<class ModuleTraits>
    std::string
    T_Conformational_ensemble_symmetric_difference_module<ModuleTraits>::
    get_name(void)const
    {
      return "SBL::Modules::T_Conformational_ensemble_symmetric_difference_module";
    }

    template<class ModuleTraits>
    std::string
    T_Conformational_ensemble_symmetric_difference_module<ModuleTraits>::
    get_output_prefix(void)const
    {
      return Base::get_output_prefix();
    }    
  
    template<class ModuleTraits>
    void
    T_Conformational_ensemble_symmetric_difference_module<ModuleTraits>::
    report(const std::string& prefix)
    {
      std::ofstream out((prefix + "_symmetric_difference.txt").c_str());

      for(typename std::set<std::pair<unsigned, unsigned> >::const_iterator
	    it = this->m_matches.begin(); it != this->m_matches.end(); it++)
	out << (*it).first << " " << (*it).second << std::endl;

      out.close();
      
    }

    template<class ModuleTraits>
    template <class InputIterator1, class InputIterator2, class OutputIterator>
    OutputIterator 
    T_Conformational_ensemble_symmetric_difference_module<ModuleTraits>::
    collect_common_conformations(InputIterator1 begin1, InputIterator1 end1,
				 InputIterator2 begin2, InputIterator2 end2,
				 OutputIterator out, unsigned verbose, std::ostream& log)
    {
      typename ModuleTraits::Distance lrmsd;
      std::vector<std::vector<double> > lrmsd_map;
      boost::progress_display* show_progress_1 = NULL;
      if(verbose)
	{
	  log << "Computing pairwise distances..." << std::endl;
	  show_progress_1 = new boost::progress_display(std::distance(begin1, end1)*std::distance(begin2, end2), log);
	}
      for(InputIterator1 it = begin1; it != end1; it++)
	{
	  lrmsd_map.push_back(std::vector<double>());
	  for(InputIterator2 jt = begin2; jt != end2; jt++)
	    {
	      lrmsd_map.back().push_back(lrmsd(*it, *jt));
	      if(verbose)
		++(*show_progress_1);
	    }
	}

      boost::progress_display* show_progress_2 = NULL;
      if(verbose)
	{
	  log << "Collecting similar conformations..." << std::endl;
	  show_progress_2 = new boost::progress_display(lrmsd_map.size()*lrmsd_map[0].size()*2, log);
	}
      for(unsigned i = 0; i < lrmsd_map.size(); i++)
	{
	  int min = -1;
	  for(unsigned j = 0; j < lrmsd_map[i].size(); j++)
	    {
	      if(verbose)
		++(*show_progress_2);
	      if(lrmsd_map[i][j] < Self::s_epsilon && (min < 0 || lrmsd_map[i][j] < lrmsd_map[i][min]))
		min = j;
	    }
	  if(min >= 0)
	    {
	      *out = std::make_pair(i, min);
	      out++;	
	    }
	}
      
      for(unsigned j = 0; j < lrmsd_map[0].size(); j++)
	{
	  int min = -1;
	  for(unsigned i = 0; i < lrmsd_map.size(); i++)
	    {
	      if(verbose)
		++(*show_progress_2);
	      if(lrmsd_map[i][j] < Self::s_epsilon && (min < 0 || lrmsd_map[i][j] < lrmsd_map[min][i]))
		min = i;
	    }
	  if(min >= 0)
	    {
	      *out = std::make_pair(min, j);
	      out++;	
	    }
	}
      
      return out;

    }
        
  }//end namespace Modules
  
}//end namespace SBL



#endif
