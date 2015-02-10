#ifndef _SBL_MODULES_CONFORMATIONAL_ENSEMBLE_REFERENCE_SAMPLES_MODULE_HPP_
#define _SBL_MODULES_CONFORMATIONAL_ENSEMBLE_REFERENCE_SAMPLES_MODULE_HPP_

#include <SBL/Modules/Module_base.hpp>

namespace SBL
{
  namespace Modules
  {

    //List of classes
    template<class ModuleTraits>
    class T_Conformational_ensemble_reference_samples_module;

    template<class ModuleTraits>
    class T_Conformational_ensemble_reference_samples_module: public SBL::Modules::Module_base
    {

    public:

      typedef T_Conformational_ensemble_reference_samples_module<ModuleTraits>         Self;

      typedef SBL::Modules::Module_base                                                Base;

      typedef typename ModuleTraits::Conformation                                      Conformation;
  
      //! \name Attributes
      //! @{

    private:

      //! Input maxima
      std::map<unsigned, Conformation>          m_maxima;

      //! Number of loaded references
      unsigned                                  m_nb_references;

      //! Output matches
      std::set<std::pair<unsigned, unsigned> >  m_matches;
  
      //! Parameter for the file containing the references
      static std::string                        s_reference_maxima_file;

      //! Parametere controlling the error on the matching of two conformations.
      static double                             s_epsilon;

      //! @}
      //! \name Constructors / Destructors
      //! @{

    public:

      // Third, re-implement the required functions, which are virtual in the base class

      //Construction by initializing the Base class: there is no argument given to
      //the constructor of the base class, meaning that there is no command line option associated to this module
      inline T_Conformational_ensemble_reference_samples_module(void);

      inline T_Conformational_ensemble_reference_samples_module(const Self& other);

      //! @}
      //! \name Input Accessors
      //! @{
    
    public:

      inline std::map<unsigned, Conformation>& get_maxima(void);

      //! @}
      //! \name Mandatory Requirements
      //! @{
    
    public:

      inline boost::program_options::options_description add_options(void)const;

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

      inline std::string get_output_prefix(void)const;

      inline void report(const std::string& prefix);

      //! @}
      //! \name Serialization
      //! @{    
    
    public:

      //Serialization
      template <class Archive>inline void serialize(Archive& ar, const unsigned BOOST_PFTO int version);

      //! @}
      //! \name Internal Methods
      //! @{    
    
    private:

      template <class InputIterator1, class InputIterator2, class OutputIterator>
      inline OutputIterator collect_common_conformations(InputIterator1 begin1, InputIterator1 end1,
							 InputIterator2 begin2, InputIterator2 end2,
							 OutputIterator out, bool verbose, std::ostream& log);

      //! @}

    };//end T_Conformational_ensemble_reference_samples_module

    //Implementation
  
    template<class ModuleTraits>
    std::string T_Conformational_ensemble_reference_samples_module<ModuleTraits>::s_reference_maxima_file = "";

    template<class ModuleTraits>
    double T_Conformational_ensemble_reference_samples_module<ModuleTraits>::s_epsilon = 0.00001;
  
    template<class ModuleTraits>
    T_Conformational_ensemble_reference_samples_module<ModuleTraits>::
    T_Conformational_ensemble_reference_samples_module(void)  
      : Base()
    {
    }
  
    template<class ModuleTraits>
    T_Conformational_ensemble_reference_samples_module<ModuleTraits>::
    T_Conformational_ensemble_reference_samples_module(const Self& other)  
      : Base() 
    {
    }
  
    template<class ModuleTraits>
    std::map<unsigned, typename T_Conformational_ensemble_reference_samples_module<ModuleTraits>::Conformation>&
    T_Conformational_ensemble_reference_samples_module<ModuleTraits>::
    get_maxima(void)
    {
      return this->m_maxima;
    }
  
    template<class ModuleTraits>
    boost::program_options::options_description
    T_Conformational_ensemble_reference_samples_module<ModuleTraits>::
    add_options(void)const
    {
      boost::program_options::options_description options("Reference samples");
      options.add_options()
	("reference-samples", boost::program_options::value<std::string>(&Self::s_reference_maxima_file), "File listing refernce samples in Point_d format.")
	("identity-threshold", boost::program_options::value<double>(&Self::s_epsilon)->default_value(0.00001), "Threshold below which two conformations are considered identical for the considered distance (e.g. least-RMSD).");
      return options;
    }
  
    template<class ModuleTraits>
    void
    T_Conformational_ensemble_reference_samples_module<ModuleTraits>::
    run(bool verbose, std::ostream& out)
    {
      this->m_matches.clear();

      std::vector<typename ModuleTraits::Conformation> references;
      std::ifstream in(Self::s_reference_maxima_file.c_str());
      std::copy(std::istream_iterator<typename ModuleTraits::Conformation>(in), std::istream_iterator<typename ModuleTraits::Conformation>(), std::back_inserter(references));
      in.close();

      this->m_nb_references = references.size();

      this->collect_common_conformations(this->m_maxima.begin(), this->m_maxima.end(),
					 references.begin(), references.end(),
					 std::inserter(this->m_matches, this->m_matches.begin()), verbose, out);
    }
  
    template<class ModuleTraits>
    bool
    T_Conformational_ensemble_reference_samples_module<ModuleTraits>::
    is_runnable(void)const
    {
      return Self::s_reference_maxima_file.compare("") != 0 && !this->m_maxima.empty();
    }
  
    template<class ModuleTraits>
    void
    T_Conformational_ensemble_reference_samples_module<ModuleTraits>::
    statistics(std::ostream& out)
    {
      if(Self::s_reference_maxima_file.compare("") == 0)
	return;

      std::set<unsigned> first_indices;
      for(typename std::set<std::pair<unsigned, unsigned> >::const_iterator
	    it = this->m_matches.begin(); it != this->m_matches.end(); it++)
	first_indices.insert(it->first);
      std::set<unsigned> second_indices;
      for(typename std::set<std::pair<unsigned, unsigned> >::const_iterator 
	    it = this->m_matches.begin(); it != this->m_matches.end(); it++)
	second_indices.insert(it->second);

      out << "-- " << this->m_matches.size() << " common conformations between maxima and references."<< std::endl;
      out << "-- " << (this->m_maxima.size() - first_indices.size()) << " maxima not in references."<< std::endl;
      out << "-- " << (this->m_nb_references - second_indices.size()) << " references not in maxima."<< std::endl;
      
    }
  
    template<class ModuleTraits>
    T_Conformational_ensemble_reference_samples_module<ModuleTraits>*
    T_Conformational_ensemble_reference_samples_module<ModuleTraits>::
    clone(void)const
    {
      return new Self(*this);
    }
  
    template<class ModuleTraits>
    std::string
    T_Conformational_ensemble_reference_samples_module<ModuleTraits>::
    get_name(void)const
    {
      return "SBL::Modules::T_Conformational_ensemble_reference_samples_module";
    }

    template<class ModuleTraits>
    std::string
    T_Conformational_ensemble_reference_samples_module<ModuleTraits>::
    get_output_prefix(void)const
    {
      if(Self::s_reference_maxima_file.compare("") != 0)
	{
	  boost::filesystem::path path(Self::s_reference_maxima_file);
	  std::ostringstream prefix_oss;
	  prefix_oss << "_reference_maxima_"  << path.stem().string() << "_";
	  return prefix_oss.str();
	}
      else
	return "";
    }    
  
    template<class ModuleTraits>
    void
    T_Conformational_ensemble_reference_samples_module<ModuleTraits>::
    report(const std::string& prefix)
    {
      if(Self::s_reference_maxima_file.compare("") == 0)
	return;

      std::ofstream out((prefix + "_reference_matches.txt").c_str());

      for(typename std::set<std::pair<unsigned, unsigned> >::const_iterator
	    it = this->m_matches.begin(); it != this->m_matches.end(); it++)
	out << (*it).first << " " << (*it).second << std::endl;

      out.close();
      
    }

    template<class ModuleTraits>
    template <class Archive>
    inline void 
    T_Conformational_ensemble_reference_samples_module<ModuleTraits>:: 
    serialize(Archive& ar, const unsigned BOOST_PFTO int version) 
    {

      if(Self::s_reference_maxima_file.compare("") == 0)
	return;

      std::list<unsigned> indices;
      for(typename std::set<std::pair<unsigned, unsigned> >::const_iterator 
      	    it = this->m_matches.begin(); it != this->m_matches.end(); it++)
      	indices.push_back(it->second);

      unsigned nb_matched = this->m_matches.size();
      unsigned nb_maxima = this->m_maxima.size();
      ar & boost::serialization::make_nvp("nb_visited_minima", nb_maxima);
      ar & boost::serialization::make_nvp("nb_reference_minima", m_nb_references);
      ar & boost::serialization::make_nvp("common_minima", nb_matched);
      ar & boost::serialization::make_nvp("common_minima_indices", indices);


    }

    template<class ModuleTraits>
    template <class InputIterator1, class InputIterator2, class OutputIterator>
    OutputIterator 
    T_Conformational_ensemble_reference_samples_module<ModuleTraits>::
    collect_common_conformations(InputIterator1 begin1, InputIterator1 end1,
				 InputIterator2 begin2, InputIterator2 end2,
				 OutputIterator out, bool verbose, std::ostream& log)
    {
      typename ModuleTraits::Distance lrmsd;
      std::map<unsigned, std::vector<double> > lrmsd_map;
      boost::progress_display* show_progress_1 = NULL;
      if(verbose)
	{
	  log << "Collecting similar conformations..." << std::endl;
	  show_progress_1 = new boost::progress_display(std::distance(begin1, end1)*std::distance(begin2, end2), log);
	}
      for(InputIterator1 it = begin1; it != end1; it++)
	{
	  typename std::map<unsigned, std::vector<double> >::iterator row = lrmsd_map.insert(std::make_pair(it->first, std::vector<double>())).first;
	  for(InputIterator2 jt = begin2; jt != end2; jt++)
	    {
	      row->second.push_back(lrmsd(it->second, *jt));
	      if(verbose)
		++(*show_progress_1);
	    }
	}

      boost::progress_display* show_progress_2 = NULL;
      if(verbose)
	{
	  log << "Collecting similar conformations..." << std::endl;
	  show_progress_2 = new boost::progress_display(lrmsd_map.size()*lrmsd_map.begin()->second.size()*2, log);
	}
      for(typename std::map<unsigned, std::vector<double> >::const_iterator it = lrmsd_map.begin(); it != lrmsd_map.end(); it++)
	{
	  int min = -1;
	  for(unsigned j = 0; j < it->second.size(); j++)
	    {
	      if(verbose)
		++(*show_progress_2);
	      if(it->second[j] < Self::s_epsilon && (min < 0 || it->second[j] < it->second[min]))
		min = j;
	    }
	  if(min >= 0)
	    {
	      *out = std::make_pair(it->first, min);
	      out++;	
	    }
	}

      for(unsigned j = 0; j < lrmsd_map.begin()->second.size(); j++)
	{
	  typename std::map<unsigned, std::vector<double> >::const_iterator min = lrmsd_map.end();
	  for(typename std::map<unsigned, std::vector<double> >::const_iterator it = lrmsd_map.begin(); it != lrmsd_map.end(); it++)
	    {
	      if(verbose)
		++(*show_progress_2);
	      if(it->second[j] < Self::s_epsilon && (min == lrmsd_map.end() || it->second[j] < min->second[j]))
		min = it;
	    }
	  if(min != lrmsd_map.end())
	    {
	      *out = std::make_pair(min->first, j);
	      out++;	
	    }
	}
  
      return out;

    }
        
  }//end namespace Modules
  
}//end namespace SBL



#endif
