#ifndef _SBL_MODULES_CONFORMATIONAL_ENSEMBLE_REFERENCE_SAMPLES_MODULE_HPP_
#define _SBL_MODULES_CONFORMATIONAL_ENSEMBLE_REFERENCE_SAMPLES_MODULE_HPP_

#include <SBL/Modules/Module_base.hpp>

namespace SBL
{
  namespace Modules
  {

    //List of classes
    template<class ModuleInput, class ModuleTraits>
    class T_Conformational_ensemble_reference_samples_module;

    template<class ModuleInput, class ModuleTraits>
    class T_Conformational_ensemble_reference_samples_module: public SBL::Modules::Module_base
    {

    public:

      typedef SBL::Modules::Module_base                                                Base;
  
    private:

      //Attributes

    private:
  
      std::string                m_reference_maxima_file;

      double  m_epsilon;

      //output
      std::set<std::pair<unsigned, unsigned> >  m_matches;

      unsigned                                  m_nb_maxima;

      unsigned                                  m_nb_references;

    public:

      // Third, re-implement the required functions, which are virtual in the base class

      //Construction by initializing the Base class: there is no argument given to
      //the constructor of the base class, meaning that there is no command line option associated to this module
      inline T_Conformational_ensemble_reference_samples_module(void);

    private:

      template <class InputIterator1, class InputIterator2, class OutputIterator>
      inline OutputIterator collect_common_conformations(InputIterator1 begin1, InputIterator1 end1,
							 InputIterator2 begin2, InputIterator2 end2,
							 OutputIterator out, bool verbose, std::ostream& log);

    public:

      inline std::string get_output_prefix(void)const;

      //Reimplement the run method of the base class: the input argument has to be cast to the input type of this module.
      inline void run(SBL::Modules::Module_input& input, bool verbose, std::ostream& out);

      //Reimplement the statistics method of the base class
      inline void statistics(std::ostream& out);

      inline void report(const std::string& prefix);

      //Serialization
      template <class Archive>inline void serialize(Archive& ar, const unsigned BOOST_PFTO int version);
    };//end T_Conformational_ensemble_reference_samples_module

    //Implementation
  
    template<class ModuleInput, class ModuleTraits>
    T_Conformational_ensemble_reference_samples_module<ModuleInput, ModuleTraits>::
    T_Conformational_ensemble_reference_samples_module(void)  
      : Base("Reference samples"), 
	m_reference_maxima_file(""),
	m_epsilon(0.00001)
    {
      Base::get_options()->add_options()
	("reference-samples", boost::program_options::value<std::string>(&this->m_reference_maxima_file), "File listing refernce samples in Point_d format.")
	("identity-threshold", boost::program_options::value<double>(&this->m_epsilon)->default_value(0.00001), "Threshold below which two conformations are considered identical for the considered distance (e.g. least-RMSD).");
    }

    template<class ModuleInput, class ModuleTraits>
    template <class InputIterator1, class InputIterator2, class OutputIterator>
    OutputIterator 
    T_Conformational_ensemble_reference_samples_module<ModuleInput, ModuleTraits>::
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
	      if(it->second[j] < this->m_epsilon && (min < 0 || it->second[j] < it->second[min]))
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
	      if(it->second[j] < this->m_epsilon && (min == lrmsd_map.end() || it->second[j] < min->second[j]))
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
    
    template<class ModuleInput, class ModuleTraits>
    std::string
    T_Conformational_ensemble_reference_samples_module<ModuleInput, ModuleTraits>::
    get_output_prefix(void)const
    {
      if(this->m_reference_maxima_file.compare("") != 0)
	{
	  boost::filesystem::path path(this->m_reference_maxima_file);
	  std::ostringstream prefix_oss;
	  prefix_oss << "_reference_maxima_"  << path.stem().string() << "_";
	  return prefix_oss.str();
	}
      else
	return "";
    }    
  
    template<class ModuleInput, class ModuleTraits>
    void
    T_Conformational_ensemble_reference_samples_module<ModuleInput, ModuleTraits>::
    run(SBL::Modules::Module_input& input, bool verbose, std::ostream& out)
    {
      if(this->m_reference_maxima_file.compare("") == 0)
	return;

      this->m_matches.clear();

      ModuleInput& input_spe = (ModuleInput&)input;

      this->m_nb_maxima = input_spe.get_maxima().size();

      std::vector<typename ModuleTraits::Conformation> references;
      std::ifstream in(this->m_reference_maxima_file.c_str());
      std::copy(std::istream_iterator<typename ModuleTraits::Conformation>(in), std::istream_iterator<typename ModuleTraits::Conformation>(), std::back_inserter(references));
      in.close();

      this->m_nb_references = references.size();

      this->collect_common_conformations(input_spe.get_maxima().begin(), input_spe.get_maxima().end(),
					 references.begin(), references.end(),
					 std::inserter(this->m_matches, this->m_matches.begin()), verbose, out);
    }
  
    template<class ModuleInput, class ModuleTraits>
    void
    T_Conformational_ensemble_reference_samples_module<ModuleInput, ModuleTraits>::
    statistics(std::ostream& out)
    {
      if(this->m_reference_maxima_file.compare("") == 0)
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
      out << "-- " << (this->m_nb_maxima - first_indices.size()) << " maxima not in references."<< std::endl;
      out << "-- " << (this->m_nb_references - second_indices.size()) << " references not in maxima."<< std::endl;
      
    }
  
    template<class ModuleInput, class ModuleTraits>
    void
    T_Conformational_ensemble_reference_samples_module<ModuleInput, ModuleTraits>::
    report(const std::string& prefix)
    {
      if(this->m_reference_maxima_file.compare("") == 0)
	return;

      std::ofstream out((prefix + "_reference_matches.txt").c_str());

      for(typename std::set<std::pair<unsigned, unsigned> >::const_iterator
	    it = this->m_matches.begin(); it != this->m_matches.end(); it++)
	out << (*it).first << " " << (*it).second << std::endl;

      out.close();
      
    }

      template<class ModuleInput, class ModuleTraits>
    template <class Archive>
    inline void 
    T_Conformational_ensemble_reference_samples_module<ModuleInput,ModuleTraits>:: serialize(Archive& ar, const unsigned BOOST_PFTO int version) 
    {

      if(this->m_reference_maxima_file.compare("") == 0)
	return;

      std::list<unsigned> indices;
      // for(typename std::set<std::pair<unsigned, unsigned> >::const_iterator
      // 	    it = this->m_matches.begin(); it != this->m_matches.end(); it++)
      // 	first_indices.insert(it->first);
      // std::set<unsigned> second_indices;
      for(typename std::set<std::pair<unsigned, unsigned> >::const_iterator 
      	    it = this->m_matches.begin(); it != this->m_matches.end(); it++)
      	indices.push_back(it->second);

      unsigned nb_matched = this->m_matches.size();
      // out << "-- " << (this->m_nb_maxima - first_indices.size()) << " maxima not in references."<< std::endl;
      // out << "-- " << (this->m_nb_references - second_indices.size()) << " references not in maxima."<< std::endl;

      ar & boost::serialization::make_nvp("nb_visited_minima", m_nb_maxima);
      ar & boost::serialization::make_nvp("nb_reference_minima", m_nb_references);
      ar & boost::serialization::make_nvp("common_minima", nb_matched);
      ar & boost::serialization::make_nvp("common_minima_indices", indices);


    }

    
  }//end namespace Modules
  
}//end namespace SBL



#endif
