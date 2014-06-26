#include "MST_for_NNG_module.hpp"
#include "Sampling_diversity_assessment_module.hpp"

#include <SBL/Modules/Morse_theory_based_watershed_transform_module.hpp>

template<class Traits>
class T_Conformational_ensemble_analysis_module : public SBL::Modules::Module_base
{
public:

  typedef T_Conformational_ensemble_analysis_module<Traits> Self;

  typedef SBL::Modules::Module_base                         Base;
  
  typedef typename Traits::Graph                            Graph;

  struct Module_input;

  struct MST_for_NNG_module;

  struct Clustering_module;
  
  struct Sampling_diversity_assessment_module;

  MST_for_NNG_module m_mst_for_nng_module;

  Clustering_module  m_clustering_module;
  
  Sampling_diversity_assessment_module m_sampling_diversity_module;

  std::vector<char>  m_mode;

  inline T_Conformational_ensemble_analysis_module(void);

  inline void run(typename Base::Module_input& input, bool verbose, std::ostream& out);

  inline void statistics(std::ostream& out);

};//end T_Conformational_ensemble_analysis_module

//Implementation

template <class Traits>
struct T_Conformational_ensemble_analysis_module<Traits>::
  Module_input : public Base::Module_input
{
  Graph* G;
  std::vector<typename Traits::Conformation>* points;
  inline Module_input(void) : G(NULL) {}
}; 

template <class Traits>
struct T_Conformational_ensemble_analysis_module<Traits>::
  MST_for_NNG_module : public T_MST_for_NNG_module<Traits>
{
  struct Module_input : public T_MST_for_NNG_module<Traits>::Module_input
  {
    inline Module_input(Self::Module_input& cea_input)
    {T_MST_for_NNG_module<Traits>::Module_input::G = cea_input.G;}
  };
}; 

template <class Traits>
struct T_Conformational_ensemble_analysis_module<Traits>::
  Clustering_module : public SBL::Modules::T_Morse_theory_based_watershed_transform_module<Traits>
{
  struct Module_input : public SBL::Modules::T_Morse_theory_based_watershed_transform_module<Traits>::Module_input
  {
    inline Module_input(Self::Module_input& cea_input)
    {SBL::Modules::T_Morse_theory_based_watershed_transform_module<Traits>::Module_input::graph = cea_input.G;}
  };
}; 

template <class Traits>
struct T_Conformational_ensemble_analysis_module<Traits>::
  Sampling_diversity_assessment_module : public T_Sampling_diversity_assessment_module<Traits>
{
  struct Module_input : public T_Sampling_diversity_assessment_module<Traits>::Module_input
  {
    inline Module_input(Self::Module_input& cea_input)
    {T_Sampling_diversity_assessment_module<Traits>::Module_input::points = cea_input.points;}
  };
}; 

template <class Traits>
T_Conformational_ensemble_analysis_module<Traits>::
T_Conformational_ensemble_analysis_module(void) 
  : Base("Conformational Ensemble Analysis")
{
  Base::get_options()->add_options()
    ("mode-analysis,m", boost::program_options::value<std::vector<char> >(&this->m_mode), "Analysis mode: m for MST, l for lRMSD and c for clustering (multiple choices possible)");
  
  // Base::get_options()->add(*this->m_mst_for_nng_module.get_options());
  Base::get_options()->add(*this->m_clustering_module.get_options());
}

template <class Traits>
void 
T_Conformational_ensemble_analysis_module<Traits>::
run(typename Base::Module_input& input, bool verbose, std::ostream& out)
{
  Module_input& input_spe = (Module_input&)input;

  for(unsigned i = 0; i < this->m_mode.size(); i++)
    switch(this->m_mode[i])
      {
      case 'm' :
	{
	  if(verbose)
	    out << "MST Analysis" << std::endl;
	  typename MST_for_NNG_module::Module_input mst_input(input_spe);
	  this->m_mst_for_nng_module.run(mst_input, verbose, out);
	  break;
	}
      case 'l' :
	{
	  if(verbose)
	    out << "lRMSD Analysis" << std::endl;
	  typename MST_for_NNG_module::Module_input sampling_diversity_input(input_spe);
	  this->m_sampling_diversity_module.run(sampling_diversity_input, verbose, out);
	  break;
	}
      case 'c' :
	{
	  if(verbose)
	    out << "Clustering Analysis" << std::endl;
	  typename Clustering_module::Module_input cluster_input(input_spe);
	  this->m_clustering_module.run(cluster_input, verbose, out);
	  break;
	}
      }
}

template <class Traits>
void 
T_Conformational_ensemble_analysis_module<Traits>::
statistics(std::ostream& out)
{
  for(unsigned i = 0; i < this->m_mode.size(); i++)
    switch(this->m_mode[i])
      {
      case 'm' :
	{
	  out << "MST Analysis Statistics" << std::endl;
	  this->m_mst_for_nng_module.statistics(out);
	  break;
	}
      case 'l' :
	{
	  out << "lRMSD Analysis Statistics" << std::endl;
	  this->m_sampling_diversity_module.statistics(out);
	  break;
	}
      case 'c' :
	{
	  out << "Clustering Analysis Statistics" << std::endl;
	  this->m_clustering_module.statistics(out);
	  break;
	}
      }
}
