#include "MST_for_NNG_module.hpp"
#include "Sampling_diversity_assessment_module.hpp"

#include <SBL/Modules/Morse_theory_based_watershed_transform_module.hpp>

template<class ModuleInput, class ModuleTraits>
class T_Conformational_ensemble_analysis_module : public SBL::Modules::Module_base
{
public:
  typedef T_Conformational_ensemble_analysis_module<ModuleInput, ModuleTraits> Self;

  typedef SBL::Modules::Module_base                         Base;
  
  typedef typename ModuleTraits::Graph                            Graph;

  struct MST_for_NNG_input;

  typedef  T_MST_for_NNG_module<MST_for_NNG_input, ModuleTraits> MST_for_NNG_module;

  struct Clustering_input;

  typedef SBL::Modules::T_Morse_theory_based_watershed_transform_module<Clustering_input, 
									ModuleTraits,
									false>  Clustering_module;
  
  struct Sampling_diversity_assessment_input;

  typedef T_Sampling_diversity_assessment_module<Sampling_diversity_assessment_input,
						 ModuleTraits>                  Sampling_diversity_assessment_module;

  MST_for_NNG_module m_mst_for_nng_module;

  Clustering_module  m_clustering_module;
  
  Sampling_diversity_assessment_module m_sampling_diversity_module;

  std::vector<char>  m_mode;

  inline T_Conformational_ensemble_analysis_module(void);

  inline void run(SBL::Modules::Module_input& input, bool verbose, std::ostream& out);

  inline void statistics(std::ostream& out);

};//end T_Conformational_ensemble_analysis_module

//Implementation

template <class ModuleInput, class ModuleTraits>
struct T_Conformational_ensemble_analysis_module<ModuleInput, ModuleTraits>::
  MST_for_NNG_input : public SBL::Modules::Module_input
{
  ModuleInput& input_base;
  inline MST_for_NNG_input(ModuleInput& cea_input) : input_base(cea_input){}
  Graph& get_graph(){return input_base.get_graph();}
}; 

template <class ModuleInput, class ModuleTraits>
struct T_Conformational_ensemble_analysis_module<ModuleInput, ModuleTraits>::
  Clustering_input : public SBL::Modules::Module_input
{
  ModuleInput& input_base;
  inline Clustering_input(ModuleInput& cea_input) : input_base(cea_input){}
  Graph& get_graph(){return input_base.get_graph();}
};

template <class ModuleInput, class ModuleTraits>
struct T_Conformational_ensemble_analysis_module<ModuleInput, ModuleTraits>::
  Sampling_diversity_assessment_input : public SBL::Modules::Module_input
{
  ModuleInput& input_base;
  inline Sampling_diversity_assessment_input(ModuleInput& cea_input) : input_base(cea_input){}
  typename ModuleInput::Points_iterator points_begin(){return input_base.points_begin();}
  typename ModuleInput::Points_iterator points_end(){return input_base.points_end();}
}; 

template <class ModuleInput, class ModuleTraits>
T_Conformational_ensemble_analysis_module<ModuleInput, ModuleTraits>::
T_Conformational_ensemble_analysis_module(void) 
  : Base("Conformational Ensemble Analysis")
{
  Base::get_options()->add_options()
    ("mode-analysis,m", boost::program_options::value<std::vector<char> >(&this->m_mode), "Analysis mode: m for MST, l for lRMSD and c for clustering (multiple choices possible)");
  
  // Base::get_options()->add(*this->m_mst_for_nng_module.get_options());
  Base::get_options()->add(*this->m_clustering_module.get_options());
}

template <class ModuleInput, class ModuleTraits>
void 
T_Conformational_ensemble_analysis_module<ModuleInput, ModuleTraits>::
run(SBL::Modules::Module_input& input, bool verbose, std::ostream& out)
{
  ModuleInput& input_spe = (ModuleInput&)input;

  for(unsigned i = 0; i < this->m_mode.size(); i++)
    switch(this->m_mode[i])
      {
      case 'm' :
	{
	  if(verbose)
	    out << "MST Analysis" << std::endl;
	  MST_for_NNG_input mst_input(input_spe);
	  this->m_mst_for_nng_module.run(mst_input, verbose, out);
	  break;
	}
      case 'l' :
	{
	  if(verbose)
	    out << "lRMSD Analysis" << std::endl;
	  Sampling_diversity_assessment_input sampling_diversity_input(input_spe);
	  this->m_sampling_diversity_module.run(sampling_diversity_input, verbose, out);
	  break;
	}
      case 'c' :
	{
	  if(verbose)
	    out << "Clustering Analysis" << std::endl;
	  Clustering_input cluster_input(input_spe);
	  this->m_clustering_module.run(cluster_input, verbose, out);
	  break;
	}
      }
}

template <class ModuleInput, class ModuleTraits>
void 
T_Conformational_ensemble_analysis_module<ModuleInput, ModuleTraits>::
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
