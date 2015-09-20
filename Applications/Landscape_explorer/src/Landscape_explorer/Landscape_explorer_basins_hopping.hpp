//Geometry
#include <CGAL/Cartesian_d.h>
#include <CGAL/Cartesian.h>
#include <SBL/Models/BLN_conformation.hpp>
#include <SBL/Models/Elevated_sample.hpp>
#include <SBL/Models/Sample_manipulators.hpp>
#include <SBL/Modules/Module_based_workflow.hpp>
#include "Sample_selector_module.hpp"
#include "Sample_extender_for_molecules.hpp"
#include "Sample_extender_module.hpp"
#include "Acceptance_test_module.hpp"
#include "Stop_criterion_module.hpp"
#include <BLN/BLN_toolbox.hpp>

#define LANDSCAPE_EXPLORER_WITH_QUENCH  

template <class ELSampleType>
class T_Landscape_explorer_basins_hopping
{
public:

  typedef T_Landscape_explorer_basins_hopping<ELSampleType> Self;

  typedef ELSampleType                                      EL_sample_type;

  typedef typename ELSampleType::FT                         FT;

  typedef std::vector<EL_sample_type*>                      Samples_container;

  typedef unsigned                                          EL_sample_rep;

  Samples_container samples;
    
  inline unsigned get_number_of_samples(void)const
  {
    return samples.size();
  }
  inline EL_sample_rep get_last_sample(void)const
  {
    return samples.size() - 1;
  }
  inline EL_sample_type* get_sample(EL_sample_rep s)
  {
    return samples[s];
  }
  inline EL_sample_type* get_quenched_sample(EL_sample_rep s)
  {
    return samples[s];
  }

  inline bool is_connected(void)const
  {
    return true;
  }

  template <class Parameters>
  inline void insert(Parameters& parameters, EL_sample_type* s)
  {
    samples.push_back(s);
  }

  class Sample_selector
  {
  public:
    void add_options(boost::program_options::options_description& options)const
    {
    }
    template <class ExplorerParameters>
    EL_sample_rep operator()(Self& landscape, ExplorerParameters& parameters)const
    {
      return landscape.get_last_sample();
    }
  };

};

