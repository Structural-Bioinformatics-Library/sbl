// #include <string>
#include <iostream>
#include <fstream>
#include <stdlib.h>     /* srand, rand */
#include <time.h> 

template <class SampleLandscapeDataStructure, class LandscapeExplorerParameters, class SampleRandomGenerator, class SampleExtender>
class T_Landscape_explorer_traits
{
public:

  typedef SampleLandscapeDataStructure                           Sampled_landscape_data_structure;

  typedef LandscapeExplorerParameters                            Landscape_explorer_parameters;
  
  typedef SampleRandomGenerator                                  Sample_random_generator;
    
  typedef SampleExtender                                         Sample_extender;

  typedef typename SampleLandscapeDataStructure::FT              FT;

  typedef typename SampleLandscapeDataStructure::EL_sample_type  EL_sample_type;

  typedef typename SampleLandscapeDataStructure::EL_sample_rep   EL_sample_rep;

  typedef typename SampleLandscapeDataStructure::Sample_selector Sample_selector;

  class Is_lower_sample
  {
  public:
    inline bool operator()(EL_sample_type* p, EL_sample_type* q)const
    {
      return p->get_height() < q->get_height();
    }
  };
};



