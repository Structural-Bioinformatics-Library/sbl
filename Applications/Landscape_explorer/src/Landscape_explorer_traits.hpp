#include "Landscape_explorer.hpp"
// #include <string>
#include <iostream>
#include <fstream>
#include <stdlib.h>     /* srand, rand */
#include <time.h> 
#include <SBL/IO/Hierarchical_serialization_xml_archive.hpp>


using namespace SBL;
using namespace SBL::CADS;
using namespace ::CADS;

template <class ParameterLoaderForLandscapeExplorer, class SampleGenerator, class SampleSelector, class SampleExtender, class AcceptanceTest, class StopCriterion, class LandscapeRep>
class T_Landscape_explorer_traits
{
public:
  typedef ParameterLoaderForLandscapeExplorer                       Parameters_loader;
  typedef SampleGenerator                                           Sample_generator;
  typedef SampleSelector                                            Sample_selector;
  typedef SampleExtender                                            Sample_extender;
  typedef AcceptanceTest                                            Acceptance_test;
  typedef LandscapeRep                                              Landscape_rep;
  typedef StopCriterion                                             Stop_criterion;

  typedef typename Sample_generator::EL_sample                      El_sample;
  //  typedef typename Sample_generator::Height_evaluator               Height_evaluator;

  typedef typename Sample_selector::NN_query                        NNG_query;

  typedef typename NNG_query::Distance          Distance_function;
  struct Explorer_traits{
  public:
  
    typedef typename Sample_generator::EL_sample     EL_sample;
    typedef LandscapeRep                   Landscape_rep;
    typedef SampleSelector                Sample_selector;
    typedef SampleExtender                Sample_extender;
    typedef AcceptanceTest                Acceptance_test;
    typedef StopCriterion                 Stop_criterion;

    
  };
  typedef T_Landscape_explorer<Explorer_traits>                      Landscape_explorer;

  typedef SBL::IO::T_Hierarchical_serialization_xml_oarchive< typename Sample_generator::EL_sample, boost::archive::binary_oarchive> Output_archive;

};




