//Geometry
#include <CGAL/Cartesian_d.h>
#include <CGAL/Cartesian.h>
#include <SBL/Models/BLN_conformation.hpp>
#include <SBL/Models/Elevated_sample.hpp>
#include <SBL/Models/Sample_manipulators.hpp>
#include <SBL/Modules/Module_based_workflow.hpp>
#include "Acceptance_test_module.hpp"
#include "Stop_criterion_module.hpp"



class Traits
{
public:
  typedef double                                      FT;
  typedef CGAL::Cartesian_d<FT>                       K;
  typedef T_BLN_conformation<K>                       Sample_type;
  typedef SBL::Models::T_Elevated_sample<Sample_type> EL_sample_type;
  typedef EL_sample_type*                             EL_sample_rep;


  class Landscape_exploration_traits
  {
  public:
    
    struct Representation
    {
      EL_sample_rep sample;
      FT            temperature;
      FT            lambda_Tmf;
    };
    static inline unsigned get_number_of_samples(Representation& landscape)
    {
      return 0;
    }
    static inline EL_sample_rep& get_last_sample(Representation& landscape)
    {
      return landscape.sample;
    }
    static inline FT& get_temperature(Representation& landscape)
    {
      return landscape.temperature;
    }
    static inline FT& get_lambda_Tmf(Representation& landscape)
    {
      return landscape.lambda_Tmf;
    }

  };
};

typedef SBL::Modules::T_Acceptance_test_module<Traits> Acceptance_test_module;
typedef SBL::Modules::T_Stop_criterion_module<Traits> Stop_criterion_module;

//TODO: loader for exploration parameters: init temperature, etc...

int main(int argc, char *argv[])
{
  SBL::Modules::Module_based_workflow workflow;
  SBL::Modules::Module_based_workflow::Vertex acceptance_test = workflow.register_module<Acceptance_test_module>("Acceptance Test");
  workflow.set_start_module(acceptance_test);
  workflow.set_end_module(acceptance_test);

  SBL::Modules::Module_based_workflow::Vertex stop_criterion = workflow.register_module<Stop_criterion_module>("Stop Criterion");
  workflow.set_start_module(stop_criterion);
  workflow.set_end_module(stop_criterion);


  workflow.parse_command_line(argc, argv);
  workflow.load();
  
  Traits::Landscape_exploration_traits::Representation landscape;
  landscape.temperature = 2;
  landscape.lambda_Tmf = 1;
  landscape.sample = NULL;
  Traits::EL_sample_rep sample = new Traits::EL_sample_type();

  ((Acceptance_test_module&)workflow.get_module(acceptance_test)).get_landscape_exploration() = &landscape;
  ((Acceptance_test_module&)workflow.get_module(acceptance_test)).get_new_sample() = sample;
  ((Stop_criterion_module&)workflow.get_module(stop_criterion)).get_landscape_exploration() = &landscape;

  workflow.start();
  return 0;
}
