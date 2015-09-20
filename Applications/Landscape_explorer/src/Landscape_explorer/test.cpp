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

//#define LANDSCAPE_EXPLORER_WITH_QUENCH
#define BLN_DIMENSION 207

class Traits
{
public:
  typedef CGAL::Cartesian_d<double>                   K;
  typedef T_BLN_conformation<K>                       Sample_type;

  class Sampled_landscape_data_structure
  {
  public:

    typedef SBL::Models::T_Elevated_sample<Sample_type> EL_sample_type;

    typedef std::vector<EL_sample_type*> Samples_container;

    typedef unsigned                     EL_sample_rep;

    typedef K::FT                        FT;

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
    // inline EL_sample_type* get_quenched_sample(EL_sample_rep s)
    // {
    //   return samples[s];
    // }
    inline bool is_connected(void)const
    {
      return true;
    }
    template <class Parameters>
    inline void insert(Parameters& parameters, EL_sample_type* s)
    {
      samples.push_back(s);
    }
    template <class Parameters>
    inline EL_sample_type* extend_sample(Parameters& parameters, EL_sample_rep s)
    {
    //call for the extender functor
      return this->get_sample(s);
    }
  };

  typedef Sampled_landscape_data_structure::EL_sample_type EL_sample_type;

  typedef Sampled_landscape_data_structure::EL_sample_rep  EL_sample_rep;

  class Sample_selector
  {
  public:
    void add_options(boost::program_options::options_description& options)const
    {
    }
    template <class ExplorerDS, class ExplorerParameters>
    EL_sample_rep operator()(ExplorerDS& landscape, ExplorerParameters& parameters)const
    {
      return landscape.get_last_sample();
    }
  };

  typedef K::FT FT;
  class Landscape_explorer_parameters
  {
  private:
    FT            temperature;
    FT            lambda_Tmf;
    FT            displace_delta;
  public:
    
    inline const FT& get_temperature(Sampled_landscape_data_structure& landscape)const
    {
      return this->temperature;
    }
    inline void set_temperature(Sampled_landscape_data_structure& landscape, const FT& temperature)
    {
      this->temperature = temperature;
    }
    inline const FT& get_lambda_Tmf(Sampled_landscape_data_structure& landscape)const
    {
      return this->lambda_Tmf;
    }
    inline void set_lambda_Tmf(Sampled_landscape_data_structure& landscape, const FT& lambda_Tmf)
    {
      this->lambda_Tmf = lambda_Tmf;
    }
    inline const FT& get_displace_delta(Sampled_landscape_data_structure& landscape)const
    {
      return this->displace_delta;
    }
    inline void set_displace_delta(Sampled_landscape_data_structure& landscape, const FT& displace_delta)
    {
      this->displace_delta = displace_delta;
    }

  };

  class Distance
  {
  public:
    FT operator()(EL_sample_type* s_1, EL_sample_type* s_2)
    {
      return 0;
    }
  };

  typedef SBL::Models::T_Sample_extender_for_molecules<Sampled_landscape_data_structure,
						       Landscape_explorer_parameters,
						       Distance> Sample_extender;

  class Is_lower_sample
  {
  public:
    inline bool operator()(EL_sample_type* p, EL_sample_type* q)const
    {
      return p->get_height() < q->get_height();
    }
  };
  
  class Sample_random_generator
  {
  public:
    inline EL_sample_type operator()(void)const
    {
      BLN_toolbox bln_toolbox;
      // cartesian coords
      double q[BLN_DIMENSION];
      // internal coords
      double myga_ic[BLN_DIMENSION];
      
      bln_toolbox.get_randombln(myga_ic, q);
      std::vector<FT> coords;
      for(unsigned i = 0; i < BLN_DIMENSION; i++ ) { 
	coords.push_back(q[i]);
      }
      return EL_sample_type(coords.size(), coords.begin(), coords.end());
    }
  };
};

//typedef SBL::Modules::T_Sample_generator_module<Traits, BLN_DIMENSION> Sample_generator_module;
typedef SBL::Modules::T_Sample_selector_module<Traits> Sample_selector_module;
typedef SBL::Modules::T_Sample_extender_module<Traits> Sample_extender_module;
typedef SBL::Modules::T_Acceptance_test_module<Traits> Acceptance_test_module;
typedef SBL::Modules::T_Stop_criterion_module<Traits> Stop_criterion_module;

typedef SBL::Modules::T_Module_conjunction<Sample_selector_module,
					   Sample_extender_module>         Selector_and_extender_module;


class Is_stoping_algorithm
{
public:
  bool is_stoping;
  Is_stoping_algorithm(void):is_stoping(false){}
  bool operator()(void){return is_stoping;}
};

typedef SBL::Modules::T_Module_condition<Stop_criterion_module, Is_stoping_algorithm> Is_stoping_module;
typedef SBL::Modules::T_Module_disjunction<Is_stoping_module,
					   SBL::Modules::Module_base>                 Continue_or_start_module;

//TODO: loader for exploration parameters: init temperature, etc...

void set_selector_input(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
{  
  //  if(((Continue_or_start_module&)module_in).get_disjunction_1() != NULL)
  //((Sample_selector_module&)module_out).update_bounding_box(((Continue_or_start_module&)module_in).get_disjunction_1()->get_module()->get_sampled_landscape()->get_sample(((Continue_or_start_module&)module_in).get_disjunction_1()->get_module()->get_sampled_landscape()->get_last_sample()));
      
}

void set_extender_input(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
{
  ((Sample_extender_module&)module_out).get_selected_sample() = ((Sample_extender_module&)module_in).get_selected_sample();

}
void set_accept_input(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
{
  ((Acceptance_test_module&)module_out).get_selected_sample() = ((Selector_and_extender_module&)module_in).get_conjunction_1()->get_selected_sample();
  ((Acceptance_test_module&)module_out).get_extended_sample() = ((Selector_and_extender_module&)module_in).get_conjunction_2()->get_extended_sample();
}
void set_stop_input(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
{

}

void update_predicate(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
{
  ((Is_stoping_module&)module_out).get_predicate()->is_stoping = ((Stop_criterion_module&)module_in).has_to_stop();
}

int main(int argc, char *argv[])
{
  SBL::Modules::Module_based_workflow workflow;

  SBL::Modules::Module_based_workflow::Vertex selector = workflow.register_module<Sample_selector_module>("Selector");
  SBL::Modules::Module_based_workflow::Vertex extender = workflow.register_module<Sample_extender_module>("Extender");
  SBL::Modules::Module_based_workflow::Vertex selector_and_extender = workflow.make_conjunction<Sample_selector_module, Sample_extender_module>(selector, extender);
  SBL::Modules::Module_based_workflow::Vertex acceptance_test = workflow.register_module<Acceptance_test_module>("Acceptance Test");
  SBL::Modules::Module_based_workflow::Vertex stop_criterion = workflow.register_module<Stop_criterion_module>("Stop Criterion");

  workflow.make_module_flow(selector, extender, &set_extender_input, "selected sample");
  workflow.make_module_flow(selector_and_extender, acceptance_test, &set_accept_input, "selected and extended samples");
  workflow.make_module_flow(acceptance_test, stop_criterion, &set_stop_input, "");
  Is_stoping_algorithm is_stoping_algorithm;
  SBL::Modules::Module_based_workflow::Vertex is_stoping = workflow.make_condition<Stop_criterion_module>(stop_criterion, is_stoping_algorithm, &update_predicate, "Continue Algorithm");
  SBL::Modules::Module_based_workflow::Vertex start_or_continue = workflow.make_disjunction<Is_stoping_module, SBL::Modules::Module_base>(is_stoping, workflow.get_start_vertex());
  workflow.make_module_flow(start_or_continue, selector, &set_selector_input, "");
  
  // workflow.set_end_module(selector);
  // workflow.set_end_module(extender); 
  // workflow.set_end_module(acceptance_test);
  workflow.set_end_module(stop_criterion);

  //Landscape and Parameters
  Traits::Sampled_landscape_data_structure landscape;
  Traits::Landscape_explorer_parameters parameters;
  
  //Add the parameters loader
  workflow.parse_command_line(argc, argv);
  workflow.load();
  parameters.set_temperature(landscape, 2);
  parameters.set_lambda_Tmf(landscape, 1);

  //Init the loaded values
  ((Sample_selector_module&)workflow.get_module(selector)).get_landscape_explorer_parameters() = &parameters;
  ((Sample_extender_module&)workflow.get_module(extender)).get_landscape_explorer_parameters() = &parameters;
  ((Acceptance_test_module&)workflow.get_module(acceptance_test)).get_landscape_explorer_parameters() = &parameters;
  ((Sample_selector_module&)workflow.get_module(selector)).get_sampled_landscape() = &landscape;  
  ((Sample_extender_module&)workflow.get_module(extender)).get_sampled_landscape() = &landscape;
  ((Acceptance_test_module&)workflow.get_module(acceptance_test)).get_sampled_landscape() = &landscape;  
  ((Stop_criterion_module&)workflow.get_module(stop_criterion)).get_sampled_landscape() = &landscape;

  workflow.start();
  return 0;
}
