#include <SBL/Modules/Module_based_workflow.hpp>

#include <SBL/Models/Conformations_file_loader.hpp>
#include "Conformational_ensemble_sampling_diversity_analysis_module.hpp"
#include <SBL/Modules/Nearest_neighbors_graph_builder_module.hpp>
#include "Conformational_ensemble_MST_module.hpp"
#include <SBL/Modules/Morse_theory_based_analyzer_module.hpp>
#include "Conformational_ensemble_reference_samples_module.hpp"

//List of classes
template <class Traits> 
class T_Conformational_ensemble_analysis_workflow;

template <class Traits> 
class T_Conformational_ensemble_analysis_workflow
{
  
public:

  typedef SBL::Models::T_Conformations_file_loader<typename Traits::Conformation>            Conformations_loader;

  typedef SBL::Modules::T_Conformational_ensemble_sampling_diversity_analysis_module<Traits> Sampling_diversity_module;

  typedef SBL::Modules::T_Nearest_neighbors_graph_builder_module<Traits>                     NNG_module;

  typedef SBL::Modules::T_Conformational_ensemble_MST_module<Traits>                         MST_module;

  typedef SBL::Modules::T_Morse_theory_based_analyzer_for_NNG_module<Traits>                 MTB_analyzer_module;

  typedef SBL::Modules::T_Conformational_ensemble_reference_samples_module<Traits>           Maxima_to_references_module;

private:

  typedef typename SBL::Modules::Module_based_workflow::Vertex                               Workflow_vertex;

  //! \name Attributes
  //! @{

private:

  SBL::Modules::Module_based_workflow         m_workflow;

  Workflow_vertex                             m_sampling_diversity;

  Workflow_vertex                             m_mst;

  Workflow_vertex                             m_references;

  //! @}
  // \name Constructor
  //! @{

public:

  inline T_Conformational_ensemble_analysis_workflow(const std::string& application_name, const std::string& specific_help);

  //! @}
  //! \name Workflow
  //! @{

public:

  inline void start(int argc, char *argv[]);

private :


  static inline void set_conformations_for_sampling_diversity(SBL::Modules::Loader_base& loader, SBL::Modules::Module_base& module);

  static inline void set_conformations_for_nng(SBL::Modules::Loader_base& loader, SBL::Modules::Module_base& module);

  static inline void set_nng_for_mst(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out);

  static inline void set_nng_for_MTB_analyzer(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out);

  static inline void set_maxima_for_references(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out);

  inline void initialize(void);

  //! @}
  //! \name Serialization
  //! @{

public:

  inline void dump_xml_summary(void);

  //! @}

};//end class T_Conformational_ensemble_analysis_workflow

//Implementation

template <class Traits>
T_Conformational_ensemble_analysis_workflow<Traits>::
T_Conformational_ensemble_analysis_workflow(const std::string& application_name, const std::string& specific_help)
  : m_workflow(application_name)
{
  this->m_workflow.add_helper(application_name + " is an application to analyze a set of conformations. It allows to compute the NNG of the input set and to compute the MST of the output graph, or to make Morse based analysis on the density of the input set.\n" + specific_help);
  
  this->initialize();    
}

template <class Traits>
void
T_Conformational_ensemble_analysis_workflow<Traits>::
start(int argc, char *argv[])
{
  this->m_workflow.parse_command_line(argc, argv);  
  this->m_workflow.start();  
}

template <class Traits>
void
T_Conformational_ensemble_analysis_workflow<Traits>::
set_conformations_for_sampling_diversity(SBL::Modules::Loader_base& loader, SBL::Modules::Module_base& module)
{
  Conformations_loader& conf_loader = (Conformations_loader&)loader;
  Sampling_diversity_module& diversity_module = (Sampling_diversity_module&)module;
  if(conf_loader.get_number_of_data() == 1)
    diversity_module.get_conformations() = &conf_loader.get_data();
}

template <class Traits>
void
T_Conformational_ensemble_analysis_workflow<Traits>::
set_conformations_for_nng(SBL::Modules::Loader_base& loader, SBL::Modules::Module_base& module)
{
  Conformations_loader& conf_loader = (Conformations_loader&)loader;
  NNG_module& nng_module = (NNG_module&)module;

  if(conf_loader.get_number_of_data() == 1)
    nng_module.get_points() = &conf_loader.get_data();
}

template <class Traits>
void
T_Conformational_ensemble_analysis_workflow<Traits>::
set_nng_for_mst(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
{
  NNG_module& nng_module = (NNG_module&)module_in;
  MST_module& mst_module = (MST_module&)module_out;

  mst_module.get_nearest_neighbors_graph() = &nng_module.get_nearest_neighbors_graph();
}

template <class Traits>
void
T_Conformational_ensemble_analysis_workflow<Traits>::
set_nng_for_MTB_analyzer(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
{
  NNG_module& nng_module = (NNG_module&)module_in;
  MTB_analyzer_module& analyzer_module = (MTB_analyzer_module&)module_out;
  
  analyzer_module.get_nearest_neighbors_graph() = &nng_module.get_nearest_neighbors_graph();
  analyzer_module.get_Morse_function() = new typename MTB_analyzer_module::Morse_function();
  analyzer_module.get_Morse_function()->graph = &nng_module.get_nearest_neighbors_graph();
}

template <class Traits>
void
T_Conformational_ensemble_analysis_workflow<Traits>::
set_maxima_for_references(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
{
  MTB_analyzer_module& analyzer_module = (MTB_analyzer_module&)module_in;
  Maxima_to_references_module& references_module = (Maxima_to_references_module&)module_out;

  std::vector<std::vector<typename boost::graph_traits<typename Traits::Nearest_neighbors_graph>::vertex_descriptor> > stable_manifolds;
  analyzer_module.get_Morse_theory_based_analyzer().get_stable_manifold_partition(std::back_inserter(stable_manifolds));
  for(unsigned i = 0; i < stable_manifolds.size(); i++)
    references_module.get_maxima().insert(std::make_pair(stable_manifolds[i][0], 
							 (*analyzer_module.get_nearest_neighbors_graph())[stable_manifolds[i][0]]));
}

template <class Traits>
void
T_Conformational_ensemble_analysis_workflow<Traits>::
initialize(void)
{
  Workflow_vertex conformations_loader = this->m_workflow.template register_loader<Conformations_loader>("Conformations Loader");

  this->m_sampling_diversity = this->m_workflow.template register_module<Sampling_diversity_module>("Sampling Diversity");
  this->m_workflow.make_loader_flow(conformations_loader, this->m_sampling_diversity, &set_conformations_for_sampling_diversity, "conformations");

  Workflow_vertex nng = this->m_workflow.template register_module<NNG_module>("NNG Builder");
  this->m_workflow.make_loader_flow(conformations_loader, nng, &set_conformations_for_nng, "conformations");

  this->m_mst = this->m_workflow.template register_module<MST_module>("MST Analysis");
  this->m_workflow.make_module_flow(nng, this->m_mst, &set_nng_for_mst, "NNG");

  Workflow_vertex mtb = this->m_workflow.template register_module<MTB_analyzer_module>("MTB Analysis");
  this->m_workflow.make_module_flow(nng, mtb, &set_nng_for_MTB_analyzer, "NNG");

  this->m_references = this->m_workflow.template register_module<Maxima_to_references_module>("Maxima References Analysis");
  this->m_workflow.make_module_flow(mtb, this->m_references, &set_maxima_for_references, "Maxima");

  this->m_workflow.make_optional_module(this->m_sampling_diversity, "sampling-diversity", "Run Sampling Diversity Analysis");
  this->m_workflow.make_optional_module(nng, "nng-builder", "Run the NNG Builder");
  this->m_workflow.make_optional_module(this->m_mst, "mst", "Run Minimal Spanning Tree Analysis");
  this->m_workflow.make_optional_module(mtb, "mtb", "Run Morse Theory Based Analysis");
  this->m_workflow.make_optional_module(this->m_references, "references", "Compare maxima from a set of input reference conformations");

  this->m_workflow.set_end_module(this->m_sampling_diversity);
  this->m_workflow.set_end_module(nng);
  this->m_workflow.set_end_module(this->m_mst);
  this->m_workflow.set_end_module(mtb);
  this->m_workflow.set_end_module(this->m_references);
}



template <class Traits>
void
T_Conformational_ensemble_analysis_workflow<Traits>::
dump_xml_summary(void)
{
  // m_output_prefix + 
  std::string filename =  "test_conf_ea.xml";
  std::ofstream out(filename.c_str());

  boost::archive::xml_oarchive* ar_conf_ensemble_analysis  = new typename boost::archive::xml_oarchive(out);
  
  *ar_conf_ensemble_analysis << boost::serialization::make_nvp("sampling_diversity", 
							       (Sampling_diversity_module&)this->m_workflow.get_module(this->m_sampling_diversity));
  *ar_conf_ensemble_analysis << boost::serialization::make_nvp("mst_of_nng", 
							       (MST_module&)this->m_workflow.get_module(this->m_mst));
  *ar_conf_ensemble_analysis << boost::serialization::make_nvp("maxima_to_ref", 
							       (Maxima_to_references_module&)this->m_workflow.get_module(this->m_references));
  
  delete ar_conf_ensemble_analysis;
  out.close();
}
