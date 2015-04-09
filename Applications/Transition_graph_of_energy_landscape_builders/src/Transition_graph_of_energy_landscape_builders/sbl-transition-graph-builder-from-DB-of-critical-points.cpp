#include <boost/tuple/tuple.hpp>
#include <SBL/Models/Elevated_sample.hpp>
#include <SBL/CSB/Transition_graph_traits_compressed.hpp>
// #include <SBL/IO/Transition_graph_serialize.hpp>
#include <SBL/IO/Hierarchical_serialization_xml_archive.hpp>
#include <boost/graph/adj_list_serialize.hpp>
#include <boost/serialization/list.hpp>
#include <SBL/Models/Conformations_file_loader.hpp>
#include "Numbers_file_loader.hpp"
#include "Numbers_file_loader_2.hpp"
#include "Transition_graph_builder_from_DB_of_critical_points_module.hpp"
#include <SBL/Modules/Module_based_workflow.hpp>
#include <boost/iterator/counting_iterator.hpp>
#include <boost/iterator/transform_iterator.hpp>

struct Traits
{ 
  typedef double                                       NT;
  typedef CGAL::Cartesian_d<NT>                        Kernel_d;
  typedef SBL::Models::T_Sample_as_point_d<NT>         Sample;
  typedef SBL::Models::T_Elevated_sample<Sample>       EL_sample;
  typedef Sample                                       Sample_rep;
  typedef EL_sample                                    EL_sample_rep;

  typedef SBL::CSB::T_Transition_graph_traits_compressed<EL_sample_rep, double> Transition_graph_traits;

};

// Loadind the data used by the module
//i===============================================================================

void operator>>(std::istream& in, std::pair<unsigned, unsigned>& p)
{
  in >> p.first;
  in >> p.second;
}

// The manager
//i===============================================================================
// First, define the manager of this application, which uses a file
// loader for conformations in a file
class Workflow : public SBL::Modules::Module_based_workflow
{

public:

  typedef SBL::Modules::Module_based_workflow Base;

  typedef SBL::Models::T_Conformations_file_loader<Traits::EL_sample>         File_loader;

  class Energy_loader : public SBL::Models::T_Numbers_file_loader<Traits::NT> 
  {
  public:
    inline Energy_loader(void)
      : SBL::Models::T_Numbers_file_loader<Traits::NT>("Energy Loader", "File providing one energy per conformation of an ensemble (txt file).", "energies")
    {
    }
  };

  class Weights_loader : public SBL::Models::T_Numbers_file_loader_2<Traits::NT> 
  {
  public:
    inline Weights_loader(void)
      : SBL::Models::T_Numbers_file_loader_2<Traits::NT>("Weight Loader", "File providing weights over the minima (txt file).", "weights")
    {
    }
  };

  typedef SBL::Models::T_Numbers_file_loader<std::pair<unsigned, unsigned> >  Pair_indices_loader;

  typedef SBL::Modules::T_Transition_graph_builder_from_DB_of_critical_points_module<Traits>  TGB_module;

  typedef SBL::Modules::T_Module_conjunction<File_loader, Energy_loader>                      Conformations_and_energy_module;

  typedef SBL::Modules::T_Module_conjunction<Conformations_and_energy_module, 
					     Weights_loader>                                  Conformations_and_energy_and_weights_module;

  typedef SBL::Modules::T_Module_conjunction<Conformations_and_energy_and_weights_module,
					     Pair_indices_loader>                             EL_samples_and_edges_module;

private:

  typedef typename SBL::Modules::Module_based_workflow::Vertex                                Workflow_vertex;

  //! \name Attributes
  //! @{

private:

  SBL::Modules::Module_based_workflow         m_workflow;

  Energy_loader                               m_energy_loader;

  Weights_loader                              m_weights_loader;

  Pair_indices_loader                         m_edges_loader;

  //! @}
  // \name Constructor
  //! @{

public:

  inline Workflow(const std::string& application_name, const std::string& specific_help)
    : m_workflow(application_name),
      m_energy_loader(),
      m_weights_loader(),
      m_edges_loader("Transition Edges Loader", "File listing the transitions between minima as edges (min_i, min_j).", "transition-edges")
  {
    this->m_workflow.add_helper("Compute the compressed transition graph associated to a data base of critical points.\nThe input consists of five files: the conformations of minima and transitions in PDB or Point_d format, the energies of minima and transitions, and the list of pairs of minima linked by each transition.\n" + specific_help);
  
    this->initialize();    
  }

  //! @}
  //! \name Workflow
  //! @{

public:

  inline void start(int argc, char *argv[])
  {
    this->m_workflow.parse_command_line(argc, argv);  
    this->m_workflow.start();  
  }

private :

  static inline void set_samples_and_edges_for_tgb(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
  {
    EL_samples_and_edges_module& and_module = (EL_samples_and_edges_module&)module_in;
    TGB_module& tgb_module = (TGB_module&)module_out;
    
    if(and_module.get_conjunction_2()->get_number_of_data() != 1)
      return;

    if(and_module.get_conjunction_1()->get_conjunction_1()->get_conjunction_1()->get_number_of_data() > 0)
      tgb_module.get_minima() = &and_module.get_conjunction_1()->get_conjunction_1()->get_conjunction_1()->get_data(0);
    if(and_module.get_conjunction_1()->get_conjunction_1()->get_conjunction_1()->get_number_of_data() > 1)
      tgb_module.get_transitions() = &and_module.get_conjunction_1()->get_conjunction_1()->get_conjunction_1()->get_data(1);
    
    if(and_module.get_conjunction_1()->get_conjunction_1()->get_conjunction_1()->get_number_of_data() > 0 &&
       and_module.get_conjunction_1()->get_conjunction_1()->get_conjunction_2()->get_number_of_data() > 0)
      for(unsigned i = 0; i < tgb_module.get_minima()->size(); i++)
	SBL::Models::get_sample((*tgb_module.get_minima())[i]).set_height(and_module.get_conjunction_1()->get_conjunction_1()->get_conjunction_2()->get_data(0)[i]);

    if(and_module.get_conjunction_1()->get_conjunction_1()->get_conjunction_1()->get_number_of_data() > 1 &&
       and_module.get_conjunction_1()->get_conjunction_1()->get_conjunction_2()->get_number_of_data() > 1)
      for(unsigned i = 0; i < tgb_module.get_transitions()->size(); i++)
	SBL::Models::get_sample((*tgb_module.get_transitions())[i]).set_height(and_module.get_conjunction_1()->get_conjunction_1()->get_conjunction_2()->get_data(1)[i]);
    
    tgb_module.get_edges() = &and_module.get_conjunction_2()->get_data();
    if(and_module.get_conjunction_1()->get_conjunction_2()->get_number_of_data() > 0)
      tgb_module.get_weights() = &and_module.get_conjunction_1()->get_conjunction_2()->get_data();

  }

  inline void initialize(void)
  {
    Workflow_vertex conf_loader = this->m_workflow.template register_loader<File_loader>("Conformations Loader");
    Workflow_vertex energies_loader = this->m_workflow.register_loader(this->m_energy_loader, "Energies Loader");
    Workflow_vertex weights_loader = this->m_workflow.register_loader(this->m_weights_loader, "Weights Loader");
    Workflow_vertex edges_loader = this->m_workflow.register_loader(this->m_edges_loader, "Edges Loader");

    Workflow_vertex conf_and_energies = this->m_workflow.template make_conjunction<File_loader, Energy_loader>(conf_loader, energies_loader);
    Workflow_vertex conf_and_energies_and_weights = this->m_workflow.template make_conjunction<Conformations_and_energy_module, Weights_loader>(conf_and_energies, weights_loader);
    Workflow_vertex samples_and_edges = this->m_workflow.template make_conjunction<Conformations_and_energy_and_weights_module, Pair_indices_loader>
      (conf_and_energies_and_weights, edges_loader);

    Workflow_vertex tgb = this->m_workflow.template register_module<TGB_module>("Transition Graph Builder");
    this->m_workflow.make_module_flow(samples_and_edges, tgb, &set_samples_and_edges_for_tgb, "EL-samples and edges");
    
    this->m_workflow.set_end_module(tgb);
  }

  //! @}

};//end class Workflow

// Main
//i===============================================================================
int main(int argc, char *argv[])
{
  Workflow workflow("sbl-transition-graph-builder-from-DB-of-critical-points", "");
  workflow.start(argc, argv);
  return 0;
}
