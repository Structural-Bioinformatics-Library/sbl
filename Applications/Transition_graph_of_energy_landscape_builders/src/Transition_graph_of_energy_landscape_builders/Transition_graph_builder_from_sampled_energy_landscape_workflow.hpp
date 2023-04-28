// All rights reserved.
//
// This file is part of the STRUCTURAL BIOINFORMATICS LIBRARY (SBL, see http://sbl.inria.fr).
// Inria freely grants, for the duration of the copyright, the worldwide non-exclusive right
// to use this file for non-commercial research purposes only.
// This file remains at your institution and is not published, distributed, 
// or otherwise transferred or made available to other than institution employees
// and students involved in research under your supervision.
//
// NO COMMERCIAL USE, EXPLOITATION NOR DISTRIBUTION IS AUTHORIZED BY THIS LICENSE. 
// PLEASE CONTACT Inria IF SUCH USE IS DESIRED (sbl-contact@inria.fr).
//
// This file is provided "as is" and user undertakes to use the file on its own and entire liability. 
// Any express or implied warranties, including, but not limited to, the implied warranties of merchantability 
// and fitness for a particular purpose are disclaimed.
//
// You should have received a copy of the license along with SBL (see LICENSE.txt). 
// If not, see <http://sbl.inria.fr/license>
//
// Author(s)     : Frédéric Cazals <frederic.cazals@inria.fr>
//                 Tom Dreyfus <tom.dreyfus@inria.fr>
//                 Christine Roth <christine.roth@inria.fr>
//                
//

#ifndef _TRANSITION_GRAPH_BUILDER_FROM_SAMPLED_ENERGY_LANDSCAPE_WORKFLOW_HPP_
#define _TRANSITION_GRAPH_BUILDER_FROM_SAMPLED_ENERGY_LANDSCAPE_WORKFLOW_HPP_


/**
\file Transition_graph_builder_from_sampled_energy_landscape_workflow.hpp

   \brief  Generic workflow of \sbl_ref_package{Transition_graph_of_energy_landscape_builders} for reading the command line options of the applications and running the calculations.

   \author Frederic Cazals and Tom Dreyfus and Christine Roth

*/

#ifndef _SBL_MODULES_MODULE_BASED_WORKFLOW_HPP_
#include <SBL/Modules/Module_based_workflow.hpp>
#endif

//Loaders

#include <SBL/IO/Conformation_loader.h>

#ifndef _SBL_IO_NUMBERS_FILE_LOADER_HPP_
#include <SBL/IO/Numbers_file_loader.hpp>
#endif

//Modules

#ifndef _ENRICHED_NEAREST_NEIGHBORS_GRAPH_BUILDER_MODULE_HPP_
#include "Enriched_nearest_neighbors_graph_builder_module.hpp"
#endif

#ifndef _TRASNITION_GRAPH_BUILDER_FROM_DB_OF_CRITICAL_POINTS_MODULE_HPP_
#include "Transition_graph_builder_from_DB_of_critical_points_module.hpp"
#endif

#ifndef _SBL_MODULES_MORSE_THEORY_BASED_ANALYZER_MODULE_HPP_
#include <SBL/Modules/Morse_theory_based_analyzer_module.hpp>
#endif

#include <SBL/Models/Conformation_traits_vector.hpp>

//List of classes
template <class Traits> 
class T_Transition_graph_builder_from_sampled_energy_landscape_workflow;


/**
   \sbl_add_package_main_class{Transition_graph_of_energy_landscape_builders, T_Transition_graph_builder_from_sampled_energy_landscape_workflow, 
    Generic workflow of \sbl_ref_package{Transition_graph_of_energy_landscape_builders} for reading the command line options of the applications and running the calculations.,  

    \details This workflow instantiates three loaders and three modules:

    \li T_Transition_graph_builder_from_sampled_energy_landscape_workflow_workflow::Conformations_loader : loads conformations from PDB\, txt or xtc files.

    \li T_Transition_graph_builder_from_sampled_energy_landscape_workflow_workflow::Energy_loader : loads the energies of the loaded conformations.

    \li T_Transition_graph_builder_from_sampled_energy_landscape_workflow_workflow::Pair_indices_loader : loads pairs of indices corresponding to (saddles\, minima) edges.

    \li T_Transition_graph_builder_from_sampled_energy_landscape_workflow_workflow::NNG_module (optional): computes the nearest neighbor graph of the input conformations and add supplemental points to this NNG.

    \li T_Transition_graph_builder_from_sampled_energy_landscape_workflow_workflow::MTB_analyzer_module : runs Morse theory based analysis on the computed nearest neighbor graph\, if any.

    \li T_Transition_graph_builder_from_sampled_energy_landscape_workflow_workflow::TGB_module : builds the transition graph from a given database.

    \tparam Traits Traits class defining the types used in the applications of \sbl_ref_package{Transition_graph_of_energy_landscape_builders} (see T_Transition_graph_builder_from_sampled_energy_landscape_traits).  

   }
*/
template <class Traits> 
class T_Transition_graph_builder_from_sampled_energy_landscape_workflow
{

public:

  //! \copydoc SBL::IO::T_Conformation_loader
  typedef SBL::Models::T_Conformation_builder_cartesian_default<typename Traits::EL_sample_rep> Conformation_builder;
  typedef SBL::IO::T_Conformation_loader<Conformation_builder>           Conformations_loader;

  struct energy_tag{};
  //! \copydoc SBL::IO::T_Numbers_file_loader
  typedef SBL::IO::T_Numbers_file_loader<typename Traits::FT, energy_tag>                    Energy_loader;

  struct weight_tag{};
  //! \copydoc SBL::IO::T_Numbers_file_loader
  typedef SBL::IO::T_Numbers_file_loader<typename Traits::FT, weight_tag>                    Weights_loader;

  //! \copydoc SBL::IO::T_Numbers_file_loader
  typedef SBL::IO::T_Numbers_file_loader<std::pair<unsigned, unsigned> >                      Pair_indices_loader;

  //! \copydoc SBL::Modules::T_Enriched_nearest_neighbors_graph_builder_module
  typedef SBL::Modules::T_Enriched_nearest_neighbors_graph_builder_module<Traits>             NNG_module;

  //! \copydoc SBL::Modules::T_Morse_theory_based_analyzer_for_NNG_module
  typedef SBL::Modules::T_Morse_theory_based_analyzer_for_NNG_module<Traits>                  MTB_analyzer_module;

  //! \copydoc SBL::Modules::T_Transition_graph_builder_from_DB_of_critical_points_module
  typedef SBL::Modules::T_Transition_graph_builder_from_DB_of_critical_points_module<Traits>  TGB_module;

private:

  //! \copydoc SBL::Modules::Module_based_workflow::Vertex
  typedef typename SBL::Modules::Module_based_workflow::Vertex                    Workflow_vertex;

  //! \name Attributes
  //! @{

private:

  SBL::Modules::Module_based_workflow         m_workflow;
  
  Conformations_loader*                       m_conf_loader;
  
  Energy_loader*                              m_energy_loader;
  
  Weights_loader*                             m_weights_loader;

  Pair_indices_loader*                        m_sample_to_quench_loader;

  Workflow_vertex                             m_tgb;

  Workflow_vertex                             m_nng;

  Workflow_vertex                             m_mtb;

  //! \cond INTERNAL_PUBLIC_METHODS

  //! @}
  // \name Constructor
  //! @{

public:

  inline T_Transition_graph_builder_from_sampled_energy_landscape_workflow(const std::string& application_name, const std::string& specific_help);

  inline ~T_Transition_graph_builder_from_sampled_energy_landscape_workflow(void);

  //! \endcond
  
  //! @}
  //! \name Workflow
  //! @{

public:

  //! Starts the workflow by reading the command line options, and pushing on the stack the start vertex.
  inline void start(int argc, char *argv[]);

private :

  //! set the nearest neighbor graph for the MTB analyzer module.
  static inline void set_nng_for_MTB_analyzer(NNG_module* nng_module, MTB_analyzer_module* mtb_module);

  //! Initializes the workflow by adding loaders, modules, and flows.
  inline void build(void);
  
  //! Initializes the modules of the workflow with the loaded data
  inline void initialize(void);

public:

  //! Saves the output transition graph
  inline void save_transition_graph(void);

};//end class T_Transition_graph_builder_from_sampled_energy_landscape_workflow

//! \cond INTERNAL_PUBLIC_METHODS

template <class Traits>
T_Transition_graph_builder_from_sampled_energy_landscape_workflow<Traits>::
T_Transition_graph_builder_from_sampled_energy_landscape_workflow(const std::string& application_name, const std::string& specific_help)
  : m_workflow(application_name),
    m_energy_loader(new Energy_loader("Energy Loader", "File listing energies of conformations of an ensemble (with option --from-sampling).", "energies")), 
    m_weights_loader(new Weights_loader("Weights Loader", "File listing energies of conformations of an ensemble (with option --from-DB).", "weights")), 
    m_sample_to_quench_loader(new Pair_indices_loader("Map Sample to Local Minimum Loader", "File listing the pairs of indices of (sample_i, local_min_i).", "samples-to-mins"))
{
  this->m_workflow.add_helper("Compute the compressed transition graph associated to a sampled energy landscape based on nearest neighbors and watershed tranform analysis.\nThe input consists of conformations in PDB or Point_d format.\n" + specific_help);
  
  this->build();    
}

template <class Traits>
T_Transition_graph_builder_from_sampled_energy_landscape_workflow<Traits>::
~T_Transition_graph_builder_from_sampled_energy_landscape_workflow(void)
{
  delete this->m_energy_loader;
  delete this->m_weights_loader;
  delete this->m_sample_to_quench_loader;
}

//! \endcond

template <class Traits>
void
T_Transition_graph_builder_from_sampled_energy_landscape_workflow<Traits>::
set_nng_for_MTB_analyzer(NNG_module* nng_module, MTB_analyzer_module* mtb_module)
{
  mtb_module->get_nearest_neighbors_graph() = &nng_module->get_nearest_neighbors_graph();
  mtb_module->get_Morse_function() = new typename Traits::Morse_function();
  mtb_module->get_Morse_function()->graph = mtb_module->get_nearest_neighbors_graph();
}

template <class Traits>
void
T_Transition_graph_builder_from_sampled_energy_landscape_workflow<Traits>::
start(int argc, char *argv[])
{
  this->m_workflow.parse_command_line(argc, argv);  
  this->m_workflow.load();
  this->initialize();
  this->m_workflow.start();  
}

template <class Traits>
void
T_Transition_graph_builder_from_sampled_energy_landscape_workflow<Traits>::
initialize(void)
{
  //Initialize TGB module
  
  TGB_module& tgb_module = (TGB_module&)this->m_workflow.get_module(this->m_tgb);
  
  if(this->m_conf_loader->get_number_of_loaded_geometric_model_ensembles() > 1 && this->m_energy_loader->get_number_of_data() > 1)
    {
      tgb_module.get_minima() = &this->m_conf_loader->get_geometric_model_ensemble(0);
      tgb_module.get_transitions() = &this->m_conf_loader->get_geometric_model_ensemble(1);
      tgb_module.get_edges() = &this->m_sample_to_quench_loader->get_data(0);

      if(this->m_weights_loader->get_number_of_data() > 0)
	tgb_module.get_weights() = &this->m_weights_loader->get_data(0);
      
      for(unsigned i = 0; i < tgb_module.get_minima()->size(); i++)
	{
	  SBL::Models::T_Conformation_traits<typename Traits::EL_sample_rep>::set_height((*tgb_module.get_minima())[i], this->m_energy_loader->get_data(0)[i]);
	}
      
      for(unsigned i = 0; i < tgb_module.get_transitions()->size(); i++)
	SBL::Models::T_Conformation_traits<typename Traits::EL_sample_rep>::set_height((*tgb_module.get_transitions())[i], this->m_energy_loader->get_data(1)[i]);
    }


  //Initialize NNG module
  
  NNG_module& nng_module = (NNG_module&)this->m_workflow.get_module(this->m_nng);

  if(this->m_conf_loader->get_number_of_loaded_geometric_model_ensembles() > 0 && this->m_energy_loader->get_number_of_data() > 0)
    {
      nng_module.get_points() = &this->m_conf_loader->get_geometric_model_ensemble(0);
      for(unsigned i = 0; i < nng_module.get_points()->size(); i++)
	SBL::Models::T_Conformation_traits<typename Traits::EL_sample_rep>::set_height((*nng_module.get_points())[i], this->m_energy_loader->get_data(0)[i]);
    }
  if(this->m_conf_loader->get_number_of_loaded_geometric_model_ensembles() > 1 && this->m_energy_loader->get_number_of_data() > 1 &&
     this->m_sample_to_quench_loader->get_number_of_data() == 1)
    {
      nng_module.get_additional_points() = &this->m_conf_loader->get_geometric_model_ensemble(1);
      for(unsigned i = 0; i < nng_module.get_additional_points()->size(); i++)
	SBL::Models::T_Conformation_traits<typename Traits::EL_sample_rep>::set_height((*nng_module.get_additional_points())[i], this->m_energy_loader->get_data(1)[i]);
      nng_module.get_edges() = &this->m_sample_to_quench_loader->get_data(0);
    }
}

template <class Traits>
void
T_Transition_graph_builder_from_sampled_energy_landscape_workflow<Traits>::
build(void)
{
  this->m_conf_loader = this->m_workflow.template add_loader<Conformations_loader>("Conformations Loader");
  this->m_workflow.add_loader(*this->m_energy_loader, "Energies Loader");
  this->m_workflow.add_loader(*this->m_weights_loader, "Weights Loader");
  this->m_workflow.add_loader(*this->m_sample_to_quench_loader, "Sample to Quench Map Loader");

  this->m_tgb = this->m_workflow.template register_module<TGB_module>("TG Builder from DB");
  this->m_nng = this->m_workflow.template register_module<NNG_module>("NNG Builder");
  this->m_mtb = this->m_workflow.template register_module<MTB_analyzer_module>("MTB Analysis");
  this->m_workflow.make_module_flow(this->m_nng, this->m_mtb, &set_nng_for_MTB_analyzer, "NNG");

  this->m_workflow.make_optional_module(this->m_tgb, "from-DB", "Compute the Transition Graph from a database");
  this->m_workflow.make_optional_module(this->m_nng, "from-sampling", "Compute the Transition Graph from a sampling");
  this->m_workflow.set_start_module(this->m_tgb);
  this->m_workflow.set_start_module(this->m_nng);
  this->m_workflow.set_end_module(this->m_tgb);
  this->m_workflow.set_end_module(this->m_nng);
  this->m_workflow.set_end_module(this->m_mtb);
}

template <class Traits>
void
T_Transition_graph_builder_from_sampled_energy_landscape_workflow<Traits>::
save_transition_graph(void)
{
  if(((MTB_analyzer_module&)this->m_workflow.get_module(this->m_mtb)).get_nearest_neighbors_graph() == NULL)
    return;
  
  typename Traits::Nearest_neighbors_graph& 
    nng = *((MTB_analyzer_module&)this->m_workflow.get_module(this->m_mtb)).get_nearest_neighbors_graph();
  typename Traits::Transition_graph G;

  std::map<typename boost::graph_traits<typename Traits::Nearest_neighbors_graph>::vertex_descriptor, typename Traits::Transition_graph_traits::Minimum> 
    minima_map;

  //add one minimum in the transition graph per minimum in the MSW chain complex
  for(typename MTB_analyzer_module::Morse_Smale_Witten_chain_complex::Critical_vertices_of_same_index_iterator 
	it = ((MTB_analyzer_module&)this->m_workflow.get_module(this->m_mtb)).get_Morse_Smale_Witten_chain_complex()->critical_vertices_begin(0);
      it != ((MTB_analyzer_module&)this->m_workflow.get_module(this->m_mtb)).get_Morse_Smale_Witten_chain_complex()->critical_vertices_end(0);
      it++)
    {
      typename boost::graph_traits<typename Traits::Nearest_neighbors_graph>::vertex_descriptor
	v = ((MTB_analyzer_module&)this->m_workflow.get_module(this->m_mtb)).get_Morse_Smale_Witten_chain_complex()->get_critical_point(*it);

      typename Traits::Transition_graph_traits::Minimum m = Traits::Transition_graph_traits::add_minimum(nng[v], G);
      minima_map.insert(std::make_pair(v, m));
      double weight = (double)
	(1 + ((MTB_analyzer_module&)this->m_workflow.get_module(this->m_mtb)).
	 get_Morse_Smale_Witten_chain_complex()->get_stable_manifold(*it).size()) / (double)boost::num_vertices(nng);
      Traits::Transition_graph_traits::set_weight(G, m, weight);

      // //weight of the basin is the sum of the weights of all its samples
      // std::vector<typename Traits::Morse_function::Point> basin;
      // std::copy(((MTB_analyzer_module&)this->m_workflow.get_module(this->m_mtb)).
      // 		get_Morse_Smale_Witten_chain_complex()->get_stable_manifold(*it).begin(),
      // 		((MTB_analyzer_module&)this->m_workflow.get_module(this->m_mtb)).
      // 		get_Morse_Smale_Witten_chain_complex()->get_stable_manifold(*it).end(),
      // 		std::back_inserter(basin));
      // for(unsigned i = 0; i < basin.size(); i++)
      // 	if(Traits::Transition_graph_traits::is_minimum(basin[i], G))
      // 	  weight += Traits::Transition_graph_traits::get_weight(G, basin[i]);
      // Traits::Transition_graph_traits::set_weight(G, m, weight);
    }

  //add one transition state in the transition graph per 1-saddle in
  //the MSW chain complex, and link them to the incident minima.
  for(typename MTB_analyzer_module::Morse_Smale_Witten_chain_complex::Critical_vertices_of_same_index_iterator 
	it = ((MTB_analyzer_module&)this->m_workflow.get_module(this->m_mtb)).get_Morse_Smale_Witten_chain_complex()->critical_vertices_begin(1);
      it != ((MTB_analyzer_module&)this->m_workflow.get_module(this->m_mtb)).get_Morse_Smale_Witten_chain_complex()->critical_vertices_end(1);
      it++)
    {
     typename boost::graph_traits<typename Traits::Nearest_neighbors_graph>::vertex_descriptor
	ts_nng = ((MTB_analyzer_module&)this->m_workflow.get_module(this->m_mtb)).get_Morse_Smale_Witten_chain_complex()->get_critical_point(*it);

      //If there are monkey saddles, duplicate the points in the transition graph:
      for(typename MTB_analyzer_module::Morse_Smale_Witten_chain_complex::Faces_iterator 
	    jt = ((MTB_analyzer_module&)this->m_workflow.get_module(this->m_mtb)).get_Morse_Smale_Witten_chain_complex()->faces_begin(*it);
	  jt != ((MTB_analyzer_module&)this->m_workflow.get_module(this->m_mtb)).get_Morse_Smale_Witten_chain_complex()->faces_end(*it);
	  jt++)
	for(typename MTB_analyzer_module::Morse_Smale_Witten_chain_complex::Faces_iterator 
	      kt = jt;
	    kt != ((MTB_analyzer_module&)this->m_workflow.get_module(this->m_mtb)).get_Morse_Smale_Witten_chain_complex()->faces_end(*it);
	    kt++)
	  if(jt != kt)
	    {
	      typename boost::graph_traits<typename Traits::Nearest_neighbors_graph>::vertex_descriptor
		m1_nng = ((MTB_analyzer_module&)this->m_workflow.get_module(this->m_mtb)).get_Morse_Smale_Witten_chain_complex()->
		get_critical_point(*jt);
	      typename boost::graph_traits<typename Traits::Nearest_neighbors_graph>::vertex_descriptor
		m2_nng = ((MTB_analyzer_module&)this->m_workflow.get_module(this->m_mtb)).get_Morse_Smale_Witten_chain_complex()->
		get_critical_point(*kt);

	      //check that the transition state does not exist
	      bool is_existing = false;
	      for(typename Traits::Transition_graph_traits::Incident_transition_states_iterator
		    ts_it = Traits::Transition_graph_traits::transition_states(minima_map[m1_nng], G).first;
		  ts_it != Traits::Transition_graph_traits::transition_states(minima_map[m1_nng], G).second && !is_existing;
		  ts_it++)
		{
		  if(Traits::Transition_graph_traits::minima(*ts_it, G).first == minima_map[m2_nng] ||
		     Traits::Transition_graph_traits::minima(*ts_it, G).second == minima_map[m2_nng])
		    is_existing = true;
		}
	      if(!is_existing)
		Traits::Transition_graph_traits::add_transition_state(minima_map[m1_nng], minima_map[m2_nng], nng[ts_nng], G);
	    }
    }
	
  std::ofstream out((this->m_workflow.get_output_prefix() + "_wtg.xml").c_str());
  boost::archive::xml_oarchive* archive = new boost::archive::xml_oarchive(out);
  *archive << boost::serialization::make_nvp("transition_graph", G);
  delete archive;
  out.close();
    
}

#endif
