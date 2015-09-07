#include <SBL/Modules/Module_based_workflow.hpp>

#include <SBL/Models/Conformations_file_loader.hpp>
#include <SBL/IO/Numbers_file_loader.hpp>

#include "Enriched_nearest_neighbors_graph_builder_module.hpp"
#include "Transition_graph_builder_from_DB_of_critical_points_module.hpp"
#include <SBL/Modules/Morse_theory_based_analyzer_module.hpp>

template <class Traits> 
class T_Transition_graph_builder_from_sampled_energy_landscape_workflow
{

public:

  typedef SBL::Models::T_Conformations_file_loader<typename Traits::EL_sample>    Conformations_loader;

  typedef SBL::Models::T_Numbers_file_loader<typename Traits::FT>                 Energy_loader;

  typedef SBL::Models::T_Numbers_file_loader<std::pair<unsigned, unsigned> >      Pair_indices_loader;

  typedef SBL::Modules::T_Enriched_nearest_neighbors_graph_builder_module<Traits> NNG_module;

  typedef SBL::Modules::T_Morse_theory_based_analyzer_for_NNG_module<Traits>      MTB_analyzer_module;

  typedef SBL::Modules::T_Transition_graph_builder_from_DB_of_critical_points_module<Traits>  TGB_module;

private:

  typedef typename SBL::Modules::Module_based_workflow::Vertex                    Workflow_vertex;

  //! \name Attributes
  //! @{

private:

  SBL::Modules::Module_based_workflow         m_workflow;
  
  Conformations_loader*                       m_conf_loader;
  
  Energy_loader                               m_energy_loader;

  Pair_indices_loader                         m_sample_to_quench_loader;

  Workflow_vertex                             m_nng;

  Workflow_vertex                             m_mtb;

  //! @}
  // \name Constructor
  //! @{

public:

  inline T_Transition_graph_builder_from_sampled_energy_landscape_workflow(const std::string& application_name, const std::string& specific_help);

  //! @}
  //! \name Workflow
  //! @{

public:

  inline void start(int argc, char *argv[]);

private :
  
  static inline void set_nng_for_MTB_analyzer(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out);

  inline void build(void);
  
  inline void initialize(void);

public:

  inline void save_transition_graph(void);

};//end class T_Transition_graph_builder_from_sampled_energy_landscape_workflow

template <class Traits>
T_Transition_graph_builder_from_sampled_energy_landscape_workflow<Traits>::
T_Transition_graph_builder_from_sampled_energy_landscape_workflow(const std::string& application_name, const std::string& specific_help)
  : m_workflow(application_name),
    m_energy_loader("Energy Loader", "File providing one energy per conformation of an ensemble (txt file).", "energies"), 
    m_sample_to_quench_loader("Map Sample to Local Minimum Loader", "File listing the pairs of indices of (sample_i, local_min_i).", "samples-to-mins")
{
  this->m_workflow.add_helper("Compute the compressed transition graph associated to a sampled energy landscape based on nearest neighbors and watershed tranform analysis.\nThe input consists of conformations in PDB or Point_d format.\n" + specific_help);
  
  this->build();    
}

template <class Traits>
void
T_Transition_graph_builder_from_sampled_energy_landscape_workflow<Traits>::
set_nng_for_MTB_analyzer(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
{
  NNG_module& nng_module = (NNG_module&)module_in;
  MTB_analyzer_module& mtb_module = (MTB_analyzer_module&)module_out;

  mtb_module.get_nearest_neighbors_graph() = &nng_module.get_nearest_neighbors_graph();
  mtb_module.get_Morse_function() = new typename Traits::Morse_function();
  mtb_module.get_Morse_function()->graph = mtb_module.get_nearest_neighbors_graph();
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
  NNG_module& nng_module = (NNG_module&)this->m_workflow.get_module(this->m_nng);

  if(this->m_conf_loader->get_number_of_loaded_geometric_model_ensembles() > 0 && this->m_energy_loader.get_number_of_data() > 0)
    {
      nng_module.get_points() = &this->m_conf_loader->get_geometric_model_ensemble(0);
      for(unsigned i = 0; i < nng_module.get_points()->size(); i++)
	SBL::Models::get_sample((*nng_module.get_points())[i]).set_height(this->m_energy_loader.get_data(0)[i]);
    }
  if(this->m_conf_loader->get_number_of_loaded_geometric_model_ensembles() > 1 && this->m_energy_loader.get_number_of_data() > 1 &&
     this->m_sample_to_quench_loader.get_number_of_data() == 1)
    {
      nng_module.get_additional_points() = &this->m_conf_loader->get_geometric_model_ensemble(1);
      for(unsigned i = 0; i < nng_module.get_additional_points()->size(); i++)
	SBL::Models::get_sample((*nng_module.get_additional_points())[i]).set_height(this->m_energy_loader.get_data(1)[i]);
      nng_module.get_edges() = &this->m_sample_to_quench_loader.get_data(0);
    }
}

template <class Traits>
void
T_Transition_graph_builder_from_sampled_energy_landscape_workflow<Traits>::
build(void)
{
  this->m_conf_loader = this->m_workflow.template register_loader<Conformations_loader>("Conformations Loader");
  this->m_workflow.register_loader(this->m_energy_loader, "Energies Loader");
  this->m_workflow.register_loader(this->m_sample_to_quench_loader, "Sample to Quench Map Loader");

  Workflow_vertex tgb = this->m_workflow.template register_module<TGB_module>("TG Builder from DB");
  this->m_nng = this->m_workflow.template register_module<NNG_module>("NNG Builder");
  this->m_mtb = this->m_workflow.template register_module<MTB_analyzer_module>("MTB Analysis");
  this->m_workflow.make_module_flow(this->m_nng, this->m_mtb, &set_nng_for_MTB_analyzer, "NNG");

  this->m_workflow.make_optional_module(tgb, "from-DB", "Compute the Transition Graph from a database");
  this->m_workflow.make_optional_module(this->m_nng, "from-sampling", "Compute the Transition Graph from a sampling");
  this->m_workflow.set_start_module(tgb);
  this->m_workflow.set_start_module(this->m_nng);
  this->m_workflow.set_end_module(tgb);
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
	m_nng = ((MTB_analyzer_module&)this->m_workflow.get_module(this->m_mtb)).get_Morse_Smale_Witten_chain_complex()->get_critical_point(*it).index();

      typename Traits::Transition_graph_traits::Minimum m = Traits::Transition_graph_traits::add_minimum(nng[m_nng], G);
      minima_map.insert(std::make_pair(m_nng, m));
      double weight = (double)
	(1 + ((MTB_analyzer_module&)this->m_workflow.get_module(this->m_mtb)).
	 get_Morse_Smale_Witten_chain_complex()->get_stable_manifold(*it).size()) / (double)boost::num_vertices(nng);

      //weight of the basin is the sum of the weights of all its samples
      std::vector<typename Traits::Morse_function::Point> basin;
      std::copy(((MTB_analyzer_module&)this->m_workflow.get_module(this->m_mtb)).
		get_Morse_Smale_Witten_chain_complex()->get_stable_manifold(*it).begin(),
		((MTB_analyzer_module&)this->m_workflow.get_module(this->m_mtb)).
		get_Morse_Smale_Witten_chain_complex()->get_stable_manifold(*it).end(),
		std::back_inserter(basin));
      for(unsigned i = 0; i < basin.size(); i++)
	if(Traits::Transition_graph_traits::is_minimum(basin[i].index(), G))
	  weight += Traits::Transition_graph_traits::get_weight(G, basin[i].index());
      Traits::Transition_graph_traits::set_weight(G, m, weight);
    }

  //add one transition state in the transition graph per 1-saddle in
  //the MSW chain complex, and link them to the incident minima.
  for(typename MTB_analyzer_module::Morse_Smale_Witten_chain_complex::Critical_vertices_of_same_index_iterator 
	it = ((MTB_analyzer_module&)this->m_workflow.get_module(this->m_mtb)).get_Morse_Smale_Witten_chain_complex()->critical_vertices_begin(1);
      it != ((MTB_analyzer_module&)this->m_workflow.get_module(this->m_mtb)).get_Morse_Smale_Witten_chain_complex()->critical_vertices_end(1);
      it++)
    {
     typename boost::graph_traits<typename Traits::Nearest_neighbors_graph>::vertex_descriptor
	ts_nng = ((MTB_analyzer_module&)this->m_workflow.get_module(this->m_mtb)).get_Morse_Smale_Witten_chain_complex()->get_critical_point(*it).index();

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
		get_critical_point(*jt).index();
	      typename boost::graph_traits<typename Traits::Nearest_neighbors_graph>::vertex_descriptor
		m2_nng = ((MTB_analyzer_module&)this->m_workflow.get_module(this->m_mtb)).get_Morse_Smale_Witten_chain_complex()->
		get_critical_point(*kt).index();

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
	
  std::ofstream out((this->m_workflow.get_output_prefix() + "_weighted_transition_graph.xml").c_str());
  boost::archive::xml_oarchive* archive = new boost::archive::xml_oarchive(out);
  *archive << boost::serialization::make_nvp("transition_graph", G);
  delete archive;
  out.close();
    
}
