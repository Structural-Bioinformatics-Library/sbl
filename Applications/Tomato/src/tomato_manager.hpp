#ifndef _TOMATO_MANAGER_HPP_
#define _TOMATO_MANAGER_HPP_

#include <boost/program_options.hpp>
#include <iostream>
#include <fstream>
#include "ABS-core/CADS/Persistence_toolbox.hpp"
#include <boost/archive/xml_iarchive.hpp>
#include <boost/archive/xml_oarchive.hpp>

template <class TomatoTraits>
class T_Tomato_manager{
public:

  // Attributes

public:

  std::string m_ifile_one_name;// input file name

  typename TomatoTraits::Options_manager m_options_manager;

  typename TomatoTraits::Energy_landscape_graph   m_el_graph;
  
  typename TomatoTraits::Tomato*                 m_tomato;

  std::string                            m_loaded_nng;

  // std::string                            m_saved_nng;

  double m_pers_delta;

  bool m_build_basins;
  


public:

  T_Tomato_manager(): m_options_manager("tomato"), m_build_basins(false), m_pers_delta(-1), m_loaded_nng(""){}
  ~T_Tomato_manager()  {}

  //read command line
  void parse_command_line(int argc, char*argv[]);

  //run the application
  void run_application();

  void load_samples_from_file();

  void build_nng();
  void run_tomato();
  
  const typename TomatoTraits::Tomato::DAG& get_output_dag()const{
    return m_tomato->get_DT();
  }

};

//Implementation

template <class TomatoTraits>
void T_Tomato_manager<TomatoTraits>::parse_command_line(int argc, char*argv[])
{

  try
    {

       boost::program_options::options_description 
	 default_desc = this->m_options_manager.get_options_description();

      typename boost::program_options::options_description desc("General options");
      desc.add_options()
	
	("pers_delta,p", boost::program_options::value<double>(&m_pers_delta),"The persistence threshold , when absent the threshold is set to infinity")

      ("build_basins,b", "When passed, this options allow computing the basins as described by the pseudo-gradient, equivalent to passing p = 0 ")
	("load-nng,L", boost::program_options::value<std::string>(&m_loaded_nng), "Load the NNG from file");
	// ("save-nng,S", boost::program_options::value<std::string>(&m_saved_nng), "Save(back up) the NNG to file");

      default_desc.add(desc);
  
      m_options_manager.parse_command_line(argc, argv, default_desc);
      m_options_manager.set_options();
      std::string message;
      if (!m_options_manager.is_valid(message))
	{
	  std::cerr << message << std::endl;
	  exit(EXIT_FAILURE);
	}

      this->m_build_basins =  this->m_options_manager.get_variables_map().count("build_basins");	

      if(m_options_manager.get_variables_map().count("load-nng"))
	m_options_manager.set_use_nng_query(false);
      if(m_options_manager.use_nng_query() == m_options_manager.get_variables_map().count("load-nng"))
	{
	  std::cerr << "Error: You have to load NN graph OR to construct it by the use of a proximity parameter(e.g range or k).\n";
	  std::exit(1);
	}

	// if(this->m_options_manager.get_variables_map().count("load-nng") &&
      // 	 this->m_options_manager.get_variables_map().count("save-nng"))
      // 	{
      // 	  std::cerr << "You cannot load and save NNG !" << std::endl;
      // 	  exit(EXIT_FAILURE);
      // 	}
	
    }
  catch(std::exception& e) 
    {
      std::cerr << "Error: " << e.what() << "\n";
      std::exit(1);
    }

}

//================================================================================
// application
//================================================================================

template <class TomatoTraits>
void T_Tomato_manager<TomatoTraits>::load_samples_from_file()
{
  this->m_options_manager.load_samples(std::back_inserter(m_el_graph));
  if(m_el_graph.size() != 0 && this->m_options_manager.get_variables_map().count("load-nng"))
    {
      std::cerr << "You cannot load NNG and provide samples files !" << std::endl;
      exit(EXIT_FAILURE);
    }

  if(this->m_options_manager.get_variables_map().count("load-nng"))
    {
      std::ifstream in(this->m_loaded_nng.c_str());
      boost::archive::xml_iarchive* xml = new boost::archive::xml_iarchive(in);
      *xml >> boost::serialization::make_nvp("el_graph", this->m_el_graph);
      delete xml;
      in.close();
      this->m_options_manager.log() << "--Samples loaded from nng file: " << m_el_graph.size() << std::endl;
    }
  else
    this->m_options_manager.log() << "--Samples loaded from samples file: " << m_el_graph.size() << std::endl;
}
template <class TomatoTraits>
void T_Tomato_manager<TomatoTraits>::build_nng(){

  typename TomatoTraits::NNG_builder nng_machine;

  m_el_graph.template build_nn_graph<typename TomatoTraits::Distance_type>(nng_machine, this->m_options_manager.nng_query());
  //perturb the landscape such that we only have distinct energy values
  //dump distances
  std::string output_distances_name = this->m_options_manager.get_output_prefix() + ".ndists";
  std::ofstream out_distances(output_distances_name.c_str());

  nng_machine.dump_histogram_of_distances(out_distances, m_el_graph.get_nn_graph());
  out_distances.close();


  std::string output_nng_name =  this->m_options_manager.get_output_prefix() + "_nng.xml";
  std::ofstream out(output_nng_name.c_str());
  boost::archive::xml_oarchive* xml = new boost::archive::xml_oarchive(out);
  *xml << boost::serialization::make_nvp("el_graph", this->m_el_graph);
  delete xml;
  out.close();
}


template <class TomatoTraits>
void T_Tomato_manager<TomatoTraits>::run_tomato(){

  typename TomatoTraits::Tomato::Intervals persistence_intervals;

  this->m_tomato = new typename TomatoTraits::Tomato(m_el_graph, m_pers_delta, persistence_intervals);

  Persistence_diagram_DS  pd(persistence_intervals);
  pd.compute_persistence_diagram(this->m_options_manager.get_output_prefix());

  std::string output_name = this->m_options_manager.get_output_prefix() + "_DT.eps";
  std::ofstream out_eps(output_name.c_str());
  
  typename TomatoTraits::Get_energy get_energy(m_tomato->get_DT());

  double min_energy = 0;
  for(typename TomatoTraits::Tomato::DAG::Minimal_elements_iterator
	it = m_tomato->get_DT().minimal_elements_begin();
      it != m_tomato->get_DT().minimal_elements_begin(); it++)
    if(it == m_tomato->get_DT().minimal_elements_begin())
      min_energy = m_tomato->get_DT()[*it].cp->get_energy();
    else
      if(min_energy > m_tomato->get_DT()[*it].cp->get_energy())
	min_energy = m_tomato->get_DT()[*it].cp->get_energy();

  double threshold = m_pers_delta + min_energy;
  if(m_pers_delta < 0)
    threshold = m_tomato->get_pers_delta() + min_energy;
  typename TomatoTraits::Forest_embedder embedder(m_tomato->get_DT(), 
						  m_tomato->trunked_DT_roots_begin(threshold), 
						  m_tomato->trunked_DT_roots_end(threshold), 
						  get_energy);
  typename TomatoTraits::Eps_displayer displayer(embedder, out_eps);
    

  // // show the persistence via DAG
  // displayer.set_straight_edges(false);
  // for(typename TomatoTraits::Tomato::DAG::Vertices_iterator it = m_tomato->get_DT().vertices_begin();
  //     it != m_tomato->get_DT().vertices_end(); it++)
  //   {
  //     displayer(*it);
  //     for(typename TomatoTraits::Tomato::DAG::Children_iterator jt = m_tomato->get_DT().children_begin(*it);
  // 	  jt != m_tomato->get_DT().children_end(*it); jt++)
  // 	displayer(*it, *jt);
  //   }


  //show the persistence blablabla
  for(typename TomatoTraits::Tomato::Trunked_DT_roots_iterator
	it = m_tomato->trunked_DT_roots_begin(threshold);
      it != m_tomato->trunked_DT_roots_end(threshold); it++)
    {
      std::vector<typename TomatoTraits::Tomato::DAG::Vertex> mins;
      m_tomato->get_DT().get_minimal_elements_from(*it,
						   std::back_inserter(mins));
      typename TomatoTraits::Tomato::DAG::Vertex min = mins[0];
      for(unsigned i = 0; i < mins.size(); i++)
	{
	  displayer(mins[i]);
	  if(m_tomato->get_DT()[mins[i] ].cp->get_energy() < 
	     m_tomato->get_DT()[min].cp->get_energy())
	    min = mins[i];
	}
      displayer(min, 1000);
    }

  for(typename TomatoTraits::Tomato::DAG::Vertices_iterator it = m_tomato->get_DT().vertices_begin();
      it != m_tomato->get_DT().vertices_end(); it++)
    if(!m_tomato->get_DT().is_minimal_element(*it) && 
       m_tomato->get_DT()[*it].cp->get_energy() <= threshold)
      {
  	assert(std::distance(m_tomato->get_DT().children_begin(*it),  
  			     m_tomato->get_DT().children_end(*it)) == 2);
  	typename TomatoTraits::Tomato::DAG::Children_iterator 
	  child_1 = m_tomato->get_DT().children_begin(*it);
  	typename TomatoTraits::Tomato::DAG::Children_iterator 
	  child_2 = child_1;
  	child_2++;

	//search the lowest minimum from child_1
	std::vector<typename TomatoTraits::Tomato::DAG::Vertex> mins;
	m_tomato->get_DT().get_minimal_elements_from(*child_1,
						     std::back_inserter(mins));
	typename TomatoTraits::Tomato::DAG::Vertex min_1 = mins[0];
	for(unsigned i = 1; i < mins.size(); i++)
	  if(m_tomato->get_DT()[mins[i] ].cp->get_energy() < 
	     m_tomato->get_DT()[min_1].cp->get_energy())
	    min_1 = mins[i];

	//search the lowest minimum from child_2
	mins.clear();
	m_tomato->get_DT().get_minimal_elements_from(*child_2,
						     std::back_inserter(mins));
	typename TomatoTraits::Tomato::DAG::Vertex min_2 = mins[0];
	for(unsigned i = 1; i < mins.size(); i++)
	  if(m_tomato->get_DT()[mins[i] ].cp->get_energy() < 
	     m_tomato->get_DT()[min_2].cp->get_energy())
	    min_2 = mins[i];
	
  	displayer(min_1, *it, min_2);
      }

  out_eps.close();

  std::string output_saddles_name = this->m_options_manager.get_output_prefix() + ".cpts";
  std::string output_tree_name = this->m_options_manager.get_output_prefix() + ".tree";
  std::ofstream out_saddles(output_saddles_name.c_str());
  std::ofstream out_tree(output_tree_name.c_str());

  m_tomato->dump_minima_and_saddles(out_saddles);
  m_tomato->dump_disconnectivity_tree(out_tree);

  if (m_build_basins){ 
    std::string output_bas_name = this->m_options_manager.get_output_prefix() + ".basins";
    std::ofstream out_bas(output_bas_name.c_str());
    m_tomato->rerun(m_pers_delta);
    m_tomato->dump_basins(out_bas);
  }

}

template <class TomatoTraits>
void T_Tomato_manager<TomatoTraits>::run_application()
{
  
  load_samples_from_file();

  if(!this->m_options_manager.get_variables_map().count("load-nng"))
    build_nng();

  m_el_graph.perturb_landscape();

   run_tomato();

   //STATISTICS TO BE PRINTED HERE
}
  

#endif
