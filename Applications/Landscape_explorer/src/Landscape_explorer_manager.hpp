#include <SBL/Models/Default_application.hpp>
#include <boost/archive/xml_oarchive.hpp>
#include<boost/progress.hpp>
#include<boost/serialization/utility.hpp>

#include <boost/archive/xml_iarchive.hpp>
#include <boost/archive/xml_oarchive.hpp>
#include <boost/archive/binary_oarchive.hpp>
#include <boost/archive/binary_iarchive.hpp>
#include <boost/serialization/map.hpp> 
#include <boost/filesystem/path.hpp> 
#include <iostream>
#include <string>

using namespace SBL;
using namespace Models;

template <class TRRTSamplerTraits>
class T_TRRT_sampler_manager : public Default_application
{

private:

 
  std::string m_quench;
  std::string m_extend_mode;

  typename TRRTSamplerTraits::Sample_rep* m_init_point;
  std::string m_output_prefix;
  std::vector< std::pair<double,double> > m_bbox;

  typename TRRTSamplerTraits::Sample_generator* m_sample_gen;

  typename TRRTSamplerTraits::TRRT_sampler* m_trrt;

  typename TRRTSamplerTraits::NNG_query* m_query;

  typename TRRTSamplerTraits::Energy_landscape_graph* m_el_graph;
  typename TRRTSamplerTraits::Tomato*                 m_tomato;
  typename TRRTSamplerTraits::Tomato::Intervals*      m_persistence_intervals;

  unsigned m_nb_nn_tomato;
  
  double                                 m_trrt_time;

public:

  T_TRRT_sampler_manager() : Default_application("TRRT_sampler"),
			     m_nb_samples(1000),
			     m_T(70), 
			     m_lambda_Tmf(1.1),
			     m_nb_fails_mode_trans(100),
			     m_nb_fails_mode_min(10),
			     m_delta(0.1),
			     m_Boltz_K(3.297*pow(10, -27)),
			     m_R_gas(8.31),
			     m_output_prefix("test"),
			     m_init_point(NULL),
			     m_sample_gen(NULL),
			     m_extend_mode("a"),
			     m_nb_nn_tomato(0),
			     m_el_graph(NULL),
			     m_tomato(NULL),
			     m_persistence_intervals(NULL),
			     m_trrt_time(0),
    m_quench("mins"),
    m_pivots_file_name(""),
    m_config_file_name(""),
    m_trrt_sampler_file_name("")
  {

  }
  ~T_TRRT_sampler_manager()
  {
  }


  void parse_command_line(int argc, char *argv[]);

  void run_application();

  template<class Distance>
  void make_compare_distances();

  void dump_xml_summary();
 

  void quench_samples();

};



template <class TRRTSamplerTraits>
void T_TRRT_sampler_manager<TRRTSamplerTraits>::parse_command_line(int argc, char *argv[])
{
  boost::program_options::options_description& description = Default_application::get_options_description();

  description.add_options()
    ("filename,f", boost::program_options::value<std::string>(&this->m_config_file_name), "Configuration file name")
    ("tree-filename,L", boost::program_options::value<std::string>(&this->m_trrt_sampler_file_name), "Load a trr tree from file to perform analysis")
    ("extend-mode,e", boost::program_options::value<std::string>(&this->m_extend_mode), "Extend mode: interpolation vs moveset")
    ("quench,q", boost::program_options::value<std::string>(&this->m_quench), "Quench all points in TRRT(all) or just the minima from tomato (mins)")

;

  boost::program_options::variables_map vm; 
  boost::program_options::store(boost::program_options::parse_command_line(argc, argv, description), vm);
  boost::program_options::notify(vm);

  if(Default_application::is_help())
      {
	std::cerr << description << std::endl;
	exit(EXIT_FAILURE);
      }

  if(!vm.count("filename") && !vm.count("tree-filename"))
      {
	std::cerr << "You have to provide a configuration file (-f)" << std::endl;
	exit(EXIT_FAILURE);
      }
  
}



template <class TRRTSamplerTraits>
void T_TRRT_sampler_manager<TRRTSamplerTraits>::run_application()
{

  if (m_config_file_name != "") {
    load_config_file();
  
    m_sample_gen = new typename TRRTSamplerTraits::Sample_generator(m_bbox.begin(), m_bbox.end());
    if(m_init_point != NULL)
      m_sample_gen->set_init_point(*m_init_point);

    // std::list<typename TRRTSamplerTraits::Sample_rep*> pivots;
    // if(this->m_pivots_file_name.compare("") == 0)
    //   {
    // 	typename TRRTSamplerTraits::NNG_query query_tmp;
    // 	for(unsigned i = 0; i < 10000; i++)
    // 	  query_tmp.add_new_point(m_sample_gen->get_next_sample());
    // 	query_tmp.reset(10);
    // 	std::copy(query_tmp.pivots_begin(), query_tmp.pivots_end(), std::back_inserter(pivots));
    //   }
    // else
    //   {
    // 	std::list<typename TRRTSamplerTraits::Sample_rep*> pivots;
    // 	std::ifstream in_pivots(this->m_pivots_file_name.c_str());
    // 	boost::archive::xmliarchive* xml_pivots = new boost::archive::xml_iarchive(in_pivots);
    // 	*xml_pivots >> boost::serialization::make_nvp("samples", pivots);
    // 	delete xml_pivots;
    // 	in_pivots.close();
    //   }

    m_query = new typename TRRTSamplerTraits::NNG_query();
    // for(typename std::list<typename TRRTSamplerTraits::Sample_rep*>::iterator it = pivots.begin(); it != pivots.end(); it++)
    //   m_query->add_new_point(*it);
    // m_query->reset(pivots.size());
    // m_query->set_looseness(1);
    // std::cout<<"I have read : "<<pivots.size()<<"  pivots.."<<std::endl;

    m_trrt = new typename TRRTSamplerTraits::TRRT_sampler(*m_query, *m_sample_gen);
    this->m_trrt->set_naive_query_mode(true);
    if(this->m_nnq_mode.compare("nnq_l") == 0)
      this->m_trrt->set_naive_query_mode(false);
    
    m_trrt->set_params(m_lambda_Tmf, m_T, m_nb_fails_mode_min, m_delta, m_Boltz_K, m_R_gas, m_extend_mode);
    CGAL::Timer timer;
    timer.start();
    m_trrt->init_tree();
    boost::progress_display show_progress(m_nb_samples);
    unsigned n = 1;
    while(boost::num_vertices(m_trrt->get_tree()) < m_nb_samples)
      {
	m_trrt->grow_tree();
	if(n < boost::num_vertices(m_trrt->get_tree()))
	  {
	    n++;
	    ++show_progress;
	  }
      }
    timer.stop();
    this->m_trrt_time = timer.time();
    std::cout  << "Time: "<< (double)timer.time()/m_nb_samples << std::endl;

  }

  if (m_trrt_sampler_file_name != ""){
    m_sample_gen = new typename TRRTSamplerTraits::Sample_generator(m_bbox.begin(), m_bbox.end());
    load_trrt_sampler_from_file();
    inferr_prefix();
    
  }
  if (m_quench == "all") quench_samples();
  
    // std::string output_samples = m_output_prefix + ".enl";
    // std::ofstream out_samples(output_samples.c_str());
    // m_trrt->dump_samples(out_samples);
  
  // std::cout << "Metropolis acceptance ratio: " << ((double)m_trrt->Tmf_divisions / (m_trrt->Tmf_multiplications + m_trrt->Tmf_divisions)) << std::endl;
  // std::cout << "energy decrease total ratio: " << ((double)m_trrt->m_decrease_energy) << std::endl;
  // std::cout << "Metropolis acceptance total ratio: " << ((double)m_trrt->Tmf_divisions / (m_trrt->Tmf_multiplications + m_trrt->Tmf_divisions + m_trrt->m_decrease_energy)) << std::endl;
  // std::cout << "Metropolis failed total ratio: " << ((double)m_trrt->Tmf_multiplications / (m_trrt->Tmf_multiplications + m_trrt->Tmf_divisions + m_trrt->m_decrease_energy)) << std::endl;

  std::cout<<"Statistics: "<<(double)m_trrt->m_decrease_energy<<" "
	   <<(double)m_trrt->Tmf_divisions<<" "
	   <<(double)m_trrt->Tmf_multiplications<<" "
	   <<((double)m_trrt->Tmf_divisions / (m_trrt->Tmf_multiplications + m_trrt->Tmf_divisions))<<std::endl;

  //delete query;

}


template <class TRRTSamplerTraits>
void T_TRRT_sampler_manager<TRRTSamplerTraits>::dump_tree_xml()
{
  std::string filename_bin = m_output_prefix + "_samples.bin";
  std::ofstream out_bin(filename_bin.c_str(), std::ios::binary);
  boost::archive::binary_oarchive* bin = new boost::archive::binary_oarchive(out_bin);
  std::list<typename TRRTSamplerTraits::Sample_rep*> samples;
  for(typename boost::graph_traits<typename TRRTSamplerTraits::TRRT_sampler::Tree>::vertex_iterator
	it = boost::vertices(m_trrt->get_tree()).first; it != boost::vertices(m_trrt->get_tree()).second; it++) 
    samples.push_back(m_trrt->get_tree()[*it].sample);
  *bin << boost::serialization::make_nvp("samples",  samples);
  delete bin;
  out_bin.close();

  std::string filename_tree = m_output_prefix + "_tree_sampler.xml";
  std::ofstream out_tree(filename_tree.c_str());
  boost::archive::xml_oarchive* xml = new boost::archive::xml_oarchive(out_tree);
  boost::filesystem::path filename_bin_path(filename_bin);
  std::string filename_bin_alone = filename_bin_path.filename().string();
  std::cout<<"Binary file name when saving: "<<filename_bin_alone<<std::endl<<std::endl;
  *xml << boost::serialization::make_nvp("samples_file_name", filename_bin_alone);
  *xml << boost::serialization::make_nvp("tree_sampler",  m_trrt);
  *xml << boost::serialization::make_nvp("time", this->m_trrt_time);


  //add the stats for Tomato
  if(this->with_run_tomato())
    {
      std::vector<typename TRRTSamplerTraits::Energy_landscape_graph::NNG_vertex> component(boost::num_vertices(this->m_el_graph->get_nn_graph()));
      int n = boost::connected_components(this->m_el_graph->get_nn_graph(), &component[0]);
  
      *xml << boost::serialization::make_nvp("nn_graph_ccs",  n);
      n = m_tomato->get_number_of_critical_points_of_index(0);
      *xml << boost::serialization::make_nvp("nb_tomato_minima",  n);
      n = m_tomato->get_number_of_critical_points_of_index(1);
      *xml << boost::serialization::make_nvp("nb_tomato_saddle_1",  n);
      *xml << boost::serialization::make_nvp("persistence_intervals",  *this->m_persistence_intervals);
      m_tomato->serialize_disconnectivity_tree(*xml);
    }

  delete xml;
  out_tree.close();
}


template <class TRRTSamplerTraits>
template <class Distance>
void T_TRRT_sampler_manager<TRRTSamplerTraits>::make_compare_distances()
{
  Distance dist;
  
  for(typename TRRTSamplerTraits::TRRT_sampler::Edge_iterator 
	it = boost::edges(m_trrt->get_tree()).first; it != boost::edges(m_trrt->get_tree()).second; it++) 
    m_trrt->get_tree()[*it].compare_distance = dist(m_trrt->get_tree()[boost::source(*it, m_trrt->get_tree())].sample, 
						    m_trrt->get_tree()[boost::target(*it, m_trrt->get_tree())].sample);  
}


template <class TRRTSamplerTraits>
void T_TRRT_sampler_manager<TRRTSamplerTraits>::dump_tree_eps()
{
 std::string output_samples = m_output_prefix + ".enl";
  std::ofstream out_samples(output_samples.c_str());

  typename TRRTSamplerTraits::Forest_embedder 
    embedder(m_trrt->get_tree(), boost::vertices(m_trrt->get_tree()).first,  boost::vertices(m_trrt->get_tree()).second);
  
  std::string output_tree = m_output_prefix + ".eps";
  std::ofstream out_eps(output_tree.c_str());
  typename TRRTSamplerTraits::Eps_displayer displayer(embedder, out_eps);
  //for each vertex v:

  // typename TRRT_sampler::Tree& tree = m_trrt.get_tree();
  typename TRRTSamplerTraits::TRRT_sampler::Vertex_iterator vit = boost::vertices(m_trrt->get_tree()).first, 
    vie = boost::vertices(m_trrt->get_tree()).second;
  for(; vit != vie; vit++)    displayer(*vit);

  typename TRRTSamplerTraits::TRRT_sampler::Edge_iterator eit = boost::edges(m_trrt->get_tree()).first, 
    eie = boost::edges(m_trrt->get_tree()).second;
  for(; eit != eie; eit++)  displayer(boost::source(*eit, m_trrt->get_tree()), boost::target(*eit, m_trrt->get_tree()));
}

template <class TRRTSamplerTraits> 
template <class Distance>
void T_TRRT_sampler_manager<TRRTSamplerTraits>::dump_tree_histograms()
{
  Distance dist;

  std::string output_ehist ="stats_"+ m_output_prefix + ".ehist";
  std::ofstream out_ehist(output_ehist.c_str());
  
  
  std::string output_dhist ="stats_"+ m_output_prefix + ".dhist";
  std::ofstream out_dhist(output_dhist.c_str());

  typename TRRTSamplerTraits::TRRT_sampler::Vertex_iterator vit = boost::vertices(m_trrt->get_tree()).first, 
    vie = boost::vertices(m_trrt->get_tree()).second;
  for(; vit != vie; vit++){ 
    out_ehist << m_trrt->get_tree()[*vit].energy<<std::endl;
    // std::cout<<"check point: "<<    m_trrt->get_tree()[*vit].sample->get_point() << std::endl;
  }

  // std::cout<<"Done vertices hist"<<std::endl;
  typename TRRTSamplerTraits::TRRT_sampler::Edge_iterator eit = boost::edges(m_trrt->get_tree()).first, 
    eie = boost::edges(m_trrt->get_tree()).second;
  
  for(; eit != eie; eit++) {
    //  std::cout<<"lrmsd edges: "<<    m_trrt->get_tree()[boost::source(*eit, m_trrt->get_tree())].sample->dimension() << std::endl;
    //std::cout<<"lrmsd edges: "<<    m_trrt->get_tree()[boost::target(*eit, m_trrt->get_tree())].sample->dimension() << std::endl;

    out_dhist << m_trrt->get_tree()[*eit].compare_distance <<std::endl;
  }
    std::string output_accept= "stats_"+ m_output_prefix + "_accept_lrmsd_denergy.plot";
    std::ofstream out_accept(output_accept.c_str());
    std::string output_reject = "stats_"+ m_output_prefix + "_reject_lrmsd_denergy.plot";
    std::ofstream out_reject(output_reject.c_str());

    typename TRRTSamplerTraits::TRRT_sampler::Sample_pair_to_energy_map::iterator ait =  m_trrt->get_accepted_metro_map().begin(), aie =  m_trrt->get_accepted_metro_map().end();  
    typename TRRTSamplerTraits::TRRT_sampler::Sample_pair_to_energy_map::iterator rit =  m_trrt->get_reject_map().begin(), rie =  m_trrt->get_reject_map().end();
    
    for(; ait != aie; ait++) 
      out_reject << dist((ait->first).first,(ait->first).second)<<" "<< ait->second  <<std::endl;
    for(; rit != rie; rit++) 
      out_reject << dist((rit->first).first,(rit->first).second)<<" "<< rit->second  <<std::endl;
  

}
