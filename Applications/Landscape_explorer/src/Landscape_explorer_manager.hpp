#include <SBL/Models/Default_application.hpp>
#include <SBL/Models/Points_d_file_loader.hpp>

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
#include <CGAL/Timer.h>
using namespace SBL;
using namespace Models;

template <class LandscapeExplorerTraits>
class T_Landscape_explorer_manager : public Default_application
{

  typedef T_Points_d_file_loader<typename LandscapeExplorerTraits::Distance_function::Kernel::Point_d>                             File_loader; 


private:

 
  std::string m_quench;

  std::string m_output_prefix;

  std::string m_landscape_sampler_file_name;

  std::string m_multi_init_point_file_name;
  
  std::string m_check_point_file_name;

  std::string m_mode;

  typename LandscapeExplorerTraits::Parameters_loader* m_params_loader;

  typename LandscapeExplorerTraits::Sample_generator* m_sample_gen;

  typename LandscapeExplorerTraits::Sample_extender* m_extend;
    
  typename LandscapeExplorerTraits::Sample_selector* m_select;

  typename LandscapeExplorerTraits::Acceptance_test* m_accept;

  typename LandscapeExplorerTraits::Stop_criterion* m_stop;

  typename LandscapeExplorerTraits::Landscape_explorer* m_landscape_explorer;


  typename LandscapeExplorerTraits::Landscape_rep* m_landscape;

  // typename LandscapeExplorerTraits::NNG_query* m_query;
  
  double                                 m_landscape_explore_time;



public:

  T_Landscape_explorer_manager() : Default_application("Landscape_explorer"),
				   m_output_prefix(""),
				   m_sample_gen(NULL),
				   m_select(NULL),
				   m_extend(NULL),
				   m_accept(NULL),
				   m_landscape(NULL),
				   m_stop(NULL),
				   m_landscape_explore_time(0),
				   m_quench("mins"),
				   m_landscape_sampler_file_name(""),
				   m_multi_init_point_file_name("")

  {
    m_accept = new typename LandscapeExplorerTraits::Acceptance_test();
    m_stop = new typename LandscapeExplorerTraits::Stop_criterion();
  }
  ~T_Landscape_explorer_manager()
  {
  }


  void parse_command_line(int argc, char *argv[]);

  void run_application();

  template<class Distance>
  void make_compare_distances();

  void dump_xml_summary();
 
  template <class Distance>
  void dump_histograms();
  void load_init_points();
  void load_check_points();

};



template <class LandscapeExplorerTraits>
void T_Landscape_explorer_manager<LandscapeExplorerTraits>::parse_command_line(int argc, char *argv[])
{
  boost::program_options::options_description& description = Default_application::get_options_description();

  description.add_options()
    ("landscape-filename,L", boost::program_options::value<std::string>(&this->m_landscape_sampler_file_name), "Load a landscape rep from file to perform analysis")
    ("quench,q", boost::program_options::value<std::string>(&this->m_quench), "Quench all points issued from a sampling")
    ("multi-init,i", boost::program_options::value<std::string>(&this->m_multi_init_point_file_name), "Start from a set of initial points instead of one: provide the file")
    ("mode,m", boost::program_options::value<std::string>(&this->m_mode), "Operating mode: explore or connect")
    ("multi-check-point,c", boost::program_options::value<std::string>(&this->m_check_point_file_name), "Stop the algo when the check points basins have been visited")
    ("delta-energy-threshold,d", boost::program_options::value<double>(&ELSampleConcept::get_delta_energy_threshold(typename LandscapeExplorerTraits::EL_sample()))->default_value(0.01), "Threshold under which two energies are compared equal");

  boost::program_options::variables_map vm; 
  if(m_accept->get_options() != NULL)
    description.add(*m_accept->get_options());
  if(m_stop->get_options() != NULL)
    description.add(*m_stop->get_options());
    
  m_params_loader = new typename LandscapeExplorerTraits::Parameters_loader();
  description.add(m_params_loader->get_options_description());

  boost::program_options::store(boost::program_options::parse_command_line(argc, argv, description), vm);
  boost::program_options::notify(vm);

  if(Default_application::is_help())
      {
	std::cerr << description << std::endl;
	exit(EXIT_FAILURE);
      }

  // if( !vm.count("landscape-filename"))
  //     {
  // 	std::cerr << "You have to provide a configuration file (-f)" << std::endl;
  // 	exit(EXIT_FAILURE);
  //     }
  
}



template <class LandscapeExplorerTraits>
void T_Landscape_explorer_manager<LandscapeExplorerTraits>::run_application()
{
  m_sample_gen = new typename LandscapeExplorerTraits::Sample_generator();
  m_select = new typename LandscapeExplorerTraits::Sample_selector();
  m_select->set_sample_gen(*m_sample_gen);
  m_extend = new typename LandscapeExplorerTraits::Sample_extender();
  
  m_landscape = new typename LandscapeExplorerTraits::Landscape_rep();

  m_params_loader->build(*m_select, *m_extend, *m_accept, *m_stop);
  if (m_multi_init_point_file_name != "") load_init_points();

//#ifdef WITH_QUENCH
  
//  if(this->m_check_point_file_name != || m_mode == "connect") load_check_points();

//#endif 

  
  std::cout << "parameters built"<< std::endl;
  m_landscape_explorer = new typename LandscapeExplorerTraits::Landscape_explorer(*m_select, *m_extend, *m_accept,*m_stop, *m_landscape);
  std::cout << "explorer created"<< std::endl;
  //do it all
  // m_landscape_explorer->explore_landscape();
  boost::progress_display show_progress(m_params_loader->get_nb_samples());
  CGAL::Timer	t;
  t.start () ;

  while(!m_landscape_explorer->is_stopping())
    {
      unsigned nb_samples = m_landscape->number_of_samples();
      if(m_landscape_explorer->explore_landscape_unit())
	for(unsigned i = nb_samples; i < m_landscape->number_of_samples(); i++)
	  ++show_progress;
    }
  
  t.stop();
  m_landscape_explore_time = t.time()/m_params_loader->get_nb_samples();
  std::cout << "exploration done"<< std::endl;
  // if (m_quench == "all") m_landscape->quench_samples();

}



template <class LandscapeExplorerTraits>
void T_Landscape_explorer_manager<LandscapeExplorerTraits>::dump_xml_summary()
{

  std::string filename_bin = m_params_loader->get_output_prefix() + "__samples.bin";
  std::ofstream out_bin(filename_bin.c_str());
  
  std::string filename_min_bin = m_params_loader->get_output_prefix() + "__minima.bin";
  std::ofstream out_min_bin(filename_min_bin.c_str());

  std::string filename_land = m_params_loader->get_output_prefix() + "__landscape_sampler.xml";
  std::ofstream out_land(filename_land.c_str());


  boost::archive::binary_oarchive* ar_mins = new boost::archive::binary_oarchive(out_min_bin);
  m_landscape->dump_mins_to_binary(*ar_mins);

  typename LandscapeExplorerTraits::Output_archive* ar_landscape = new  typename LandscapeExplorerTraits::Output_archive(out_land, out_bin);
  m_landscape->dump_xml(*ar_landscape);
  *ar_landscape << boost::serialization::make_nvp("extend",*m_extend);
  *ar_landscape << boost::serialization::make_nvp("stop", *m_stop);
  *ar_landscape << boost::serialization::make_nvp("accept", *m_accept);
  *ar_landscape << boost::serialization::make_nvp("select", *m_select);
  *ar_landscape << boost::serialization::make_nvp("time", m_landscape_explore_time);



  delete ar_landscape;
  delete ar_mins;
  out_land.close();
  out_min_bin.close();
  out_bin.close();

}

//to do 
template <class LandscapeExplorerTraits>
template <class Distance>
void T_Landscape_explorer_manager<LandscapeExplorerTraits>::make_compare_distances()
{
  // Distance dist;
  
  // for(typename LandscapeExplorerTraits::Landscape_rep::Edge_iterator 
  // 	it = boost::edges(m_landscape->get_tree()).first; it != boost::edges(m_landscape->get_tree()).second; it++) 
  //   m_landscape->get_tree()[*it].compare_distance = dist(m_landscape->get_tree()[boost::source(*it, m_landscape->get_tree())].sample, 
  // 						    m_landscape->get_tree()[boost::target(*it, m_landscape->get_tree())].sample);
  

}
template <class LandscapeExplorerTraits>
void T_Landscape_explorer_manager<LandscapeExplorerTraits>::load_init_points()
{

  File_loader file_loader;
  file_loader.get_file_names().push_back(m_multi_init_point_file_name.c_str());
  file_loader.load();

  std::vector<typename LandscapeExplorerTraits::EL_sample> samples;
  
  for(unsigned i = 0; i < file_loader.get_data().size(); i++)
    {
      typename LandscapeExplorerTraits::EL_sample p;
      ELSampleConcept::default_sample(p);
      ELSampleConcept::make_sample(file_loader.get_data()[i], p);
      samples.push_back(p);
    }


  m_select->set_init_points(samples.begin(), samples.end());
}

template <class LandscapeExplorerTraits>
void T_Landscape_explorer_manager<LandscapeExplorerTraits>::load_check_points()
{

  File_loader file_loader;
  file_loader.get_file_names().push_back(m_check_point_file_name.c_str());
  file_loader.load();

  std::vector<typename LandscapeExplorerTraits::EL_sample> samples;
  
  for(unsigned i = 0; i < file_loader.get_data().size(); i++)
    {
      typename LandscapeExplorerTraits::EL_sample p;
      ELSampleConcept::default_sample(p);
      ELSampleConcept::make_sample(file_loader.get_data()[i], p);
      samples.push_back(p);
    }


  m_landscape->set_check_points(samples.begin(), samples.end());
  m_stop->set_nb_check_points(m_landscape->get_number_of_check_points());
}
