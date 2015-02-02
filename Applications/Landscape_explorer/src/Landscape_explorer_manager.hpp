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
				   m_landscape_sampler_file_name("")

  {
    m_accept = new typename LandscapeExplorerTraits::Acceptance_test();
    m_stop = new typename LandscapeExplorerTraits::Stop_criterion();
    m_sample_gen = new typename LandscapeExplorerTraits::Sample_generator();
    m_select = new typename LandscapeExplorerTraits::Sample_selector();
    m_select->set_sample_gen(*m_sample_gen);
  }
  ~T_Landscape_explorer_manager()
  {
  }


  void parse_command_line(int argc, char *argv[]);

  void run_application();

  template<class Distance>
  void make_compare_distances();

  void dump_xml_summary();
  void dump_xml_summary(std::string& str);

  template <class Distance>
  void dump_histograms();
  void load_init_points();

};



template <class LandscapeExplorerTraits>
void T_Landscape_explorer_manager<LandscapeExplorerTraits>::parse_command_line(int argc, char *argv[])
{
  boost::program_options::options_description& description = Default_application::get_options_description();

  description.add_options()
    ("landscape-filename,L", boost::program_options::value<std::string>(&this->m_landscape_sampler_file_name), "Load a landscape rep from file to perform analysis")
    ("quench,q", boost::program_options::value<std::string>(&this->m_quench), "Quench all points issued from a sampling")
    ("mode,m", boost::program_options::value<std::string>(&this->m_mode), "Operating mode: explore or connect")
    ("delta-energy-threshold,d", boost::program_options::value<double>(&ELSampleConcept::get_delta_energy_threshold(typename LandscapeExplorerTraits::EL_sample()))->default_value(0.01), "Threshold under which two energies are compared equal");

  
  boost::program_options::options_description stop_options("Stop Criterion");
  this->m_stop->set_options(stop_options);
  description.add(stop_options);
  
  boost::program_options::options_description select_options("Sample Selector");
  this->m_select->set_options(select_options);
  description.add(select_options);

  boost::program_options::options_description gen_options("Sample Generator");
  this->m_sample_gen->set_options(gen_options);
  description.add(gen_options);
  

  boost::program_options::variables_map vm; 
  if(m_accept->get_options() != NULL)
    description.add(*m_accept->get_options());
    
  m_params_loader = new typename LandscapeExplorerTraits::Parameters_loader();
  description.add(m_params_loader->get_options_description());

  boost::program_options::store(boost::program_options::parse_command_line(argc, argv, description), vm);
  boost::program_options::notify(vm);

  if(Default_application::is_help())
      {
	std::cerr << description << std::endl;
	exit(EXIT_FAILURE);
      }

  if(Default_application::is_log())
    {
      Default_application::open_log();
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
  m_extend = new typename LandscapeExplorerTraits::Sample_extender();
  m_landscape = new typename LandscapeExplorerTraits::Landscape_rep();

  m_accept->set_log(Default_application::verbose(), Default_application::log());
  m_stop->set_log(Default_application::verbose(), Default_application::log());
  m_params_loader->set_log(Default_application::verbose(), Default_application::log());
  m_select->set_log(Default_application::verbose(), Default_application::log());
  m_extend->set_log(Default_application::verbose(), Default_application::log());
  m_sample_gen->set_log(Default_application::verbose(), Default_application::log());
  m_landscape->set_log(Default_application::verbose(), Default_application::log());

  m_params_loader->build(*m_select, *m_extend, *m_accept, *m_stop);
  
  Default_application::log() << "parameters built"<< std::endl;
  m_landscape_explorer = new typename LandscapeExplorerTraits::Landscape_explorer(*m_select, *m_extend, *m_accept,*m_stop, *m_landscape);
  Default_application::log() << "explorer created"<< std::endl;
  m_landscape_explorer->set_log(Default_application::verbose(), Default_application::log());

  //do it all
  // m_landscape_explorer->explore_landscape();
  boost::progress_display show_progress(m_params_loader->get_nb_samples(), Default_application::log());
  CGAL::Timer	t;
  t.start () ;
  while(!m_landscape_explorer->is_stopping())
    {
      unsigned nb_samples = m_landscape->number_of_samples();
      if(m_landscape_explorer->explore_landscape_unit())
	{
	  for(unsigned i = nb_samples; i < m_landscape->number_of_samples(); i++)
	    ++show_progress;
	}
    }
  
  t.stop();
  m_landscape_explore_time = t.time()/m_params_loader->get_nb_samples();
  Default_application::log() << "exploration done"<< std::endl;
  // if (m_quench == "all") m_landscape->quench_samples();

}

template <class LandscapeExplorerTraits>
void T_Landscape_explorer_manager<LandscapeExplorerTraits>::dump_xml_summary(void)
{
  m_output_prefix =  m_params_loader->get_output_prefix();
  std::string filename_bin = m_output_prefix + "__samples.bin";
  std::ofstream out_bin(filename_bin.c_str());
  
  std::string filename_min_bin = m_output_prefix + "__minima.bin";
  std::ofstream out_min_bin(filename_min_bin.c_str());

  std::string filename_land = m_output_prefix + "__landscape_sampler.xml";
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


template <class LandscapeExplorerTraits>
void T_Landscape_explorer_manager<LandscapeExplorerTraits>::dump_xml_summary(std::string& str)
{
  m_output_prefix =   m_params_loader->get_output_prefix() + str;
  std::string filename_bin = m_output_prefix + "__samples.bin";
  std::ofstream out_bin(filename_bin.c_str());
  
  std::string filename_min_bin = m_output_prefix + "__minima.bin";
  std::ofstream out_min_bin(filename_min_bin.c_str());

  std::string filename_land = m_output_prefix + "__landscape_sampler.xml";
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
