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

template <class LandscapeExplorerTraits>
class T_Landscape_explorer_manager : public Default_application
{

private:

 
  std::string m_quench;

  std::string m_output_prefix;

  std::string m_landscape_sampler_file_name;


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
				   m_output_prefix("test"),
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
  
};



template <class LandscapeExplorerTraits>
void T_Landscape_explorer_manager<LandscapeExplorerTraits>::parse_command_line(int argc, char *argv[])
{
  boost::program_options::options_description& description = Default_application::get_options_description();

  description.add_options()
    ("landscape-filename,L", boost::program_options::value<std::string>(&this->m_landscape_sampler_file_name), "Load a landscape rep from file to perform analysis")
    ("quench,q", boost::program_options::value<std::string>(&this->m_quench), "Quench all points issued from a sampling")

;

  boost::program_options::variables_map vm; 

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
  m_accept = new typename LandscapeExplorerTraits::Acceptance_test();
  m_landscape = new typename LandscapeExplorerTraits::Landscape_rep();
  m_stop = new typename LandscapeExplorerTraits::Stop_criterion();

  m_params_loader->build(*m_select, *m_extend, *m_accept, *m_stop);
   
  std::cout << "parameters built"<< std::endl;
  m_landscape_explorer = new typename LandscapeExplorerTraits::Landscape_explorer(*m_select, *m_extend, *m_accept,*m_stop, *m_landscape);
  std::cout << "explorer created"<< std::endl;
  //do it all
  m_landscape_explorer->explore_landscape();
  std::cout << "exploration done"<< std::endl;
  // if (m_quench == "all") m_landscape->quench_samples();

}



template <class LandscapeExplorerTraits>
void T_Landscape_explorer_manager<LandscapeExplorerTraits>::dump_xml_summary()
{

  std::string filename_txt = m_output_prefix + "_samples.txt";
  std::ofstream out_txt(filename_txt.c_str());
  std::string filename_tree = m_output_prefix + "_tree_sampler.xml";
  std::ofstream out_tree(filename_tree.c_str());

  typename LandscapeExplorerTraits::Output_archive ar_landscape(out_tree, out_txt);
  m_landscape->dump_xml(ar_landscape);
  //m_accept->dump_xml(ar_landscape);

  
  std::string filename_bin = m_output_prefix + "_samples.bin";
  // std::ofstream out_bin(filename_bin.c_str(), std::ios::binary);
  // boost::archive::binary_oarchive* bin = new boost::archive::binary_oarchive(out_bin);
  // std::list<typename LandscapeExplorerTraits::Sample_rep > samples;
  // for(typename boost::graph_traits<typename LandscapeExplorerTraits::Landscape_rep::    >::vertex_iterator
  // 	it = boost::vertices(m_landscape->; it != boost::vertices(m_landscape->get_tree()).second; it++) 
  //   samples.push_back(m_landscape->get_tree()[*it].sample);
  // *bin << boost::serialization::make_nvp("samples",  samples);
  // delete bin;
  // out_bin.close();

  // std::string filename_tree = m_output_prefix + "_tree_sampler.xml";
  // std::ofstream out_tree(filename_tree.c_str());
  // boost::archive::xml_oarchive* xml = new boost::archive::xml_oarchive(out_tree);
  // boost::filesystem::path filename_bin_path(filename_bin);
  // std::string filename_bin_alone = filename_bin_path.filename().string();
  // std::cout<<"Binary file name when saving: "<<filename_bin_alone<<std::endl<<std::endl;
  // *xml << boost::serialization::make_nvp("samples_file_name", filename_bin_alone);
  // *xml << boost::serialization::make_nvp("tree_sampler",  m_landscape);
  // *xml << boost::serialization::make_nvp("time", this->m_landscape_time);


  // out_tree.close();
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
