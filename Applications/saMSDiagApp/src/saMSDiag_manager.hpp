#ifndef _SAMSDIAG_MANAGER_HPP_
#define _SAMSDIAG_MANAGER_HPP_

#define  WINTER_SCHOOL

#include <boost/program_options.hpp>
#include <iostream>
#include <fstream>
#include <limits>
#include <boost/archive/xml_iarchive.hpp>
#include <boost/archive/xml_oarchive.hpp>

template <class SaMSDiagTraits>
class T_saMSDiag_manager{
public:

  // Attributes

public:
  std::string m_loaded_nng;

  std::string m_ifile_one_name;// input file name
  std::string m_real_cp_file_name;
  typename SaMSDiagTraits::Options_manager m_options_manager;

  unsigned m_dimension;

  unsigned m_maximal_index;
  
  bool m_remove_spurious;

  typename SaMSDiagTraits::Energy_landscape_graph     m_el_graph;
  typename SaMSDiagTraits::Morse_vector_field         m_morse_vector_field;
  typename SaMSDiagTraits::Morse_complex              m_morse_complex;
  typename SaMSDiagTraits::Morse_decomposition_algo*  m_morse_decomposition;

  std::vector<typename SaMSDiagTraits::Morse_sample*> m_real_critical_points;


  

public:

  T_saMSDiag_manager():m_maximal_index(1), m_morse_decomposition(NULL),
		       m_options_manager("samsdiag"), m_loaded_nng(""),m_remove_spurious(false) {}
  ~T_saMSDiag_manager()
  {
    for(unsigned i = 0; i < this->m_real_critical_points.size(); i++)
      delete this->m_real_critical_points[i];
    this->m_real_critical_points.clear();
    if(this->m_morse_decomposition != NULL)
      delete this->m_morse_decomposition;
  }

  //read command line
  void parse_command_line(int argc, char*argv[]);

  //run the application
  void run_application();

  void load_samples_from_file();

  void load_real_critical_points();

  void build_morse_complex();
  
  void build_nng();

  const typename SaMSDiagTraits::Morse_complex::Hasse_diagram_cp& get_output_dag()const{
    return m_morse_complex.get_hd_cp();
  }
  


};

//Implementation

template <class SaMSDiagTraits>
void T_saMSDiag_manager<SaMSDiagTraits>::parse_command_line(int argc, char*argv[])
{

  try
    {

       boost::program_options::options_description 
	 default_desc = this->m_options_manager.get_options_description();

      typename boost::program_options::options_description desc("General options");
      desc.add_options()
	("real-critical-points,c", boost::program_options::value<std::string>(&this->m_real_cp_file_name), "File containing real critical points")
	("maximal_index,i", boost::program_options::value<unsigned>(&this->m_maximal_index), "Maximal index of critical points sought ")
	("load-nng,L", boost::program_options::value<std::string>(&m_loaded_nng), "Load the NNG from file")
	("remove-spurious,R", "Remove spurious critical points");
      


      default_desc.add(desc);
  
      m_options_manager.parse_command_line(argc, argv, default_desc);
      m_options_manager.set_options();
      std::string message;
      if (!m_options_manager.is_valid(message))
	{
	  std::cerr << message << std::endl;
	  exit(EXIT_FAILURE);
	} 
      if(m_options_manager.get_variables_map().count("load-nng"))
	m_options_manager.set_use_nng_query(false);

      if(m_options_manager.get_variables_map().count("remove-spurious"))
	m_remove_spurious = true;

      if(!(m_options_manager.use_nng_query()  xor m_options_manager.get_variables_map().count("load-nng")))
	{
	  std::cerr << "Error: You have to load NN graph OR to construct it.\n";
	  std::exit(1);
	}
#ifdef WINTER_SCHOOL
      if(m_options_manager.get_variables_map().count("maximal_index"))
	if(this->m_maximal_index > 1)
	  {
	    std::cerr << "Error: Searching only saddles of index no larger than 1 !!\n";
	    std::exit(1);
	  }
#endif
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

template <class SaMSDiagTraits>
void T_saMSDiag_manager<SaMSDiagTraits>::load_samples_from_file()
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

template <class SaMSDiagTraits>
void T_saMSDiag_manager<SaMSDiagTraits>::load_real_critical_points()
{

  if(this->m_real_cp_file_name.size() <= 1)
    return;
  std::ifstream in(this->m_real_cp_file_name.c_str());

  if(!in.is_open())
    return;

  // std::cout<<"Filename: "<<this->m_real_cp_file_name.c_str()<<std::endl;
  // typename SaMSDiagTraits::File_loader_for_samples_with_energy file_loader;
  // std::vector<typename SaMSDiagTraits::Morse_sample> samples;
  // file_loader(in, std::back_inserter(samples));
  in.close();

  // for(unsigned i = 0; i < samples.size(); i++)
  //   this->m_real_critical_points.push_back(new typename SaMSDiagTraits::Morse_sample(samples[i]));
  this->m_options_manager.log() <<"Samples loaded: "<<this->m_real_critical_points.size();
 
}
template <class SaMSDiagTraits>
void T_saMSDiag_manager<SaMSDiagTraits>::build_nng(){

  typename SaMSDiagTraits::NNG_builder nng_machine;

  m_el_graph.template build_nn_graph<typename SaMSDiagTraits::Distance_type>(nng_machine, this->m_options_manager.nng_query());
  //perturb the landscape such that we only have distinct energy values
  //dump distances
  std::string output_distances_name = this->m_options_manager.get_output_prefix() + ".ndists";
  std::ofstream out_distances(output_distances_name.c_str());
  
  nng_machine.dump_histogram_of_distances(out_distances, m_el_graph.get_nn_graph());
  out_distances.close();

}
template <class SaMSDiagTraits>
  void T_saMSDiag_manager<SaMSDiagTraits>::build_morse_complex()
{ 
  this->m_morse_decomposition = new typename SaMSDiagTraits::Morse_decomposition_algo
    (m_el_graph, m_morse_complex, m_morse_vector_field, m_maximal_index, m_remove_spurious);
  std::string output_slice01 = this->m_options_manager.get_output_prefix() + "_slice01.dot";  
  std::ofstream out_slice01(output_slice01.c_str());

  m_morse_complex.print_slice01_in_dot_format(out_slice01);

  std::string output_cpts = this->m_options_manager.get_output_prefix() + ".cpts";
  std::ofstream out_cpts(output_cpts.c_str());

  std::string output_basins = this->m_options_manager.get_output_prefix() + ".basins";
  std::ofstream out_basins(output_basins.c_str());


  std::string output_name = this->m_options_manager.get_output_prefix() + "_HDCP.eps";
  std::ofstream out_eps(output_name.c_str());
  m_morse_complex.dump_cpts(out_cpts);
  m_morse_vector_field.dump_basins(out_basins,0);

  typename SaMSDiagTraits::Get_energy get_energy(m_morse_complex.get_hd_cp());

  typename SaMSDiagTraits::Morse_complex::Hasse_diagram_cp slice01;
  m_morse_complex.get_slice01(slice01);
  typename SaMSDiagTraits::Forest_embedder embedder(slice01, 
						    slice01.maximal_elements_begin(),
						    slice01.maximal_elements_end(), 
						    get_energy);
  typename SaMSDiagTraits::Eps_displayer displayer(embedder, out_eps);
    
  displayer.set_straight_edges(false);
  for(typename SaMSDiagTraits::Morse_complex::Hasse_diagram_cp::Vertices_iterator
	it = slice01.vertices_begin();
      it != slice01.vertices_end(); it++)
    {
      displayer(*it);
      for(typename SaMSDiagTraits::Morse_complex::Hasse_diagram_cp::Children_iterator
	    jt = slice01.children_begin(*it);
  	  jt != slice01.children_end(*it); jt++)
  	displayer(*it, *jt);
    }
  
  //plot persistence diagram
  std::string prefix = this->m_options_manager.get_output_prefix();
  m_morse_complex.dump_persistence_diagram(prefix);
  
}

template <class SaMSDiagTraits>
void T_saMSDiag_manager<SaMSDiagTraits>::run_application()
{
  
  load_samples_from_file();

  if(!this->m_options_manager.get_variables_map().count("load-nng"))
    build_nng();
  m_el_graph.perturb_landscape();

  build_morse_complex();
  
 
}
  

#endif
