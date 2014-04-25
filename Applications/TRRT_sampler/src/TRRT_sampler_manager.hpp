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

  std::string m_config_file_name;
  std::string m_trrt_sampler_file_name;
  std::string m_pivots_file_name;
  unsigned    m_nb_samples;
  double m_lambda_Tmf;
  double m_T;

  std::string m_quench;
  unsigned m_nb_fails_mode_min;
  unsigned m_nb_fails_mode_trans;
  double m_delta;
  double m_Boltz_K;
  double m_R_gas;

  std::string m_nnq_mode;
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
    if(m_sample_gen != NULL)
      delete m_sample_gen;
    if(m_el_graph != NULL)
      delete m_el_graph;
    if(m_tomato != NULL)
      delete m_tomato;
    if(m_persistence_intervals != NULL)
      delete m_persistence_intervals;
  }

  void load_nb_samples(const std::string& str);

  void load_lambda_tmf(const std::string& str);

  void load_delta(const std::string& str);

  void load_temperature(const std::string& str);
  
  void load_nb_fails_mode_min(const std::string& str);
    
  void load_nb_fails_mode_trans(const std::string& str);
  
  void load_boltzmann_constant(const std::string& str);

  void load_r_gas(const std::string& str);

  void load_config_file(void);

  void load_trrt_sampler_from_file(void);


  void load_prefix(const std::string& str);

  void inferr_prefix();
  
  void load_init_point(std::vector<double>& coords);

  void load_min_max_pair(double x, double y);

  void parse_command_line(int argc, char *argv[]);

  void run_application();

  template <class NNGQuery>
  void run_tomato();


  template<class Distance>
  void make_compare_distances();

  void dump_tree_xml();

  void dump_tree_eps();

  template<class Distance>
  void dump_tree_histograms();

  bool with_run_tomato(){
    return m_nb_nn_tomato > 0;
  }

  void quench_samples();

};

template <class TRRTSamplerTraits>
void T_TRRT_sampler_manager<TRRTSamplerTraits>::load_nb_samples(const std::string& str)
{
  std::istringstream iss(str);
  iss >> m_nb_samples;
}

template <class TRRTSamplerTraits>
void T_TRRT_sampler_manager<TRRTSamplerTraits>::load_lambda_tmf(const std::string& str)
{
  std::istringstream iss(str);
  iss >> m_lambda_Tmf;
}

template <class TRRTSamplerTraits>
void T_TRRT_sampler_manager<TRRTSamplerTraits>::load_delta(const std::string& str)
{
  std::istringstream iss(str);
  iss >> m_delta;
}

template <class TRRTSamplerTraits>
void T_TRRT_sampler_manager<TRRTSamplerTraits>::load_temperature(const std::string& str)
{
  std::istringstream iss(str);
  iss >> m_T;
}

template <class TRRTSamplerTraits>
void T_TRRT_sampler_manager<TRRTSamplerTraits>::load_nb_fails_mode_min(const std::string& str)
{
  std::istringstream iss(str);
  iss >> m_nb_fails_mode_min;
}

template <class TRRTSamplerTraits>
void T_TRRT_sampler_manager<TRRTSamplerTraits>::load_nb_fails_mode_trans(const std::string& str)
{
  std::istringstream iss(str);
  iss >> m_nb_fails_mode_trans;
}

template <class TRRTSamplerTraits>
void T_TRRT_sampler_manager<TRRTSamplerTraits>::load_boltzmann_constant(const std::string& str)
{
  std::istringstream iss(str);
  iss >> m_Boltz_K;
}

template <class TRRTSamplerTraits>
void T_TRRT_sampler_manager<TRRTSamplerTraits>::load_r_gas(const std::string& str)
{

  std::istringstream iss(str);
  iss >> m_R_gas;
}
template <class TRRTSamplerTraits>
void T_TRRT_sampler_manager<TRRTSamplerTraits>::load_prefix(const std::string& str)
{

  std::istringstream iss(str);
  iss >> m_output_prefix;
}

template <class TRRTSamplerTraits>
void T_TRRT_sampler_manager<TRRTSamplerTraits>::inferr_prefix()
{

unsigned pos = m_trrt_sampler_file_name.find("_tree_sampler.xml");

 m_output_prefix = m_trrt_sampler_file_name;
 
 m_output_prefix =m_output_prefix.replace(m_output_prefix.begin()+pos, m_output_prefix.end() ,"");

 std::cout<<"prefix: "<<m_output_prefix<<std::endl;
}

template <class TRRTSamplerTraits>
void T_TRRT_sampler_manager<TRRTSamplerTraits>::load_min_max_pair(double x, double y)
{
  m_bbox.push_back(std::make_pair(x,y));
}

template <class TRRTSamplerTraits>
void T_TRRT_sampler_manager<TRRTSamplerTraits>::load_init_point(std::vector<double>& coords)
{
  m_init_point = new typename TRRTSamplerTraits::Sample_rep(coords.size(), coords.begin(), coords.end());
}
template <class TRRTSamplerTraits>
void T_TRRT_sampler_manager<TRRTSamplerTraits>::load_trrt_sampler_from_file()
{
  std::ifstream in(m_trrt_sampler_file_name.c_str());
  if(!in.is_open())
    {
      std::cerr << "Cannot open trrt file !" << std::endl;
      exit(EXIT_FAILURE);

    }
  
  std::string filename_bin;
  boost::filesystem::path trrt_sampler_file_path(m_trrt_sampler_file_name);
  boost::archive::xml_iarchive* xml = new boost::archive::xml_iarchive(in);
  m_query = new typename TRRTSamplerTraits::NNG_query();
  this->m_trrt = new typename TRRTSamplerTraits::TRRT_sampler(*m_query);
  *xml >> boost::serialization::make_nvp("samples_file_name", filename_bin);
  filename_bin =  trrt_sampler_file_path.parent_path().string() + "/" + filename_bin;
  //  filename_bin =  trrt_sampler_file_path.stem().string() + "/" + filename_bin;

  std::cout<<"Binary file name: "<<filename_bin<<std::endl<<std::endl;

  std::ifstream in_bin(filename_bin.c_str(), std::ios::binary);
  boost::archive::binary_iarchive* bin = new boost::archive::binary_iarchive(in_bin);
  std::list<typename TRRTSamplerTraits::Sample_rep*> samples;
  *bin >> boost::serialization::make_nvp("samples",  samples);
  delete bin;
  in_bin.close();




  *xml >> boost::serialization::make_nvp("tree_sampler", *m_trrt);
  delete xml;
  in.close();

}

template <class TRRTSamplerTraits>
void T_TRRT_sampler_manager<TRRTSamplerTraits>::load_config_file()
{
  std::ifstream in(this->m_config_file_name.c_str());

  //each line of a config file should contain two fields: the argument
  //name and its value, separated by a space character
  while(!in.eof())
    {
      std::string str1, str2;
      in >> str1;
      if(in.eof())
	continue;
      if(str1.compare("nb_samples") == 0){
	in >> str2;
	load_nb_samples(str2);
	std::cout<<"nb_samples "<<str2<<std::endl;
      }
      if(str1.compare("TempInit") == 0){
	in >> str2;
	load_temperature(str2);
	std::cout<<"TempInit "<<str2<<std::endl;
      }
      if(str1.compare("FailsMin") == 0){
	in >> str2;
	load_nb_fails_mode_min(str2);
	std::cout<<"FailsMin "<<str2<<std::endl;
      }
      if(str1.compare("FailsTrans") == 0){
	in >> str2;
	load_nb_fails_mode_trans(str2);
	std::cout<<"FailsTrans "<<str2<<std::endl;
      }
      if(str1.compare("LambdaTmf") == 0){
	in >> str2;
	load_lambda_tmf(str2);
	std::cout<<"LambdaTmf "<<str2<<std::endl;

      }
      if(str1.compare("Delta") == 0){
	in >> str2; 	
	load_delta(str2);
      }
      if(str1.compare("RGas") == 0){
	in >> str2;
	load_r_gas(str2);
	std::cout<<"R_gas "<<str2<<std::endl;
      }
      if(str1.compare("BoltzK") == 0){
	in >> str2;
	load_boltzmann_constant(str2);
      }
      if(str1.compare("prefix") == 0){
	in >> str2;
	load_prefix(str2);
	std::cout<<"prefix "<<str2<<std::endl;
      }
      if(str1.compare("BoundingBox") == 0){
	unsigned dimension;
	in >> dimension;

	for (unsigned i = 0; i < dimension; i++){
	  double min, max;
	  in >> min >> max;
	  load_min_max_pair(min,max);
	
	}
	std::cout<<"BoundingBox "<<std::endl;
      }
      if(str1.compare("InitPoint") == 0){
	unsigned dimension;
	in >> dimension;
	double coord;
	std::vector<double> coords;
	for (unsigned i = 0; i < dimension; i++){
	  in >> coord;
	  coords.push_back(coord);
	}
	load_init_point(coords);
	std::cout<<"InitPoint dimension is" << coords.size() <<std::endl;
	
      }
      
    }

  in.close();
}

template <class TRRTSamplerTraits>
void T_TRRT_sampler_manager<TRRTSamplerTraits>::parse_command_line(int argc, char *argv[])
{
  boost::program_options::options_description& description = Default_application::get_options_description();

  description.add_options()
    ("filename,f", boost::program_options::value<std::string>(&this->m_config_file_name), "Configuration file name")
    ("pivots,p", boost::program_options::value<std::string>(&this->m_pivots_file_name), "File name containing a list of pivots for LAESA")
    ("tree-filename,L", boost::program_options::value<std::string>(&this->m_trrt_sampler_file_name), "Load a trr tree from file to perform analysis")
    ("nnq-mode,n", boost::program_options::value<std::string>(&this->m_nnq_mode), "NNQuery mode: nnq_l, nnq_e")
    ("extend-mode,e", boost::program_options::value<std::string>(&this->m_extend_mode), "Extend mode: interpolation vs moveset")
    ("nb-nn-tomato,t", boost::program_options::value<unsigned>(&this->m_nb_nn_tomato), "Run with tomato ; specify nb of neighbours for tomato")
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
template <class NNGQuery>
void T_TRRT_sampler_manager<TRRTSamplerTraits>::run_tomato(){
  m_el_graph = new typename TRRTSamplerTraits::Energy_landscape_graph();
  //fill in the el graph

  typename TRRTSamplerTraits::TRRT_sampler::Vertex_iterator vit = boost::vertices(m_trrt->get_tree()).first, 
    vie = boost::vertices(m_trrt->get_tree()).second;
  for(; vit != vie; vit++){
    typename TRRTSamplerTraits::EL_sample el_sample(*m_trrt->get_tree()[*vit].sample, m_trrt->get_tree()[*vit].energy);
    m_el_graph->push_back(el_sample);
    
  }
  //build the graph

  typename TRRTSamplerTraits::NNG_builder nng_machine;
  typename NNGQuery::Distance dist(&m_el_graph->get_nn_graph());
  NNGQuery*  query = new NNGQuery(dist);//init with nb pivots
  query->set_number_of_neighbors(m_nb_nn_tomato);
  // query->set_looseness(0);
  m_el_graph->template build_nn_graph<typename NNGQuery::Distance>(nng_machine, *query);
  //first add the edges of the tree in the nng
  // m_el_graph->perturb_landscape();
  //assert(m_el_graph->test_equal_values());
  std::cout<<"Nb of vertces in nn graph"<< boost::num_vertices(this->m_el_graph->get_nn_graph());
  std::cout<<"Nb of edges in nn graph"<< boost::num_edges(this->m_el_graph->get_nn_graph());

  typename TRRTSamplerTraits::TRRT_sampler::Edge_iterator eit = boost::edges(m_trrt->get_tree()).first, 
    eie = boost::edges(m_trrt->get_tree()).second;
  
  for(; eit != eie; eit++){

    if (m_el_graph->is_edge(*eit)) continue;

    typename TRRTSamplerTraits::Energy_landscape_graph::NNG_edge e = boost::add_edge(boost::source(*eit,m_trrt->get_tree()),boost::target(*eit,m_trrt->get_tree()), m_el_graph->get_nn_graph()).first;
    boost::get(boost::edge_weight, m_el_graph->get_nn_graph())[e]= dist(
							    m_trrt->get_tree()[boost::target(*eit,m_trrt->get_tree())].sample,
							    m_trrt->get_tree()[boost::source(*eit,m_trrt->get_tree())].sample );
  }
  std::cout<< " NB edges in nn graph end" <<boost::num_edges(m_el_graph->get_nn_graph())<<std::endl;

  std::vector<int> component(boost::num_vertices(m_el_graph->get_nn_graph()));
  int num = boost::connected_components(m_el_graph->get_nn_graph(), &component[0]);
  std::cout << "----Number of connected components in the nn graph: " << num << std::endl;


  // std::cout<<"Checking for consistency of edges in nng with the edges in the tree"<<std::endl;
  // //check consistency of edges in nng with the edges in the tree
  // typename TRRTSamplerTraits::Energy_landscape_graph::NNG_vertex_iterator itb = m_el_graph.vertices_begin(), ite = m_el_graph.vertices_end();
  // for (; itb != ite; itb++) {
  //   typename TRRTSamplerTraits::Energy_landscape_graph::NNG_out_edge_iterator aib = out_edges(*itb , m_el_graph.get_nn_graph()).first,
  //     aie = out_edges(*itb , m_el_graph.get_nn_graph()).second;
  //   std::cout<<"Vertex: "<<*itb<<"with neighbouring distances: ";
  //   for (; aib != aie; aib++) 
  //     std::cout<<m_el_graph.get_distance_from_edge(*aib)<<", ";
  //   std::cout<<std::endl;
  //   }
  // run tomato
  this->m_persistence_intervals = new typename TRRTSamplerTraits::Tomato::Intervals();
  double pers_delta = 0;

  m_tomato = new typename TRRTSamplerTraits::Tomato(*m_el_graph, pers_delta, (*this->m_persistence_intervals));  

  m_tomato->set_infinite_pers_delta();

  m_tomato->rerun(m_tomato->get_pers_delta());

  m_tomato->get_ps_intervals(this->m_persistence_intervals);

  Persistence_diagram_DS  pd((*this->m_persistence_intervals));
  pd.compute_persistence_diagram("tomato_"+ m_output_prefix);

  // std::string output_name = m_output_prefix + "_DT.eps";
  // std::ofstream out_eps(output_name.c_str());
  
  // typename TRRTSamplerTraits::Get_energy get_energy(m_tomato->get_DT());

  // double min_energy = 0;
  // for(typename TRRTSamplerTraits::Tomato::DAG::Minimal_elements_iterator
  // 	it = m_tomato->get_DT().minimal_elements_begin();
  //     it != m_tomato->get_DT().minimal_elements_begin(); it++)
  //   if(it == m_tomato->get_DT().minimal_elements_begin())
  //     min_energy = m_tomato->get_DT()[*it].cp->get_energy();
  //   else
  //     if(min_energy > m_tomato->get_DT()[*it].cp->get_energy())
  // 	min_energy = m_tomato->get_DT()[*it].cp->get_energy();

  // double threshold = pers_delta + min_energy;
  // if(pers_delta < 0)
  //   threshold = m_tomato->get_pers_delta() + min_energy;
  // typename TRRTSamplerTraits::Forest_embedder_tomato embedder(m_tomato->get_DT(), 
  // 						  m_tomato->trunked_DT_roots_begin(threshold), 
  // 						  m_tomato->trunked_DT_roots_end(threshold), 
  // 						  get_energy);
  // typename TRRTSamplerTraits::Eps_displayer_tomato displayer(embedder, out_eps);
    

  // //show the persistence
  // for(typename TRRTSamplerTraits::Tomato::Trunked_DT_roots_iterator
  // 	it = m_tomato->trunked_DT_roots_begin(threshold);
  //     it != m_tomato->trunked_DT_roots_end(threshold); it++)
  //   {
  //     std::vector<typename TRRTSamplerTraits::Tomato::DAG::Vertex> mins;
  //     m_tomato->get_DT().get_minimal_elements_from(*it,
  // 						   std::back_inserter(mins));
  //     typename TRRTSamplerTraits::Tomato::DAG::Vertex min = mins[0];
  //     for(unsigned i = 0; i < mins.size(); i++)
  // 	{
  // 	  displayer(mins[i]);
  // 	  if(m_tomato->get_DT()[mins[i] ].cp->get_energy() < 
  // 	     m_tomato->get_DT()[min].cp->get_energy())
  // 	    min = mins[i];
  // 	}
  //     displayer(min, 1000);
  //   }

  // for(typename TRRTSamplerTraits::Tomato::DAG::Vertices_iterator it = m_tomato->get_DT().vertices_begin();
  //     it != m_tomato->get_DT().vertices_end(); it++)
  //   if(!m_tomato->get_DT().is_minimal_element(*it) && 
  //      m_tomato->get_DT()[*it].cp->get_energy() <= threshold)
  //     {
  // 	assert(std::distance(m_tomato->get_DT().children_begin(*it),  
  // 			     m_tomato->get_DT().children_end(*it)) == 2);
  // 	typename TRRTSamplerTraits::Tomato::DAG::Children_iterator 
  // 	  child_1 = m_tomato->get_DT().children_begin(*it);
  // 	typename TRRTSamplerTraits::Tomato::DAG::Children_iterator 
  // 	  child_2 = child_1;
  // 	child_2++;

  // 	//search the lowest minimum from child_1
  // 	std::vector<typename TRRTSamplerTraits::Tomato::DAG::Vertex> mins;
  // 	m_tomato->get_DT().get_minimal_elements_from(*child_1,
  // 						     std::back_inserter(mins));
  // 	typename TRRTSamplerTraits::Tomato::DAG::Vertex min_1 = mins[0];
  // 	for(unsigned i = 1; i < mins.size(); i++)
  // 	  if(m_tomato->get_DT()[mins[i] ].cp->get_energy() < 
  // 	     m_tomato->get_DT()[min_1].cp->get_energy())
  // 	    min_1 = mins[i];

  // 	//search the lowest minimum from child_2
  // 	mins.clear();
  // 	m_tomato->get_DT().get_minimal_elements_from(*child_2,
  // 						     std::back_inserter(mins));
  // 	typename TRRTSamplerTraits::Tomato::DAG::Vertex min_2 = mins[0];

  // 	for(unsigned i = 1; i < mins.size(); i++)
  // 	  if(m_tomato->get_DT()[mins[i] ].cp->get_energy() < 
  // 	     m_tomato->get_DT()[min_2].cp->get_energy())
  // 	    min_2 = mins[i];
	
  // 	displayer(min_1, *it, min_2);
  //     }

  // out_eps.close();
  if (m_quench == "all") return;
  std::vector<typename TRRTSamplerTraits::Tomato::DAG::Vertex> mins;
  std::map<double,typename TRRTSamplerTraits::Sample_rep*> quenched_mins;
  

  std::string filename_bin = m_output_prefix + "_quenched_mins.bin";
  std::ofstream out_bin(filename_bin.c_str(), std::ios::binary);
  boost::archive::binary_oarchive* bin = new boost::archive::binary_oarchive(out_bin);

  std::string filename_mins = m_output_prefix + "_quenched_mins.xml";
  std::ofstream out_mins(filename_mins.c_str());


  boost::archive::xml_oarchive* xml = new boost::archive::xml_oarchive(out_mins);
  typename TRRTSamplerTraits::Height_evaluator eval_f; 

  double rmsd = 0;
  double rmsd2 = 0;
  unsigned nb_mins = std::distance(m_tomato->get_DT().minimal_elements_begin(),
				   m_tomato->get_DT().minimal_elements_end());

  boost::progress_display show_progress(nb_mins);

  for(typename TRRTSamplerTraits::Tomato::DAG::Minimal_elements_iterator 
	it = m_tomato->get_DT().minimal_elements_begin();
      it != m_tomato->get_DT().minimal_elements_end(); it++){
    ++show_progress;

    // std::cout<<"Quenching sample of energy: "<<m_tomato->get_DT()[*it].cp->get_energy()<<std::endl;
    typename TRRTSamplerTraits::Sample_rep* s = m_sample_gen->get_quenched_sample(m_tomato->get_DT()[*it].cp);
    
    if (s != NULL){
      boost::format fp("%.3f"); fp % eval_f(s);
      // std::cout<<fp.str()<<std::endl;
      std::istringstream i(fp.str());
      double x; i>>x;
      //  std::cout<<"Quenched sample energy:" <<x<<std::endl;
      quenched_mins.insert(make_pair(x,s));

    }

    
    for(typename TRRTSamplerTraits::Tomato::DAG::Minimal_elements_iterator 
	  jt = m_tomato->get_DT().minimal_elements_begin();
	jt != m_tomato->get_DT().minimal_elements_end(); jt++)
      {
	double d = dist(m_tomato->get_DT()[*it].cp, m_tomato->get_DT()[*jt].cp);
	rmsd += d;
	rmsd2 += d*d;
      }
  }

  std::list<typename TRRTSamplerTraits::Sample_rep*> samples;
  for(typename std::map<double,typename TRRTSamplerTraits::Sample_rep*>::iterator 
	it = quenched_mins.begin(); it != quenched_mins.end(); it++)
    samples.push_back(it->second);
  *bin << samples;

  *xml << boost::serialization::make_nvp("quenched_mins", quenched_mins);

  delete bin;
  out_bin.close();
  delete xml;
  out_mins.close();
  //  typename std::set<double>::iterator ib = quenched_mins_energies.begin(), ie = quenched_mins_energies.end();
  // for (unsigned i =0; ib != ie; ib++, i++) std::cout<<"Energy for min" << i <<": "<< *ib<<std::endl;
  std::cout << "NB of quenched mins"<<quenched_mins.size()<<std::endl;
  std::cout << "Average distance: " << (2*rmsd / (nb_mins*(nb_mins - 1))) << std::endl;
  std::cout << "Mean RMSD: " << (2*rmsd2 / (nb_mins*(nb_mins - 1))) << std::endl;
	    

  //std::string output_saddles_name ="tomato_"+ m_output_prefix + ".cpts";
  //std::string output_tree_name = m_output_prefix + ".tree";
  //std::ofstream out_saddles(output_saddles_name.c_str());
  // std::ofstream out_tree(output_tree_name.c_str());

  //  m_tomato->dump_minima_and_saddles(out_saddles);
  //  m_tomato->dump_disconnectivity_tree(out_tree);
  delete query;

}
template <class TRRTSamplerTraits>
void T_TRRT_sampler_manager<TRRTSamplerTraits>::quench_samples(){

  std::vector<typename TRRTSamplerTraits::Tomato::DAG::Vertex> mins;
  std::map<double,typename TRRTSamplerTraits::Sample_rep*> quenched_mins;
  

  std::string filename_bin = m_output_prefix + "_quenched_samples.bin";
  std::ofstream out_bin(filename_bin.c_str(), std::ios::binary);
  boost::archive::binary_oarchive* bin = new boost::archive::binary_oarchive(out_bin);

  std::string filename_mins = m_output_prefix + "_quenched_samples.xml";
  std::ofstream out_mins(filename_mins.c_str());


  boost::archive::xml_oarchive* xml = new boost::archive::xml_oarchive(out_mins);
  typename TRRTSamplerTraits::Height_evaluator eval_f; 

  unsigned cont_failed = 0 ;
  typename TRRTSamplerTraits::TRRT_sampler::Vertex_iterator vit = boost::vertices(m_trrt->get_tree()).first, 
    vie = boost::vertices(m_trrt->get_tree()).second;

  boost::progress_display show_progress(std::distance(vit, vie));

  for(; vit != vie; vit++){ 

    typename TRRTSamplerTraits::Sample_rep* s = m_sample_gen->get_quenched_sample(m_trrt->get_tree()[*vit].sample);
    ++show_progress;
    if (s != NULL){
      boost::format fp("%.3f"); fp % eval_f(s);
      // std::cout<<fp.str()<<std::endl;
      std::istringstream i(fp.str());
      double x; i>>x;
      //  std::cout<<"Quenched sample energy:" <<x<<std::endl;
      quenched_mins.insert(make_pair(x,s));

    }

    else 
      cont_failed++;
      
  }
    std::cout<<"Minimization didn't work for "<< cont_failed<<" samples"<<std::endl;
  std::list<typename TRRTSamplerTraits::Sample_rep*> samples;
  for(typename std::map<double,typename TRRTSamplerTraits::Sample_rep*>::iterator 
	it = quenched_mins.begin(); it != quenched_mins.end(); it++)
    samples.push_back(it->second);
  *bin << samples;

  *xml << boost::serialization::make_nvp("quenched_mins", quenched_mins);
  
  delete bin;
  out_bin.close();
  delete xml;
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
