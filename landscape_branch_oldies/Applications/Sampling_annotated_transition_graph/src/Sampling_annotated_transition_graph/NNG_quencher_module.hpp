#include <SBL/Models/BLN_quencher_with_unconstrained_optimization.hpp>
#include <boost/graph/adj_list_serialize.hpp>
#include <SBL/IO/Hierarchical_serialization_xml_archive.hpp>

#include <SBL/Modules/Module_base.hpp>

template<class ModuleInput, class Traits>
class T_NNG_quencher_module : public SBL::Modules::Module_base
{
public:

  typedef T_NNG_quencher_module<ModuleInput, Traits> Self;

  typedef SBL::Modules::Module_base                         Base;
  
  typedef typename Traits::EL_sample_rep                    EL_sample_rep;

  typedef typename Traits::Nearest_neighbors_graph          Graph;

  typedef typename boost::graph_traits<Graph>::vertex_descriptor Vertex;

  struct Is_less_sample;

  typedef std::map<EL_sample_rep, Vertex, Is_less_sample>           Sample_set;

  Sample_set* m_sorted_minima;

  Graph*      m_graph;

  double     m_epsilon;

  inline T_NNG_quencher_module(void);

  inline ~T_NNG_quencher_module(void);

  inline void run(SBL::Modules::Module_input& input, unsigned verbose, std::ostream& out);

  inline void report(const std::string& prefix);

  template <class InputIterator>
  inline void init_energies(InputIterator begin, InputIterator end, Graph& G);

  template <class InputIterator>
  inline void enrich_nng(InputIterator begin, InputIterator end, Graph& G);

};//end T_NNG_quencher_module

//Implementation

template <class ModuleInput, class Traits>
struct T_NNG_quencher_module<ModuleInput, Traits>::
  Is_less_sample
{
  
  double m_epsilon;
  inline Is_less_sample(double eps) : m_epsilon(eps) {}
  inline bool operator()(EL_sample_rep u, EL_sample_rep v)const
  {
    return SBL::Models::get_sample(u).get_height() + m_epsilon < SBL::Models::get_sample(v).get_height();
  }
};

template <class ModuleInput, class Traits>
T_NNG_quencher_module<ModuleInput, Traits>::
T_NNG_quencher_module(void) 
  : Base("NNG Quencher"),
    m_sorted_minima(NULL),
    m_graph(NULL)
{
  Base::get_options()->add_options()
    ("nng-quencher-epsilon", boost::program_options::value<double>(&this->m_epsilon)->default_value(0.01), "Delta Energy Threshold for statuing equality between two minima");
}

template <class ModuleInput, class Traits>
T_NNG_quencher_module<ModuleInput, Traits>::
~T_NNG_quencher_module(void) 
{
  if(m_sorted_minima != NULL)
    delete m_sorted_minima;
}

template <class ModuleInput, class Traits>
void 
T_NNG_quencher_module<ModuleInput, Traits>::
run(SBL::Modules::Module_input& input, unsigned verbose, std::ostream& out)
{
  ModuleInput& input_spe = (ModuleInput&)input;
  if(boost::num_vertices(input_spe.get_nearest_neighbors_graph()) == 0)
    return;

  if(m_sorted_minima != NULL)
    delete m_sorted_minima;
  m_sorted_minima = new Sample_set(m_epsilon);
  this->m_graph = &input_spe.get_nearest_neighbors_graph();
  init_energies(boost::vertices(input_spe.get_nearest_neighbors_graph()).first,
		boost::vertices(input_spe.get_nearest_neighbors_graph()).second,
		input_spe.get_nearest_neighbors_graph());
  enrich_nng(boost::vertices(input_spe.get_nearest_neighbors_graph()).first,
	       boost::vertices(input_spe.get_nearest_neighbors_graph()).second,
	       input_spe.get_nearest_neighbors_graph());
  
}

template <class ModuleInput, class Traits>
void 
T_NNG_quencher_module<ModuleInput, Traits>::
report(const std::string& prefix)
{
  if(this->m_graph == NULL)
    return;

  std::string file_name = prefix + "_nng_with_quench.xml";
  std::ofstream out(file_name.c_str());
  boost::archive::xml_oarchive* archive = new boost::archive::xml_oarchive(out);
  *archive << boost::serialization::make_nvp("nng", this->m_graph);
  delete archive;
  out.close();

}

template <class ModuleInput, class Traits>
template <class InputIterator>
void 
T_NNG_quencher_module<ModuleInput, Traits>::
init_energies(InputIterator begin, InputIterator end, Graph& G)
{
  if(this->m_graph == NULL)
    return;
  BLN_toolbox toolbox;
  
  for(InputIterator it = begin; it != end; it++)
    {
      double* coords = new double[SBL::Models::get_sample(G[*it]).dimension()];

      for(unsigned i = 0 ; i < SBL::Models::get_sample(G[*it]).dimension(); i++)
	coords[i] = SBL::Models::get_sample(G[*it])[i];

      SBL::Models::get_sample(G[*it]).set_height(toolbox.get_energy_c(coords));
    }
}

template <class ModuleInput, class Traits>
template <class InputIterator>
void 
T_NNG_quencher_module<ModuleInput, Traits>::
enrich_nng(InputIterator begin, InputIterator end, Graph& G)
{
  SBL::Models::BLN_quencher_with_unconstrained_optimization quench;
  
  unsigned n = std::distance(begin, end);
  unsigned i = 1;
  for(InputIterator it = begin; it != end; i++, it++)
    {
      double energy;
      std::pair<bool, EL_sample_rep> q = quench(G[*it], energy);
      
      if(q.first)
	{
	  SBL::Models::get_sample(q.second).set_height(energy);
	  std::cout<<"Sample rep " << i << " / " << n << ", energy quenched: "<<SBL::Models::get_sample(q.second).get_height()<<std::endl;

	  typename Sample_set::iterator find = m_sorted_minima->find(q.second);
	  if(find == m_sorted_minima->end()) 
	    find = m_sorted_minima->insert(std::make_pair(q.second, boost::add_vertex(q.second, G))).first;
	  boost::add_edge(*it, find->second, G);
	  
	}
    }
}
