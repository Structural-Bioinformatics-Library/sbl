#ifndef _TRRT_SAMPLER_HPP_
#define _TRRT_SAMPLER_HPP_

#include<boost/graph/adjacency_list.hpp>
#include<boost/graph/subgraph.hpp>
#include <boost/progress.hpp>
#include <CGAL/Cartesian_d.h>
#include <boost/format.hpp>
#include <boost/serialization/nvp.hpp>
#include <boost/graph/adj_list_serialize.hpp>

// The modes for the algorithm, see paragraph T-RRT operating modes
// RRT_min:   to find the main minima of a landscape
// RRT_trans: to find a min energy path connecting two low energy confs

enum TRRT_modes {TRRT_trans, TRRT_min};

template <class TRRTSamplerTraits>
class T_RRT_sampler{

  // Types used in the sequel
public:
  typedef typename TRRTSamplerTraits::SampleRep                      Sample_rep;
  typedef typename TRRTSamplerTraits::Sample_generator               Sample_generator;
  typedef typename TRRTSamplerTraits::Height_evaluator               Height_evaluator;
  typedef typename TRRTSamplerTraits::NearestNeighborQueryEngine     NN_query_engine;
  
  typedef typename NN_query_engine::Distance                         Distance_function;

  //types related to the tree 
  struct VertexProperties{                                
    Sample_rep* sample;
    double energy;
    inline VertexProperties():sample(NULL){}

    inline VertexProperties(const VertexProperties& vp):sample(vp.sample), energy(vp.energy){}
      
  public:

    friend class access;
    template<class Archive> 
    inline void serialize(Archive& ar, const unsigned BOOST_PFTO int version)
    {
      ar & boost::serialization::make_nvp("energy", energy);
      ar & boost::serialization::make_nvp("sample", sample);
    }

  };

  // Adding a supplemental index for graph boost library
  struct Edge_property{
    double distance;
    double temp;
    double delta_energy;
    double compare_distance;
    inline Edge_property():distance(0),temp(0),delta_energy(0),compare_distance(0){}
    inline Edge_property(const Edge_property& ep):distance(ep.distance),
					   temp(ep.temp), 
					   delta_energy(ep.delta_energy), 
					   compare_distance(ep.compare_distance){}

    friend class access;
    template<class Archive> 
    inline void serialize(Archive& ar, unsigned version)
    {
      ar & boost::serialization::make_nvp("distance", distance);
      ar & boost::serialization::make_nvp("temperature", temp);
      ar & boost::serialization::make_nvp("delta_energy", delta_energy);
      ar & boost::serialization::make_nvp("compare_distance", compare_distance);
    }
  };
  typedef boost::adjacency_list<boost::vecS, boost::vecS, boost::undirectedS, VertexProperties, Edge_property>   Tree;

  typedef boost::graph_traits<Tree>                                                                              Traits;
  
  typedef typename Traits::vertex_descriptor                                                                     Vertex;
  typedef typename Traits::edge_descriptor                                                                       Edge;
  typedef typename Traits::vertex_iterator                                                                       Vertex_iterator;
  typedef typename Traits::edge_iterator                                                                         Edge_iterator;
  typedef typename Traits::adjacency_iterator                                                                    Adjacency_iterator;

  typedef std::vector<std::pair< std::pair <Sample_rep*,Sample_rep*>, double> >           Sample_pair_to_energy_map;

public:
  int    m_nb_fails_max;   // num of consecutive failures to increase T
  double m_lambda_Tmf;     // temp. multiplicative factor
  double m_delta;     // max step to walk along q_new -> q_rand
  
  // main instances
  Sample_generator* sample_generator;
  Height_evaluator height_evaluator;
  NN_query_engine&  nn_query_engine;
  Tree tree;             // tree grown

  double m_T, m_Boltz_K;
  double m_R_gas;
  long int m_nb_fails;     // number of consecutive failures

  bool nnq_naive_mode;
  unsigned m_num_accepted_metro;
  unsigned m_num_rejected;
  Sample_pair_to_energy_map  rejected_pairs2energies;
  Sample_pair_to_energy_map  accepted_metro_pairs2energies;
  // counters
  long Tmf_multiplications, Tmf_divisions;
  long m_decrease_energy;
    
  std::string m_extend_mode;

  unsigned m_nb_total_moveset;
  unsigned m_nb_extend;

  unsigned m_nb_false_neighbour;

protected:
  

public:
  inline T_RRT_sampler(NN_query_engine& query_engine):
    nn_query_engine(query_engine),nnq_naive_mode(true){
    Tmf_multiplications  = Tmf_divisions = 0; m_decrease_energy=0;m_nb_total_moveset=0;m_nb_extend=0;
    m_num_accepted_metro = 0;
    m_num_rejected = 0;
    m_nb_false_neighbour =0;
  }

  inline T_RRT_sampler(NN_query_engine& query_engine, Sample_generator& sample_gen):
    nn_query_engine(query_engine), sample_generator(&sample_gen),nnq_naive_mode(true){
    Tmf_multiplications  = Tmf_divisions = 0;m_decrease_energy=0;m_nb_total_moveset=0;m_nb_extend=0;
    m_num_accepted_metro = 0;
    m_num_rejected = 0;
    m_nb_false_neighbour =0;

  }
  inline ~T_RRT_sampler(void)
  {
  }

  friend class access;
  template <class Archive>
  inline void serialize(Archive& ar, unsigned version)
  {
    ar & boost::serialization::make_nvp("num_consecutive_failures_heating", m_nb_fails_max);
    ar & boost::serialization::make_nvp("num_consecutive_failures", m_nb_fails);
    ar & boost::serialization::make_nvp("temperature_multiplicative_factor", m_lambda_Tmf);
    ar & boost::serialization::make_nvp("delta", m_delta);

    ar & boost::serialization::make_nvp("temperature", m_T);
    ar & boost::serialization::make_nvp("Boltzman_constant", m_Boltz_K);
    ar & boost::serialization::make_nvp("Gas_constant", m_R_gas);


    ar & boost::serialization::make_nvp("nng_naive_mode", nnq_naive_mode);
    ar & boost::serialization::make_nvp("Tmf_multiplications", Tmf_multiplications);
    ar & boost::serialization::make_nvp("Tmf_divisions", Tmf_divisions);

    ar & boost::serialization::make_nvp("decrease_energy", m_decrease_energy);

    ar & boost::serialization::make_nvp("num_rejected", m_num_rejected);
    ar & boost::serialization::make_nvp("num_accepted_metro", m_num_accepted_metro);

    ar & boost::serialization::make_nvp("extend_mode", m_extend_mode);
    ar & boost::serialization::make_nvp("number_of_moveset", m_nb_total_moveset);
    ar & boost::serialization::make_nvp("number_of_extend", m_nb_extend); 
    
    ar & boost::serialization::make_nvp("tree", tree);
  
  }
  // friend class access;
  // template<class Archive> 
  // void save(Archive& ar, const unsigned version)const
  // {
  //   ar & boost::serialization::make_nvp("num_consecutive_failures_heating", m_nb_fails_max);
  //   ar & boost::serialization::make_nvp("num_consecutive_failures", m_nb_fails);
  //   ar & boost::serialization::make_nvp("temperature_multiplicative_factor", m_lambda_Tmf);
  //   ar & boost::serialization::make_nvp("delta", m_delta);

  //   ar & boost::serialization::make_nvp("temperature", m_T);
  //   ar & boost::serialization::make_nvp("Boltzman_constant", m_Boltz_K);
  //   ar & boost::serialization::make_nvp("Gas_constant", m_R_gas);


  //   ar & boost::serialization::make_nvp("nng_naive_mode", nnq_naive_mode);
  //   ar & boost::serialization::make_nvp("Tmf_multiplications", Tmf_multiplications);
  //   ar & boost::serialization::make_nvp("Tmf_divisions", Tmf_divisions);
    
  //   ar & boost::serialization::make_nvp("tree", tree);

  //   ar & boost::serialization::make_nvp("num_rejected", this->m_num_rejected);
  //   for(typename Sample_pair_to_energy_map::const_iterator 
  // 	  it = rejected_pairs2energies.begin(); it != rejected_pairs2energies.end(); it++)
  //     {
  // 	Sample_rep* s = const_cast<Sample_rep*>(it->first.first);
  // 	Sample_rep* t = const_cast<Sample_rep*>(it->first.second);
  // 	ar & boost::serialization::make_nvp("rejected_pair_sample_1", *s);
  // 	ar & boost::serialization::make_nvp("rejected_pair_sample_2", *t);
  // 	ar & boost::serialization::make_nvp("rejected_pair_energy", it->second);	
  //     }
  //   ar & boost::serialization::make_nvp("num_accepted_metro", this->m_num_accepted_metro);
  //   for(typename Sample_pair_to_energy_map::const_iterator 
  // 	  it = accepted_metro_pairs2energies.begin(); it != accepted_metro_pairs2energies.end(); it++)
  //     {
  // 	Sample_rep* s = const_cast<Sample_rep*>(it->first.first);
  // 	Sample_rep* t = const_cast<Sample_rep*>(it->first.second);
  // 	ar & boost::serialization::make_nvp("accepted_metro_pair_sample_1", *s);
  // 	ar & boost::serialization::make_nvp("accepted_metro_pair_sample_2", *t);
  // 	ar & boost::serialization::make_nvp("accepted_metro_pair_energy", it->second);	
  //     }

  //   ar & boost::serialization::make_nvp("extend_mode", m_extend_mode);
  //   ar & boost::serialization::make_nvp("number_of_moveset", this->m_nb_total_moveset);
  //   ar & boost::serialization::make_nvp("number_of_extend", this->m_nb_extend);
  //   double d = (double)this->m_nb_total_moveset / (double)this->m_nb_extend;
  //   ar & boost::serialization::make_nvp("average_of_moveset", d);
    
  // }

  // template<class Archive> 
  // void load(Archive& ar, const unsigned version)
  // {
  //   ar & boost::serialization::make_nvp("num_consecutive_failures_heating", m_nb_fails_max);
  //   ar & boost::serialization::make_nvp("num_consecutive_failures", m_nb_fails);
  //   ar & boost::serialization::make_nvp("temperature_multiplicative_factor", m_lambda_Tmf);
  //   ar & boost::serialization::make_nvp("delta", m_delta);
  
  //   ar & boost::serialization::make_nvp("temperature", m_T);
  //   ar & boost::serialization::make_nvp("Boltzman_constant", m_Boltz_K);
  //   ar & boost::serialization::make_nvp("Gas_constant", m_R_gas);


  //   ar & boost::serialization::make_nvp("nng_naive_mode", nnq_naive_mode);
  //   ar & boost::serialization::make_nvp("Tmf_multiplications", Tmf_multiplications);
  //   ar & boost::serialization::make_nvp("Tmf_divisions", Tmf_divisions);
    
  //   ar & boost::serialization::make_nvp("tree", tree);

  //   //Do not load the maps !!!!
  //   ar & boost::serialization::make_nvp("num_rejected", this->m_num_rejected);
  //   for(unsigned i = 0; i < this->m_num_rejected; i++)
  //     {
  // 	Sample_rep s, t;
  // 	double energy;
  // 	ar & boost::serialization::make_nvp("rejected_pair_sample_1", s);
  // 	ar & boost::serialization::make_nvp("rejected_pair_sample_2", t);
  // 	ar & boost::serialization::make_nvp("rejected_pair_energy", energy);
  //     }

  //   ar & boost::serialization::make_nvp("num_accepted_metro", this->m_num_accepted_metro);
  //   m_decrease_energy = boost::num_vertices(tree) - this->m_num_accepted_metro;
  //   for(unsigned i = 0; i < this->m_num_accepted_metro; i++)
  //     {
  // 	Sample_rep s, t;
  // 	double energy;
  // 	ar & boost::serialization::make_nvp("accepted_metro_pair_sample_1", s);
  // 	ar & boost::serialization::make_nvp("accepted_metro_pair_sample_2", t);
  // 	ar & boost::serialization::make_nvp("accepted_metro_pair_energy", energy);
  //     }


  //   ar & boost::serialization::make_nvp("extend_mode", m_extend_mode);
  //   ar & boost::serialization::make_nvp("number_of_moveset", this->m_nb_total_moveset);
  //   std::cout << this->m_nb_total_moveset << std::endl;
  //   ar & boost::serialization::make_nvp("number_of_extend", this->m_nb_extend);
  //   double d;
  //   ar & boost::serialization::make_nvp("average_of_moveset", d);

  // }
            
  // BOOST_SERIALIZATION_SPLIT_MEMBER();
  
  inline const Tree& get_tree()const{return tree;}
  inline Tree& get_tree(){return tree;}
  inline void set_naive_query_mode(bool nnq_mode){ nnq_naive_mode = nnq_mode;}
  inline void set_params(
		  double lambda_Tmf,
		  double T,
		  unsigned nb_fails_max,
		  double delta,
		  double Boltz_K,
		  double R_gas,
		  std::string extend_mode){

    m_T = T;
    //  std::cout<<m_T<<T<<m_R_gas<<R_gas<<std::endl;
    m_lambda_Tmf = lambda_Tmf;
    std::cout<<"lambda:"<< m_lambda_Tmf<<std::endl;

    m_delta = delta;
    std::cout<<"delta:"<< m_delta<<std::endl;

    m_Boltz_K = Boltz_K;
    m_R_gas = R_gas;
    std::cout<<"NB fails max:"<<nb_fails_max<<std::endl;
    m_nb_fails_max = nb_fails_max;

    m_extend_mode = extend_mode;
  }
  inline void init_tree();
  inline std::pair<Vertex, bool> grow_tree(void);
  inline void grow_tree(unsigned& nb_samples);
  inline void dump_samples(std::ostream& out);
  inline std::pair<Vertex, bool> run(void)
  {
    return grow_tree();
  }
  inline void run(unsigned& nb_samples){
    init_tree();
    grow_tree(nb_samples);
    std::cerr << boost::format("T multiplications and divisions: %d %d\n") %  Tmf_multiplications % Tmf_divisions;
  }

  inline void record_reject(Sample_rep* s, Sample_rep* t, double delta_energy){
    rejected_pairs2energies.push_back(std::make_pair(std::make_pair(s,t), delta_energy));
    m_num_rejected++;
  }
  inline void record_accepted_metro(Sample_rep* s, Sample_rep* t, double delta_energy){
    accepted_metro_pairs2energies.push_back(std::make_pair(std::make_pair(s,t), delta_energy));
    m_num_accepted_metro++;
  }
  
  inline Sample_pair_to_energy_map& get_reject_map(){
    return rejected_pairs2energies;
  }
  inline Sample_pair_to_energy_map& get_accepted_metro_map(){
    return accepted_metro_pairs2energies;
  }
  inline Sample_rep*  extend_qnear(Sample_rep* qnear, Sample_rep*  qrand);
  inline bool  perform_transition_test_and_tune_temperature(Sample_rep* qnear, Sample_rep*  qnew);
  inline std::pair<Sample_rep*,double> get_nearest_neighbor_in_tree(Sample_rep* p);
};

// This function perform a liner interpolation from qnear to qrand, by steps of delta_dist,
// and return qnew
// xfc : quite unsure about the details...

template <class TRRTSamplerTraits>
typename T_RRT_sampler<TRRTSamplerTraits>::Sample_rep* T_RRT_sampler<TRRTSamplerTraits>::
extend_qnear(Sample_rep* q_near, Sample_rep*  q_rand)
{
  Sample_rep * q_ext;
  assert(q_near->get_point() != q_rand->get_point());
  if (m_extend_mode == "i")   q_ext = (*sample_generator).get_next_sample_moveset_i(q_near, q_rand, m_delta);
  if (m_extend_mode == "g" )  q_ext = (*sample_generator).get_next_sample_moveset_g(q_near, q_rand, m_delta);
  if (m_extend_mode == "a" )  q_ext = (*sample_generator).get_next_sample_moveset_a(q_near, q_rand, m_delta);
  if (m_extend_mode == "o" )  q_ext = (*sample_generator).get_next_sample_moveset_ipopt(q_near, q_rand, m_delta);
  //hibrid extend: global if lambda<lambdamax, an with optimization otherwise
  if (m_extend_mode == "h" ) {
    //   std::cout<<"Nb of fails: "<<m_nb_fails<<std::endl;
    if (m_nb_fails >= m_nb_fails_max - 1){
      q_ext = (*sample_generator).get_next_sample_moveset_ipopt(q_near, q_rand, m_delta);
      // std::cout<<"Hybrid:  performing optimization"<<std::endl;
    }
    else  q_ext = (*sample_generator).get_next_sample_moveset_g(q_near, q_rand, m_delta);
    
  }
  assert(q_ext->get_point() != q_near->get_point());

  unsigned cont = 0;
  //if (m_extend_mode == "g" || m_extend_mode == "a" || m_extend_mode == "o" m_extend_mode == "g"){
  if (m_extend_mode != "i" && m_extend_mode != "h") {
    bool nn_ok = false;

    while (!nn_ok)
      {
	//check if we still get the correct neighbour q near in the tree
	std::pair<Sample_rep*,double> NN_dist;
	this->m_nb_total_moveset++;
	if(nnq_naive_mode)
	  NN_dist = get_nearest_neighbor_in_tree(q_ext);
	else
	  {
	    Sample_rep* nn = nn_query_engine(q_ext);
	    NN_dist = std::make_pair(nn, nn_query_engine.get_distance(q_ext, nn)); 
	  }
   
	// std::cout<<"the nearest neighbour: "<<(NN_dist.first)->get_point()<<std::endl<<"real : "<<q_near->get_point()<<std::endl;

	// std::cout<<"Distances min "<<NN_dist.second<<"Distance qnear "<<dist(q_ext,q_near)<<std::endl;

	if ((NN_dist.first)->get_point() == q_near->get_point())
	  {
	    nn_ok = true; 
	    cont = 0;
	  }
	else
	  {
	    
	    cont++;
	    if (m_extend_mode == "g" ){
	      (*sample_generator).remove_last_sample();

	      q_ext = (*sample_generator).get_next_sample_moveset_g(q_near, q_rand, m_delta);
	    }

	    if (m_extend_mode == "a" ){
	      (*sample_generator).remove_last_sample();

	      q_ext = (*sample_generator).get_next_sample_moveset_a(q_near, q_rand, m_delta);
	    }
	    //temporary
	    if (m_extend_mode == "o" ) {m_nb_false_neighbour++;  
	      (*sample_generator).remove_last_sample();

	      q_ext = (*sample_generator).get_next_sample_moveset_g(q_near, q_rand, m_delta);
	    }
	    if (m_extend_mode == "h") {m_nb_false_neighbour++;  
	      (*sample_generator).remove_last_sample();
	      // std::cout<<"NB of false neighbour"<<cont<<" "<< m_nb_false_neighbour<<std::endl;
	      q_ext = (*sample_generator).get_next_sample_moveset_g(q_near, q_rand, m_delta);
	    }
	  }
      }

    this->m_nb_extend++;
  }

  return q_ext;
}

template <class TRRTSamplerTraits>
bool T_RRT_sampler<TRRTSamplerTraits>::
perform_transition_test_and_tune_temperature(Sample_rep* qnear, Sample_rep*  qnew)
{
  bool res = false; // result
  double h_near = height_evaluator(qnear);
  double h_new = height_evaluator(qnew);
  
  // energy increases
  //  std::cout<<"Diff Heights : "<<h_new-h_near<<std::endl;
  //  std::cout<<"T vs Boltz : "<< m_T << " " <<std::endl;
  // std::cout<<"T vs Boltz : "<< m_T << " " << m_R_gas<<std::endl;
  if (h_new > h_near) {
    //double expo = (h_new - h_near) / (m_Boltz_K*m_T);

    double delta_h = h_new - h_near;
    double expo = delta_h / (m_R_gas*m_T);
    double metro = exp ( -expo );
    assert(metro >= 0 && metro <= 1);
    double random = ((double)rand()/(double)RAND_MAX);
    
    //   std::cout<<"Metropolis: exposant: "<<expo<<" metro accept: "<<metro<<std::endl;
    bool accept_metro = metro > random;
    // energy increases, but moderate climb accepted
    if (accept_metro)  {
      if (m_extend_mode != "h"){

      m_T  /= m_lambda_Tmf; // decrease temp
      }
      m_nb_fails = 0;                   // reset failure counter
      Tmf_divisions += 1;
      res = true;
      record_accepted_metro(qnear, qnew, delta_h);
    }
    // climb faile: increase the temperature
    else{
      m_nb_fails++;            // increment the failure counter
      if(m_nb_fails >= m_nb_fails_max)
	{
	  if (m_extend_mode != "h"){
	    m_T *= m_lambda_Tmf; // increase temp
	  
	  
	    Tmf_multiplications += 1;
	    m_nb_fails = 0;
	  }
	  record_reject(qnear, qnew, delta_h);

	}
    }
  }
  // energy decreases: always accept
  else 
    {
      res = true;
      m_decrease_energy++;
    }

  return res;
}

template <class TRRTSamplerTraits>
std::pair<typename T_RRT_sampler<TRRTSamplerTraits>::Sample_rep*,double>  
T_RRT_sampler<TRRTSamplerTraits>::
get_nearest_neighbor_in_tree(Sample_rep* p){
  Vertex_iterator vib, vie;
  boost::tie(vib,vie ) = boost::vertices(tree);
  assert(boost::num_vertices(tree) != 0);
  // std::cout<<"Point tree"<<std::endl;
  // std::cout<<"Num vertices in tree: "<<boost::num_vertices(tree)<<std::endl;
  Sample_rep* q = tree[*vib].sample;
  //  std::cout<<"Point tree"<<q->get_point()<<std::endl;
  double dist_min = nn_query_engine.get_distance(q, p) ; 
  Vertex nn = *vib;

  vib++;
  for (;vib != vie; vib++){
    double dist_pq = nn_query_engine.get_distance(tree[*vib].sample, p); 
    //  std::cout<<"Distances: "<<dist_pq<<" "<<dist_min<<std::endl;
    if (dist_pq < dist_min){ 
      dist_min = dist_pq;
      nn = *vib;
    }
  }
  std::pair<Sample_rep*,double> NN_and_dist = std::make_pair(tree[nn].sample, dist_min);
  return NN_and_dist;
}
template <class TRRTSamplerTraits>
void T_RRT_sampler<TRRTSamplerTraits>::
init_tree(){
  std::cout<<"NNQ query mode : "<<nnq_naive_mode<<std::endl;
  Sample_rep* qrand = (*sample_generator).get_next_sample();

  Vertex v = boost::add_vertex(tree);
  qrand->set_secondary_index(v);
  tree[v].sample = qrand;
  tree[v].energy = height_evaluator(qrand);
  if(!nnq_naive_mode)
    {
      nn_query_engine.insert(qrand);
    }
}
template <class TRRTSamplerTraits>
std::pair<typename T_RRT_sampler<TRRTSamplerTraits>::Vertex, bool>
 T_RRT_sampler<TRRTSamplerTraits>::
grow_tree(void){
  Sample_rep* qrand,* qnear,* qnew;
  std::pair<Sample_rep*,double> NN_and_dist;
  // grab the next sample. several opionts:
  // -- generation at random without any memory
  // -- generation at random using the memory mechanism (like classical Monte Carlo)
  qrand = (*sample_generator).get_next_sample();
  // find the NN of qrand
  if(nnq_naive_mode)
    NN_and_dist = get_nearest_neighbor_in_tree(qrand);
  else
    {
      Sample_rep* nn = nn_query_engine(qrand);
      NN_and_dist = std::make_pair(nn, nn_query_engine.get_distance(qrand, nn)); 
    }   
  // qrand too close from qnear: skip it
  if (NN_and_dist.second < m_delta) 
    {
      // (*sample_generator).remove_last_sample();
      return std::make_pair(Vertex(), false);
    }
    
    // extension step
    qnear = NN_and_dist.first ;
    qnew = extend_qnear(qnear, qrand);
    
    //
    if (!perform_transition_test_and_tune_temperature(qnear, qnew))
      {
	// (*sample_generator).remove_last_sample();
	return std::make_pair(Vertex(), false);
      }

    //tree maintanance
    //add the node in the tree
    Vertex v = boost::add_vertex(tree);
    // if(boost::num_vertices(tree) > 35000)
    qnew->set_secondary_index(v);
    tree[v].sample = qnew;
    tree[v].energy = height_evaluator(qnew);
	
    //  add the edgec
    Vertex u = qnear->get_secondary_index();
    Edge e = boost::add_edge(v,u, tree).first;
    tree[e].temp = m_T;
    if(tree[v].energy > tree[u].energy)
      tree[e].delta_energy = tree[v].energy - tree[u].energy;
    else
      tree[e].delta_energy = tree[u].energy - tree[v].energy;
    //query database maintanance
    if (!nnq_naive_mode)
      nn_query_engine.insert(qnew);
        
    return std::make_pair(v, true);
}
template <class TRRTSamplerTraits>
void T_RRT_sampler<TRRTSamplerTraits>::
grow_tree(unsigned& nb_samples){
  while(boost::num_vertices(tree) < nb_samples)
    grow_tree();
}

template <class TRRTSamplerTraits>
void T_RRT_sampler<TRRTSamplerTraits>::
dump_samples(std::ostream& out){


  Vertex_iterator vib, vie;
  boost::tie(vib,vie ) = boost::vertices(tree);

  Vertex v = *vib;
  std::cout<<"NB of vertices in the tree"<<boost::num_vertices(tree)<<std::endl;
  std::cout<<"dim: "<<tree[v].sample->dimension()<<std::endl;
  std::cout<<"NB false neighbour: "<<m_nb_false_neighbour<<std::endl;
  out<< boost::num_vertices(tree) <<" "<<tree[v].sample->dimension()<<std::endl;
  assert(boost::num_vertices(tree) != 0);
    for (;vib != vie; vib++){
      Sample_rep* p = tree[*vib].sample;
      for (unsigned i = 0; i< p->dimension(); i++) out<< p->cartesian(i) <<" ";
      out << std::endl;
    }
  
}

#endif
