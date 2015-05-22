#include <SBL/Models/Points_d_file_loader.hpp>
#include <SBL/Models/Sample_manipulators.hpp>
#include <CGAL/Random.h>

#include <boost/date_time/posix_time/posix_time.hpp> //include all types plus i/o

//List of classes

template <class PointD, class Sample_generator, class NN_query> class T_Sample_selector_for_RRT;
template <class PointD, class Sample_generator, class NN_query> class T_Sample_selector_for_stratified_RRT;
template <class Sample_generator> class T_Sample_selector_for_BH;
template <class PointD, class SampleGenerator,class NNQuery> class T_Sample_selector_for_RRT_BH;

template <class PointD, class SampleGenerator, class NNQuery>
class T_Sample_selector_for_RRT{

public:

  typedef T_Sample_selector_for_RRT<PointD, SampleGenerator, NNQuery> Self;
  typedef NNQuery                                           NN_query;
  typedef SampleGenerator                                   Sample_generator;
  typedef typename Sample_generator::EL_sample        EL_sample;
  typedef typename NN_query::Distance::FT             FT;
  typedef boost::mt19937 RNGType;
  typedef SBL::Models::T_Points_d_file_loader<PointD>  File_loader; 

protected: 
  
  static std::string s_multi_init_point_file_name;
  bool        m_is_initialized;

  Sample_generator* m_sample_gen;
  //the query for nearest neighbour
  NN_query*  m_nn_query;
  //delta displace parameter
  FT m_displace_delta;
  EL_sample m_init_point;
  EL_sample m_p_rand;

  boost::posix_time::ptime ref_time;

  bool          m_verbose;
  std::ostream* m_log;

public:

  unsigned debug_index;
public:

  
  T_Sample_selector_for_RRT()
    : m_is_initialized(false),
      m_sample_gen(NULL),
      m_nn_query(new NN_query()),
      m_displace_delta(0)
  {
    SBL::Models::default_sample(m_init_point);

  }

  ~T_Sample_selector_for_RRT()
  {
    if(m_nn_query != NULL)
      delete m_nn_query;
    m_nn_query = NULL;
    SBL::Models::delete_sample(m_init_point);
  }

  inline void set_log(bool verbose, std::ostream& log) {m_verbose = verbose; m_log = & log;}

  inline void set_options(boost::program_options::options_description& options)const
  {
    options.add_options()
      ("multi-init,i", boost::program_options::value<std::string>(&Self::s_multi_init_point_file_name), "Start from a set of initial points instead of one: provide the file");
  }
  inline bool check_options(std::string& message)const
  {
    return true;
  }

  inline bool is_existing(EL_sample& p)const{

    if(m_nn_query->get_number_of_points() == 0)
      return false;

    EL_sample q = (*m_nn_query)(p);

    if(p == q)
      return true;

    assert(SBL::Models::get_sample(p).has_height());
    if(SBL::Models::get_sample(q).has_height())
      {
	FT delta = SBL::Models::get_sample(p).get_height() - SBL::Models::get_sample(q).get_height();
	if(delta < 0)
	  delta *= -1;
	CGAL::Uncertain<bool> b2(delta <=  SBL::Models::get_sample(p).get_delta_height_threshold());
	return !b2.is_certain() || b2;
      }

    CGAL::Uncertain<bool> b1(m_nn_query->get_distance(p, q) <= 1e-3);
    if(!SBL::Models::get_sample(q).has_height())
      return !b1.is_certain() || b1;

    assert(SBL::Models::get_sample(q).has_height());


    // if(!((b1.is_certain() && b1) || (b2.is_certain() && b2)))
    //   {
    // 	(*this->m_log) << "compare energies: " << std::setprecision(10) << SBL::Models::get_sample(p).get_height() << " vs " << SBL::Models::get_sample(q).get_height() << std::endl;
    // 	(*this->m_log) << "delta: " << delta << " vs " << 1e-3 << std::endl;
    // 	(*this->m_log) << "is existing related to energy ? " << (b2.is_certain() && b2) << std::endl;
    // 	(*this->m_log) << "is existing ? " << ((b1.is_certain() && b1) || (b2.is_certain() && b2)) << std::endl;
    //   }
    
   
    return (b1.is_certain() && b1);
  }
    
  inline void update_query(EL_sample& p){
    assert(m_nn_query != NULL);
    assert(!this->is_existing(p));

    if(!this->m_is_initialized)
      this->load_init_points();

    m_nn_query->insert(p);

    m_sample_gen->update(SBL::Models::get_sample(p).cartesian_begin(), SBL::Models::get_sample(p).cartesian_end());
  }
    // inline void set_query(NN_query& nn_query){
  //   m_nn_query = &nn_query;}
  inline void init_query(){
    if(m_nn_query != NULL)
      delete m_nn_query;
    m_nn_query = new NN_query();
  }
  inline void set_delta(const FT& delta){
    m_displace_delta = delta;
  }  
  inline EL_sample& get_init_point(void)
  {
    return this->m_init_point;
  }
  inline EL_sample set_init_point(const std::vector<FT>& coords){
    SBL::Models::make_sample(coords.size(), coords.begin(), coords.end(), m_init_point);
    assert(m_nn_query != NULL);
    if(!coords.empty())
      {
	m_nn_query->insert(m_init_point);
	m_sample_gen->update(coords.begin(), coords.end());
      }
    return m_init_point;
  } 
  inline const FT& get_delta()const{
    // (*this->m_log)<<"get delta: " <<m_displace_delta<<std::endl;
    return m_displace_delta;
  }
  
  inline void set_sample_gen(Sample_generator& sample_gen){
    m_sample_gen = &sample_gen;
  }

  inline EL_sample get_nearest_neighbour(EL_sample& p_rand, bool& dist_ok){
    assert(m_nn_query != NULL);

    if(!this->m_is_initialized)
      this->load_init_points();

    EL_sample nn = (*m_nn_query)(p_rand);

    std::vector<EL_sample> neighbours;

    // m_nn_query->set_number_of_neighbors(5);
    // (*m_nn_query)(p_rand, std::back_inserter(neighbours));

    // for (unsigned i = 0; i< neighbours.size(); i++){
    //   FT distance = m_nn_query->get_distance(p_rand, neighbours[i]);
    //   (*this->m_log)<<"Distance from rand to selected point"<<distance<<std::endl;

    // }
    FT distance = m_nn_query->get_distance(p_rand, nn);
    // (*this->m_log)<<"Distance from rand to selected point"<<distance<<std::endl;
    CGAL::Uncertain<bool> b(distance > m_displace_delta);
    dist_ok = b.is_certain() && b;
    
    return nn;

  }
  
  inline const EL_sample& get_last_generated_sample(void)const
  {
    return this->m_p_rand;
  }
 

inline EL_sample operator()(){

    if(!this->m_is_initialized)
      this->load_init_points();

    assert(m_sample_gen != NULL);
   
    
    bool dist_ok = false;
    EL_sample p_select;
    SBL::Models::default_sample(p_select);
    
    //return the nearest neighbour restricted to the current bucket of a random sample only if the distance btw the latter two is superior to the stepsize of the bucket
    while (!dist_ok){
      
      this->m_p_rand = (*m_sample_gen)();

      p_select = get_nearest_neighbour(this->m_p_rand, dist_ok);
      //SBL::Models::delete_sample(this->m_p_rand);
    }

    return p_select;
}

// #warning ("Warning:  temporary random selection of point in the query for RRT selector")
// inline EL_sample operator()(){

//   unsigned nb_points = m_nn_query->get_number_of_points();
//   // (*this->m_log)<<"Nb of points in the selector : " << nb_points ;

//   boost::posix_time::time_duration diff = boost::posix_time::microsec_clock::local_time().time_of_day();

//   RNGType* rng =  new RNGType(diff.total_microseconds());

//   boost::uniform_int<>* distribution = new  boost::uniform_int<>(0,nb_points - 1);;

//   boost::variate_generator< RNGType, boost::uniform_int<> >* dice = new boost::variate_generator< RNGType, boost::uniform_int<> >(*rng, *distribution);

//   unsigned int rand =  (*dice)();  

//   //  (*this->m_log) << " selected point :"  << rand <<std::endl;

//   delete distribution;
//   delete dice;
//   delete rng;

//   return m_nn_query->get_point(rand);
  
  
// }


  inline void load_init_points(void)
  {
    if(this->m_is_initialized)
      return;

    this->m_is_initialized = true;

    if(Self::s_multi_init_point_file_name.compare("") == 0)
      return;

    File_loader file_loader;
    file_loader.get_file_names().push_back(Self::s_multi_init_point_file_name.c_str());
    file_loader.load();
  
    for(unsigned i = 0; i < file_loader.get_data().size(); i++)
      {
	EL_sample p;
	SBL::Models::default_sample(p);
	SBL::Models::make_sample(file_loader.get_data()[i].dimension(), 
				 file_loader.get_data()[i].cartesian_begin(),
				 file_loader.get_data()[i].cartesian_end(),
				 p);
	m_nn_query->insert(p);
	m_sample_gen->update(SBL::Models::get_sample(p).cartesian_begin(), SBL::Models::get_sample(p).cartesian_end());
      }

    //static option, so we erase the file after loading it, avoiding
    //conflicts after reuse of the file loader (cf stratified)
    file_loader.get_file_names().pop_back();

  }

    //Serialization
      
  public:

  friend class access;

  template <class Archive>
  inline void serialize(Archive& ar, const unsigned BOOST_PFTO int version)
  {
    ar & boost::serialization::make_nvp("delta", m_displace_delta);
    ar & boost::serialization::make_nvp("init_point", m_init_point);
      
  }


};

template <class PointD, class SampleGenerator, class NNQuery>
std::string T_Sample_selector_for_RRT<PointD, SampleGenerator, NNQuery>::s_multi_init_point_file_name = "";

template <class PointD, class SampleGenerator, class NNQuery>
class T_Sample_selector_for_stratified_RRT{
public:
  typedef NNQuery                                           NN_query;
  typedef SampleGenerator                                   Sample_generator;
  typedef typename Sample_generator::EL_sample          EL_sample;
  typedef T_Sample_selector_for_RRT<PointD, Sample_generator, NN_query>            Sample_selector_for_RRT;
             
  typedef typename NNQuery::Distance::FT                 FT;

protected: 

  std::vector<Sample_selector_for_RRT*> m_sample_selectors;

  unsigned int m_current_layer;

  Sample_generator* m_sample_gen;
  
  bool          m_verbose;
  std::ostream* m_log;


public:

  T_Sample_selector_for_stratified_RRT(unsigned nb_selectors = 2)
    : m_sample_selectors(nb_selectors, NULL),
      m_current_layer(1),
      m_sample_gen(NULL)
      
  { 
    for(unsigned i = 0; i < m_sample_selectors.size(); i++)
      m_sample_selectors[i] = new Sample_selector_for_RRT();
    assert(nb_selectors > 1);
  }
  ~T_Sample_selector_for_stratified_RRT()
  {
    for(unsigned i = 0; i < m_sample_selectors.size(); i++)
      delete m_sample_selectors[i];
    m_sample_selectors.clear();
  }

  inline void set_log(bool verbose, std::ostream& log) {m_verbose = verbose; m_log = & log;}


  inline FT get_delta(){
    assert(m_current_layer < m_sample_selectors.size());
    return m_sample_selectors[m_current_layer]->get_delta();
  }
  inline void init_query(){
    for (unsigned i = 0; i < m_sample_selectors.size(); i++)  
      m_sample_selectors[i]->init_query();
  }
  inline void set_sample_gen(Sample_generator& sample_gen){
    m_sample_gen = &sample_gen;
    for (unsigned i = 0; i < m_sample_selectors.size(); i++) m_sample_selectors[i]->set_sample_gen(*m_sample_gen);
  }
  inline const EL_sample& get_last_generated_sample(void)const
  {
    return m_sample_selectors[m_current_layer]->get_last_generated_sample();
  }
  inline void set_options(boost::program_options::options_description& options)const
  {
    m_sample_selectors[0]->set_options(options);
  }
  inline bool check_options(std::string& message)const
  {
    return m_sample_selectors[0]->check_options(message);
  }
  // inline void update(EL_sample& p_quenched, unsigned layer  EL_sample& p){
  //   assert(m_current_layer < m_sample_selectors.size());
  //   m_sample_selectors[m_current_layer].update(p);
  //   (*this->m_log) << p_quenched.get_point() << std::endl;
  //   m_sample_selectors[0].update(p_quenched);
  //   if (m_current_layer + 1 < m_sample_selectors.size()) m_current_layer ++;
  //   else m_current_layer = 0;

  //   (*this->m_log)<<"Current layer"<<m_current_layer<<std::endl;
  // }

  inline bool is_existing(EL_sample& p)const{
    // (*this->m_log) << "LAYER: " << m_current_layer << std::endl;
    return m_sample_selectors[m_current_layer]->is_existing(p);
  }

  inline bool is_existing(EL_sample& p, unsigned layer)const{
    assert(layer < m_sample_selectors.size());
    // (*this->m_log) << "LAYER: " << layer << std::endl;
    return m_sample_selectors[layer]->is_existing(p);
  }

  inline void update_query(EL_sample& p, unsigned layer){
    assert(layer < m_sample_selectors.size());
    assert(!this->is_existing(p, layer));
    m_sample_selectors[layer]->update_query(p);
  }
  inline void update_layer(unsigned layer){
    assert(layer < m_sample_selectors.size());
    m_current_layer = layer;
    m_sample_selectors[layer]->load_init_points();
  }
  inline Sample_selector_for_RRT& operator[](unsigned i){
    assert(i < m_sample_selectors.size());
    // (*this->m_log)<<"get delta current layer: " <<i<<std::endl;
    //TODO: constructe the sample selectors before (as we said, with a vector of pointers, or with a list of selectors...)
    return *m_sample_selectors[i];
  }

  inline EL_sample operator()(){
    assert(m_current_layer < m_sample_selectors.size());
    return (*m_sample_selectors[m_current_layer])();
  }
    //Serialization
      
  public:

  friend class access;

  template <class Archive>
  inline void serialize(Archive& ar, const unsigned BOOST_PFTO int version)
  {
    ar & boost::serialization::make_nvp("selectors", m_sample_selectors);      
  }
};

  //The selector for BH

template <class SampleGenerator>
class T_Sample_selector_for_BH{

  typedef SampleGenerator                                   Sample_generator;
  typedef typename SampleGenerator::EL_sample               EL_sample; 
             
  typedef typename SampleGenerator::FT                      FT;

protected: 

  EL_sample  m_last_sample;
  Sample_generator* m_sample_gen;
  bool initialized;
  bool          m_verbose;
  std::ostream* m_log;


public:
  
  
  inline T_Sample_selector_for_BH()
    : m_sample_gen(NULL)
  {
    SBL::Models::default_sample(m_last_sample);
    initialized = false;
  }
  inline ~T_Sample_selector_for_BH()
  {
    SBL::Models::delete_sample(m_last_sample);
  }

  inline void set_log(bool verbose, std::ostream& log) {m_verbose = verbose; m_log = & log;}


  inline void set_sample_gen(Sample_generator& sample_gen){
    m_sample_gen = &sample_gen;
  }

  inline EL_sample set_init_point(const std::vector<FT>& coords){
    SBL::Models::make_sample(coords.size(), coords.begin(), coords.end(), m_last_sample);
    initialized = true;
    return m_last_sample;
  } 

  inline void set_options(boost::program_options::options_description& options)const
  {
  }   
  inline bool check_options(std::string& message)const
  {
    return true;
  }
  inline const EL_sample& get_last_generated_sample(void)const
  {
    return this->m_last_sample;
  }

  inline void update(EL_sample& p){
    m_last_sample = p;
  }

  inline bool is_existing(EL_sample& p){
    //  EL_sample q = (*this)();
    //   assert(SBL::Models::get_sample(p).has_height());
    //   assert(SBL::Models::get_sample(q).has_height());
    //   FT delta = SBL::Models::get_sample(p).get_height() - SBL::Models::get_sample(q).get_height();
    //   if(CGAL::Uncertain<bool>(delta < 0).is_certain() && CGAL::Uncertain<bool>(delta < 0))
    //     delta *= -1;
    //   CGAL::Uncertain<bool> b2(delta <= 1e-3);
    //  return b2.is_certain() && b2;
    return false; 
  }
  inline EL_sample operator()(void){
    assert(m_sample_gen != NULL);
    if (!initialized){
      m_last_sample = (*m_sample_gen)();
      // (*this->m_log)<<SBL::Models::get_sample(m_last_sample).get_point()<<std::endl;
      initialized = true;
    }
    return m_last_sample;
  }
    //Serialization
      
  public:

  friend class access;

  template <class Archive>
  inline void serialize(Archive& ar, const unsigned BOOST_PFTO int version)
  {  
  }
 
};

template <class PointD, class SampleGenerator,class NNQuery>
class T_Sample_selector_for_RRT_BH : public T_Sample_selector_for_BH<SampleGenerator>,
				     public T_Sample_selector_for_RRT<PointD, SampleGenerator, NNQuery>
{

public:
  
  typedef T_Sample_selector_for_BH<SampleGenerator>    Base_BH;
  typedef T_Sample_selector_for_RRT<PointD, SampleGenerator, NNQuery>    Base_RRT;
  typedef NNQuery                                           NN_query;
  typedef SampleGenerator                                   Sample_generator;
  typedef typename Sample_generator::EL_sample        EL_sample;
  typedef typename NNQuery::Distance::FT              FT;

  enum Mode {RRT, BH};
  

protected:

  Mode  m_current_mode; 

  static unsigned s_nb_switch_rrt;

  unsigned m_nb_select_bh;

public:
  
  T_Sample_selector_for_RRT_BH(): m_current_mode(BH), m_nb_select_bh(0)  {
  }

  inline void set_log(bool verbose, std::ostream& log) {Base_BH::set_log(verbose, log); Base_RRT::set_log(verbose, log);}

  inline void update_query(EL_sample& p){
    Base_RRT::update_query(p);
  }
  inline void update_mode(Mode mode){
    m_current_mode =  mode;
  }

  inline void update(EL_sample& p){
    if (m_current_mode == BH){
      m_nb_select_bh++;
      if (s_nb_switch_rrt == m_nb_select_bh){
	update_mode(RRT);
	m_nb_select_bh = 0 ;
      }
    }
    else if (m_current_mode == RRT){
      
      //*Base_BH::m_log<<"Switching to TRRT"<<s_nb_switch_rrt<<std::endl;
       update_mode(BH);
    }
      
    Base_RRT::update_query(p);
    Base_BH::update(p);
    
  }

  inline void set_sample_gen(Sample_generator& sample_gen){
    Base_BH::set_sample_gen(sample_gen);
    Base_RRT::set_sample_gen(sample_gen);

  }

  inline EL_sample set_init_point(const std::vector<FT>& coords){

    Base_RRT::set_init_point(coords);
    return Base_BH::set_init_point(coords);

  }
  inline void set_options(boost::program_options::options_description& options)const
  {
    Base_RRT::set_options(options);
    Base_BH::set_options(options);
    options.add_options()
     ("switch-rrt", boost::program_options::value<unsigned>(&s_nb_switch_rrt)->default_value(10), " Nb of steps of BH before an RRT selection is made");
  }
  inline bool check_options(std::string& message)const
  {
    return Base_RRT::check_options(message) && Base_BH::check_options(message);
  }
  inline bool is_existing(EL_sample& p){
    if(m_current_mode == RRT)
      return Base_RRT::is_existing(p);
    else
      return Base_BH::is_existing(p);
  }
  
  inline const EL_sample& get_last_generated_sample(void)const
  {
    if(m_current_mode == RRT)
      return Base_RRT::get_last_generated_sample();
    else
      return Base_BH::get_last_generated_sample();
      
  }

  inline EL_sample operator()(void){

    EL_sample p;
    SBL::Models::default_sample(p);
    if (m_current_mode == RRT){

      // *Base_BH::m_log<<"Switching to TRRT"<<s_nb_switch_rrt<<std::endl;
      //update_mode(BH);
      p = Base_RRT::operator()();
    }

    if (m_current_mode == BH){
      /* m_nb_select_bh++;
      if (s_nb_switch_rrt == m_nb_select_bh){
	update_mode(RRT);
	m_nb_select_bh = 0 ;
	}*/
      p = Base_BH::operator()();

      }

    return p;
  }

   //Serialization
      
  public:

  friend class access;

  template <class Archive>
  inline void serialize(Archive& ar, const unsigned BOOST_PFTO int version)
  {  
    ar & boost::serialization::make_nvp("bh_select", boost::serialization::base_object<Base_BH>(*this));
    ar & boost::serialization::make_nvp("rrt_select", boost::serialization::base_object<Base_RRT>(*this) );
  }

};


template <class PointD, class SampleGenerator, class NNQuery>
std::string T_Sample_selector_for_RRT<PointD, SampleGenerator, NNQuery>::s_multi_init_point_file_name = "";

template <class PointD, class SampleGenerator, class NNQuery>
class T_Sample_selector_for_stratified_RRT{
public:
  typedef NNQuery                                           NN_query;
  typedef SampleGenerator                                   Sample_generator;
  typedef typename Sample_generator::EL_sample          EL_sample;
  typedef T_Sample_selector_for_RRT<PointD, Sample_generator, NN_query>            Sample_selector_for_RRT;
             
  typedef typename NNQuery::Distance::FT                 FT;

protected: 

  std::vector<Sample_selector_for_RRT*> m_sample_selectors;

  unsigned int m_current_layer;

  Sample_generator* m_sample_gen;
  
  bool          m_verbose;
  std::ostream* m_log;


public:

  T_Sample_selector_for_stratified_RRT(unsigned nb_selectors = 2)
    : m_sample_selectors(nb_selectors, NULL),
      m_current_layer(1),
      m_sample_gen(NULL)
      
  { 
    for(unsigned i = 0; i < m_sample_selectors.size(); i++)
      m_sample_selectors[i] = new Sample_selector_for_RRT();
    assert(nb_selectors > 1);
  }
  ~T_Sample_selector_for_stratified_RRT()
  {
    for(unsigned i = 0; i < m_sample_selectors.size(); i++)
      delete m_sample_selectors[i];
    m_sample_selectors.clear();
  }

  inline void set_log(bool verbose, std::ostream& log) {m_verbose = verbose; m_log = & log;}


  inline FT get_delta(){
    assert(m_current_layer < m_sample_selectors.size());
    return m_sample_selectors[m_current_layer]->get_delta();
  }
  inline void init_query(){
    for (unsigned i = 0; i < m_sample_selectors.size(); i++)  
      m_sample_selectors[i]->init_query();
  }
  inline void set_sample_gen(Sample_generator& sample_gen){
    m_sample_gen = &sample_gen;
    for (unsigned i = 0; i < m_sample_selectors.size(); i++) m_sample_selectors[i]->set_sample_gen(*m_sample_gen);
  }
  inline const EL_sample& get_last_generated_sample(void)const
  {
    return m_sample_selectors[m_current_layer]->get_last_generated_sample();
  }
  inline void set_options(boost::program_options::options_description& options)const
  {
    m_sample_selectors[0]->set_options(options);
  }
  inline bool check_options(std::string& message)const
  {
    return m_sample_selectors[0]->check_options(message);
  }
  // inline void update(EL_sample& p_quenched, unsigned layer  EL_sample& p){
  //   assert(m_current_layer < m_sample_selectors.size());
  //   m_sample_selectors[m_current_layer].update(p);
  //   (*this->m_log) << p_quenched.get_point() << std::endl;
  //   m_sample_selectors[0].update(p_quenched);
  //   if (m_current_layer + 1 < m_sample_selectors.size()) m_current_layer ++;
  //   else m_current_layer = 0;

  //   (*this->m_log)<<"Current layer"<<m_current_layer<<std::endl;
  // }

  inline bool is_existing(EL_sample& p)const{
    // (*this->m_log) << "LAYER: " << m_current_layer << std::endl;
    return m_sample_selectors[m_current_layer]->is_existing(p);
  }

  inline bool is_existing(EL_sample& p, unsigned layer)const{
    assert(layer < m_sample_selectors.size());
    // (*this->m_log) << "LAYER: " << layer << std::endl;
    return m_sample_selectors[layer]->is_existing(p);
  }

  inline void update_query(EL_sample& p, unsigned layer){
    assert(layer < m_sample_selectors.size());
    assert(!this->is_existing(p, layer));
    m_sample_selectors[layer]->update_query(p);
  }
  inline void update_layer(unsigned layer){
    assert(layer < m_sample_selectors.size());
    m_current_layer = layer;
    m_sample_selectors[layer]->load_init_points();
  }
  inline Sample_selector_for_RRT& operator[](unsigned i){
    assert(i < m_sample_selectors.size());
    // (*this->m_log)<<"get delta current layer: " <<i<<std::endl;
    //TODO: constructe the sample selectors before (as we said, with a vector of pointers, or with a list of selectors...)
    return *m_sample_selectors[i];
  }

  inline EL_sample operator()(){
    assert(m_current_layer < m_sample_selectors.size());
    return (*m_sample_selectors[m_current_layer])();
  }
    //Serialization
      
  public:

  friend class access;

  template <class Archive>
  inline void serialize(Archive& ar, const unsigned BOOST_PFTO int version)
  {
    ar & boost::serialization::make_nvp("selectors", m_sample_selectors);      
  }
};

template <class PointD, class SampleGenerator,class NNQuery>
unsigned T_Sample_selector_for_RRT_BH<PointD, SampleGenerator, NNQuery>::s_nb_switch_rrt = 10;
