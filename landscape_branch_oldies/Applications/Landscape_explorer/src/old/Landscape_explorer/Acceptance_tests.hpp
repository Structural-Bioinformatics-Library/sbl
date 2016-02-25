#ifndef _ACCEPTANCE_TESTS_HPP_
#define _ACCEPTANCE_TESTS_HPP_

#include <boost/format.hpp>
#include <boost/serialization/nvp.hpp>
#include <SBL/Models/Sample_manipulators.hpp>

#include <boost/random.hpp>
#include <boost/generator_iterator.hpp>
#include <limits>


//List of classes
class Always_accept_test;
template <class AcceptanceTest1, class AcceptanceTest2, 
	  class AcceptanceTest3, class AcceptanceTest4, 
	  class AcceptanceTest5>
class T_Multitple_acceptance_tests;
template <class NumberType>
class Metropolis_test_with_temperature_tuning;
template <class NumberType>
class Metropolis_test_with_temperature_tuning_based_on_energy_range;
template <class NumberType>
class Stratified_metropolis_test_with_temperature_tuning;
template <class NumberType>
class BH_Metropolis_test_with_temperature_tuning;

class Always_accept_test
{ 
public:

typedef double FT;

private:
bool          m_verbose;
std::ostream* m_log;

public:

inline void set_log(unsigned verbose, std::ostream& log){m_verbose = verbose; m_log = &log;}

template <class ELSample> inline bool operator()(const ELSample& p, const ELSample& q){return true;}

inline void set_options(boost::program_options::options_description& options)const
{
}

inline bool check_options(std::string& message)const
{
  return true;
}

inline std::string get_name(void)const{return "none";}
inline std::string  get_params_string(void){return "";}
inline void set_kB(const FT& kB){}
inline void set_nb_fails_max(long int nb_fails_max){}
inline void set_T_init(const FT& T){}
  inline FT get_temperature(void)const{return 0;}
inline void set_lambda(const FT& lambda){}
inline void update(unsigned nb_fails_max){}
friend class access;
template <class Archive>inline void serialize(Archive& ar, const unsigned BOOST_PFTO int version){}

};

template <class AcceptanceTest1, 
	  class AcceptanceTest2,
	  class AcceptanceTest3 = Always_accept_test,
	  class AcceptanceTest4 = Always_accept_test,
	  class AcceptanceTest5 = Always_accept_test>
class T_Multitple_acceptance_tests
{
public:

  typedef T_Multitple_acceptance_tests<AcceptanceTest1, AcceptanceTest2, AcceptanceTest3, AcceptanceTest4, AcceptanceTest5> Self;
  typedef typename AcceptanceTest1::FT FT;

private:
  
  AcceptanceTest1                             m_test_1;
  AcceptanceTest2                             m_test_2;
  AcceptanceTest3                             m_test_3;
  AcceptanceTest4                             m_test_4;
  AcceptanceTest5                             m_test_5;

  static unsigned                             s_test_number;
  unsigned                                    m_number_of_tests;

public:
  
  inline T_Multitple_acceptance_tests(void)
    : m_number_of_tests(0)   
  {
    if(this->m_test_1.get_name().compare("none") != 0)
      {
	this->m_number_of_tests++;
      }
    if(this->m_test_2.get_name().compare("none") != 0)
      {
	this->m_number_of_tests++;
      }
    if(this->m_test_3.get_name().compare("none") != 0)
      {
	this->m_number_of_tests++;
      }
    if(this->m_test_4.get_name().compare("none") != 0)
      {
	this->m_number_of_tests++;
      }
    if(this->m_test_5.get_name().compare("none") != 0)
      {
	this->m_number_of_tests++;
      }
  }

  inline void set_options(boost::program_options::options_description& options)const
  {
    std::string option_names = "Number of the acceptance test:\n";
    if(this->m_test_1.get_name().compare("none") != 0)
      {
	option_names += "1: " + this->m_test_1.get_name() + " (default)\n";
      }
    if(this->m_test_2.get_name().compare("none") != 0)
      {
	option_names += "2: " + this->m_test_2.get_name() + "\n";
      }
    if(this->m_test_3.get_name().compare("none") != 0)
      {
	option_names += "3: " + this->m_test_3.get_name() + "\n";
      }
    if(this->m_test_4.get_name().compare("none") != 0)
      {
	option_names += "4: " + this->m_test_4.get_name() + "\n";
      }
    if(this->m_test_5.get_name().compare("none") != 0)
      {
	option_names += "5: " + this->m_test_5.get_name() + "\n";
      }
    options.add_options()
      ("test-number", boost::program_options::value<unsigned>(&Self::s_test_number)->default_value(1), option_names.c_str());
  }

  inline bool check_options(std::string& message)const
  {
    switch(Self::s_test_number)
      {
      case 1 : return this->m_test_1.check_options(message);
      case 2 : return this->m_test_2.check_options(message);
      case 3 : return this->m_test_3.check_options(message);
      case 4 : return this->m_test_4.check_options(message);
      case 5 : return this->m_test_5.check_options(message);
      default: message = "Test number should in between 1 and 5 included";
      }

    return false;
  }

  inline void set_log(unsigned verbose, std::ostream& log)
  {
    this->m_test_1.set_log(verbose, log);  
    this->m_test_2.set_log(verbose, log);
    this->m_test_3.set_log(verbose, log);
    this->m_test_4.set_log(verbose, log);
    this->m_test_5.set_log(verbose, log);
  }
  
  template <class ELSample>
  inline bool operator()(const ELSample& p, const ELSample& q)
  {
    assert(Self::s_test_number > 0 && Self::s_test_number <= this->m_number_of_tests);
    switch(Self::s_test_number)
      {
      case 1: return this->m_test_1(p, q);
      case 2: return this->m_test_2(p, q);
      case 3: return this->m_test_3(p, q);
      case 4: return this->m_test_4(p, q);
      case 5: return this->m_test_5(p, q);
      default: assert(false);
      }
  }

  inline std::string  get_params_string(void){
    assert(Self::s_test_number > 0 && Self::s_test_number <= this->m_number_of_tests);
    switch(Self::s_test_number)
      {
      case 1: return this->m_test_1.get_params_string();
      case 2: return this->m_test_2.get_params_string();
      case 3: return this->m_test_3.get_params_string();
      case 4: return this->m_test_4.get_params_string();
      case 5: return this->m_test_5.get_params_string();
      default: assert(false);
      }
  }
  inline void set_kB(const FT& kB){
    assert(Self::s_test_number > 0 && Self::s_test_number <= this->m_number_of_tests);
    switch(Self::s_test_number)
      {
      case 1: this->m_test_1.set_kB(kB); break;
      case 2: this->m_test_2.set_kB(kB); break;
      case 3: this->m_test_3.set_kB(kB); break;
      case 4: this->m_test_4.set_kB(kB); break;
      case 5: this->m_test_5.set_kB(kB); break;
      default: assert(false);
      }
  }
  inline void set_nb_fails_max(long int nb_fails_max){
    assert(Self::s_test_number > 0 && Self::s_test_number <= this->m_number_of_tests);
    switch(Self::s_test_number)
      {
      case 1: this->m_test_1.set_nb_fails_max(nb_fails_max); break;
      case 2: this->m_test_2.set_nb_fails_max(nb_fails_max); break;
      case 3: this->m_test_3.set_nb_fails_max(nb_fails_max); break;
      case 4: this->m_test_4.set_nb_fails_max(nb_fails_max); break;
      case 5: this->m_test_5.set_nb_fails_max(nb_fails_max); break;
      default: assert(false);
      }
  }
  inline void set_T_init(const FT& T){
    assert(Self::s_test_number > 0 && Self::s_test_number <= this->m_number_of_tests);
    switch(Self::s_test_number)
      {
      case 1: this->m_test_1.set_T_init(T); break;
      case 2: this->m_test_2.set_T_init(T); break;
      case 3: this->m_test_3.set_T_init(T); break;
      case 4: this->m_test_4.set_T_init(T); break;
      case 5: this->m_test_5.set_T_init(T); break;
      default: assert(false);
      }
  }
  inline FT  get_temperature(void)const{
    assert(Self::s_test_number > 0 && Self::s_test_number <= this->m_number_of_tests);
    switch(Self::s_test_number)
      {
      case 1: return this->m_test_1.get_temperature(); break;
      case 2: return this->m_test_2.get_temperature(); break;
      case 3: return this->m_test_3.get_temperature(); break;
      case 4: return this->m_test_4.get_temperature(); break;
      case 5: return this->m_test_5.get_temperature(); break;
      default: assert(false);
      }
    return 0;
  }
  inline void set_lambda(const FT& lambda){
    assert(Self::s_test_number > 0 && Self::s_test_number <= this->m_number_of_tests);
    switch(Self::s_test_number)
      {
      case 1: this->m_test_1.set_lambda(lambda); break;
      case 2: this->m_test_2.set_lambda(lambda); break;
      case 3: this->m_test_3.set_lambda(lambda); break;
      case 4: this->m_test_4.set_lambda(lambda); break;
      case 5: this->m_test_5.set_lambda(lambda); break;
      default: assert(false);
      }
  }
  inline void update(unsigned nb_fails_max){
    assert(Self::s_test_number > 0 && Self::s_test_number <= this->m_number_of_tests);
    switch(Self::s_test_number)
      {
      case 1: this->m_test_1.update(); break;
      case 2: this->m_test_2.update(); break;
      case 3: this->m_test_3.update(); break;
      case 4: this->m_test_4.update(); break;
      case 5: this->m_test_5.update(); break;
      default: assert(false);
      }
  }
  friend class access;
  template <class Archive>
  inline void serialize(Archive& ar, const unsigned BOOST_PFTO int version)
  {
    assert(Self::s_test_number > 0 && Self::s_test_number <= this->m_number_of_tests);
    switch(Self::s_test_number)
      {
      case 1: boost::serialization::serialize(ar, this->m_test_1, version); break;
      case 2: boost::serialization::serialize(ar, this->m_test_2, version); break;
      case 3: boost::serialization::serialize(ar, this->m_test_3, version); break;
      case 4: boost::serialization::serialize(ar, this->m_test_4, version); break;
      case 5: boost::serialization::serialize(ar, this->m_test_5, version); break;
      default: assert(false);
      }
  }
  inline void reinitialize_parameters(bool trrt_or_bh){
    switch(Self::s_test_number)
      {
      case 3: 
	m_test_3.reinitialize_parameters(trrt_or_bh);
      }
  }


};

template <class AcceptanceTest1, 
	  class AcceptanceTest2,
	  class AcceptanceTest3,
	  class AcceptanceTest4,
	  class AcceptanceTest5>
unsigned T_Multitple_acceptance_tests<AcceptanceTest1, AcceptanceTest2, AcceptanceTest3, AcceptanceTest4, AcceptanceTest5>::s_test_number = 1;

//////////////////////////////////////////////////////////////////////


// template <bool PROTECTED>
// CGAL::Interval_nt<PROTECTED> exp(const CGAL::Interval_nt<PROTECTED>& x)
// {
//   return CGAL::Interval_nt<PROTECTED>(exp(x.inf()), exp(x.sup()));
// }

template <class NumberType = double>
class Metropolis_test_with_temperature_tuning{

public:
  typedef NumberType FT;
  typedef boost::mt19937 RNGType;
  
protected:
  
  // Boltzmann constant
  FT m_Boltz_K;

  //Parameters for temperature manipulation scheme//

  // number of consecutive failures
  FT m_T;

  std::vector<FT> m_temperatures;

  long int m_nb_fails;    
  // num of consecutive failures to increase T
  long int m_nb_fails_max; 

  // temp. multiplicative factor
  FT m_lambda_Tmf;    
  
  // counters
  long int Tmf_multiplications, Tmf_divisions;

  // nb of rejected points during a run
  long int m_nb_rejected;

  long m_decrease_energy;

  RNGType* rng;
  boost::uniform_real<>* distribution;
  boost::variate_generator< RNGType, boost::uniform_real<> >*
  dice;
    
  bool          m_verbose;
  std::ostream* m_log;

public:


  Metropolis_test_with_temperature_tuning(): m_nb_fails(0), Tmf_multiplications(0), Tmf_divisions(0) , m_nb_rejected(0), m_decrease_energy(0)
  {
    rng = new RNGType(time(NULL));
    distribution = new boost::uniform_real<>(0,1);
    dice = new boost::variate_generator< RNGType, boost::uniform_real<> >(*rng, *distribution);
  }

  ~Metropolis_test_with_temperature_tuning()
  {
    delete rng;
    delete distribution;
    delete dice;
  }

  inline void set_options(boost::program_options::options_description& options)const
  {
  }

  inline bool check_options(std::string& message)const
  {
    return true;
  }

  inline void set_log(unsigned verbose, std::ostream& log){m_verbose = verbose; m_log = &log;}
  

  inline std::string get_name(void)const
  {
    return "Metropolis with temperature tunning";
  }

  inline std::string  get_params_string(void){
    boost::format ft("Temp:  %s;  Lambda :%s ; kB : %s; ");
    ft % m_T % m_lambda_Tmf %  m_Boltz_K;
    return ft.str();
  }
  inline void set_kB(const FT& kB){
    m_Boltz_K = kB;
  }
  inline void set_nb_fails_max(long int nb_fails_max){
    m_nb_fails_max =  nb_fails_max;
  }
  inline void set_T_init(const FT& T){
    m_T = T;
    m_temperatures.push_back(m_T);
  }
  inline FT get_temperature(void)const{return m_T;}
  inline void set_lambda(const FT& lambda){
    m_lambda_Tmf = lambda;
  }
  inline void update(unsigned nb_fails_max){
    m_nb_fails_max =  nb_fails_max;
  }
  template<class ELSample>
  inline bool operator()(const ELSample& p, const ELSample& q){
    assert(SBL::Models::get_sample(p).has_height());
    assert(SBL::Models::get_sample(q).has_height());
    
    bool res = false; // result

    FT h_p = SBL::Models::get_sample(p).get_height();
    FT h_q = SBL::Models::get_sample(q).get_height();
  

    if (h_q > h_p){
      //FT expo = (h_new - h_near) / (m_Boltz_K*m_T);

      FT delta_h = h_q - h_p;
      FT expo = delta_h / (m_Boltz_K*m_T);
      FT metro = exp ( -expo );

    
      assert(metro >= 0 && metro <= 1);
      FT random  = (*dice)();
      //    (*this->m_log) << "Random accept: "<<random<<std::endl;
      bool accept_metro = metro > random;

      // energy increases, but moderate climb accepted
      if (accept_metro){
	// decrease temp
	m_T  *= m_lambda_Tmf; 
	m_temperatures.push_back(m_T);
	// reset failure counter
	m_nb_fails = 0;              
	Tmf_divisions += 1;
	res = true;
      }
      // climb faile: increase the temperature
      else{
	// increment the failure counter and the overall rejection counter
	m_nb_rejected++;
	m_nb_fails++;           
	if(m_nb_fails >= m_nb_fails_max){
	  m_T /= m_lambda_Tmf; // increase temp	  	
	  m_temperatures.push_back(m_T);
	  Tmf_multiplications += 1;
	  m_nb_fails = 0;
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

  


  //Serialization
      
public:

  friend class access;

  template <class Archive>
  inline void serialize(Archive& ar, const unsigned BOOST_PFTO int version)
  {
    ar & boost::serialization::make_nvp("nb_rejected", m_nb_rejected);
    ar & boost::serialization::make_nvp("T", m_T);    
    ar & boost::serialization::make_nvp("temperatures", m_temperatures);
    ar & boost::serialization::make_nvp("LambdaTmf", m_lambda_Tmf);
    ar & boost::serialization::make_nvp("Tmf_multiplications",Tmf_multiplications);
    ar & boost::serialization::make_nvp("Tmf_divisions",Tmf_divisions);
    ar & boost::serialization::make_nvp("nb_fails_max", m_nb_fails_max);
    ar & boost::serialization::make_nvp("nb_decrease", m_decrease_energy);

      
  }
  
};
template <class NumberType = double>
class Metropolis_test_with_temperature_tuning_based_on_energy_range{

public:
  typedef NumberType FT;
  typedef boost::mt19937 RNGType;
  
protected:
  
  // Boltzmann constant
  FT m_Boltz_K;

  //Parameters for temperature manipulation scheme//

  // number of consecutive failures
  FT m_T;
  std::vector<FT> m_temperatures;
  long int m_nb_fails;    
  // num of consecutive failures to increase T
  long int m_nb_fails_max; 

  FT m_curr_max_energy, m_curr_min_energy;

  // temp. multiplicative factor
  FT m_lambda_Tmf;    
  
  // counters
  long int Tmf_multiplications, Tmf_divisions;

  // nb of rejected points during a run
  long int m_nb_rejected;

  long m_decrease_energy;

  RNGType* rng;
  boost::uniform_real<>* distribution;
  boost::variate_generator< RNGType, boost::uniform_real<> >*
  dice;


  bool          m_verbose;
  std::ostream* m_log;
    
public:


  Metropolis_test_with_temperature_tuning_based_on_energy_range(): m_nb_fails(0), m_curr_max_energy(std::numeric_limits<double>::max()), m_curr_min_energy(std::numeric_limits<double>::min()) ,  Tmf_multiplications(0), Tmf_divisions(0), m_nb_rejected(0), m_decrease_energy(0)
  {
    rng = new RNGType(time(NULL));

    distribution = new boost::uniform_real<>(0,1);
    dice = new boost::variate_generator< RNGType, boost::uniform_real<> >(*rng, *distribution);
  }

  ~Metropolis_test_with_temperature_tuning_based_on_energy_range()
  {
    delete rng;
    delete distribution;
    delete dice;
  }

  inline void set_options(boost::program_options::options_description& options)const
  {
  }

  inline bool check_options(std::string& message)const
  {
    return true;
  }

  inline void set_log(unsigned verbose, std::ostream& log){m_verbose = verbose; m_log = &log;}

  inline std::string get_name(void)const
  {
    return "Metropolis with temperature tunning based on energy range";
  }

  inline std::string  get_params_string(void){
    boost::format ft("Temp:  %s;  Lambda :%s ; kB : %s; ");
    ft % m_T % m_lambda_Tmf %  m_Boltz_K;
    return ft.str();
  }
  inline void set_kB(const FT& kB){
    m_Boltz_K = kB;
  }
  inline void set_nb_fails_max(long int nb_fails_max){
    m_nb_fails_max =  nb_fails_max;
  }
  inline void set_T_init(const FT& T){
    m_T = T;
    m_temperatures.push_back(m_T);
  }
  inline FT get_temperature(void)const{return m_T;}
  inline void set_lambda(const FT& lambda){
    m_lambda_Tmf = lambda;
  }

  inline void update(unsigned nb_fails_max){
    m_nb_fails_max =  nb_fails_max;
  }

  inline void update_bounds(FT energy){

    if  (m_curr_max_energy == std::numeric_limits<double>::max()){
      m_curr_min_energy =  energy;
      m_curr_max_energy =  energy;
    }
    else {  
      if (energy < m_curr_min_energy ) m_curr_min_energy =  energy;
      if (energy > m_curr_max_energy ) m_curr_max_energy =  energy;
    }
  }
  template<class ELSample>
  inline bool operator()(const ELSample& p, const ELSample& q){

    assert(SBL::Models::get_sample(p).has_height());
    assert(SBL::Models::get_sample(q).has_height());
    
    bool res = false; // result

    FT h_p = SBL::Models::get_sample(p).get_height();
    FT h_q = SBL::Models::get_sample(q).get_height();
    //
    if  (m_curr_max_energy == std::numeric_limits<double>::max()) update_bounds(h_p);
    //  (*this->m_log)<<"Energy range: "<<m_curr_max_energy << " " << m_curr_min_energy<<std::endl;
    // (*this->m_log)<<"energies p & q: "<<h_p<<" " <<h_q<<std::endl;


    if (h_q > h_p){
      //FT expo = (h_new - h_near) / (m_Boltz_K*m_T);

      FT delta_h = h_q - h_p;
      FT expo = delta_h / (m_Boltz_K*m_T);
      FT metro = exp ( -expo );

      assert(metro >= 0 && metro <= 1);
      //      FT random  = (*dice)();
      // (*this->m_log)<< "Random accept: "<<random<<std::endl;
      bool accept_metro = metro > 0.5;

      // energy increases, but moderate climb accepted
      if (accept_metro){

	FT cost_range = m_curr_max_energy - m_curr_min_energy;
	if (cost_range == 0) cost_range = 1;
				    
	// decrease temp

	FT cost_var = (h_q - h_p)/(0.1 * cost_range);
	//	if(m_T / pow(2,  cost_var) > 0)


	//Warning: with errors, the temperature can be 0, that is not
	//permitted. If 0, we do not change the temperature.
	FT T_tmp = m_T / pow(2., cost_var);
	if(this->m_verbose)
	  {
	    //	    (*this->m_log) << "cost_range: " << cost_range << std::endl;
            //(*this->m_log) << "delta_h: " << delta_h << std::endl;
	    //(*this->m_log) << "division factor for temperature: " << pow(2., cost_var) << std::endl;
	  }
	if(T_tmp > 0){
	  m_T = T_tmp;
	  m_temperatures.push_back(m_T);
	}

	// reset failure counter
	m_nb_fails = 0;              
	Tmf_divisions += 1;
	res = true;
      }
      // climb faile: increase the temperature
      else{
	// increment the failure counter and the overall rejection counter
	m_nb_rejected++;
	m_T *= pow(2, m_lambda_Tmf); // increase temp	 	 
	m_temperatures.push_back(m_T);

	
	Tmf_multiplications += 1;      
      }
    }
    
    // energy decreases: always accept
    else 
      {
	res = true;
	m_decrease_energy++;
      }

    if (res) update_bounds(h_q);

    return res;

  }

  


  //Serialization
      
public:

  friend class access;

  template <class Archive>
  inline void serialize(Archive& ar, const unsigned BOOST_PFTO int version)
  {
    ar & boost::serialization::make_nvp("nb_rejected", m_nb_rejected);
    ar & boost::serialization::make_nvp("T", m_T);    
    ar & boost::serialization::make_nvp("temperatures", m_temperatures);


    ar & boost::serialization::make_nvp("LambdaTmf", m_lambda_Tmf);
    ar & boost::serialization::make_nvp("Tmf_multiplications",Tmf_multiplications);
    ar & boost::serialization::make_nvp("Tmf_divisions",Tmf_divisions);
    ar & boost::serialization::make_nvp("nb_fails_max", m_nb_fails_max);
    ar & boost::serialization::make_nvp("nb_decrease", m_decrease_energy);

      
  }
  
};

template <class NumberType = double>
class Stratified_metropolis_test_with_temperature_tuning{

public:
  typedef NumberType                                 FT;

  typedef Metropolis_test_with_temperature_tuning<FT>                      Metropolis_T;
  
protected:
  std::vector<Metropolis_T*>         m_metropolis_tests;
  unsigned int m_current_layer;

  bool          m_verbose;
  std::ostream* m_log;
  
public:

  inline Stratified_metropolis_test_with_temperature_tuning(unsigned nb_instances = 2)
    : m_metropolis_tests(nb_instances, NULL),
      m_current_layer(1)
  {
    for(unsigned i = 0; i < m_metropolis_tests.size(); i++)
      m_metropolis_tests[i] = new Metropolis_T();
    assert(nb_instances > 1);
  }

  inline ~Stratified_metropolis_test_with_temperature_tuning()
  {
    for (unsigned i = 0; i < m_metropolis_tests.size(); i++ )
      delete m_metropolis_tests[i];
    m_metropolis_tests.clear();
  }

public:


  inline void set_options(boost::program_options::options_description& options)const
  {
  }

  inline bool check_options(std::string& message)const
  {
    return true;
  }

  inline void set_log(unsigned verbose, std::ostream& log){m_verbose = verbose; m_log = &log;}

  inline std::string get_name(void)const
  {
    return "Metropolis with temperature tunning for stratified";
  }

  inline Metropolis_T& operator[](unsigned i){
    assert(i < m_metropolis_tests.size());
    return *m_metropolis_tests[i];
  }

  inline FT get_temperature(void)const{return (*m_metropolis_tests[m_current_layer]).get_temperature();}

  inline void update(unsigned current_layer){
    assert(current_layer < m_metropolis_tests.size());
    m_current_layer =  current_layer;
    
  }
  template<class ELSample>
  inline bool operator()(const ELSample& p, const ELSample& q){
    assert(m_current_layer < m_metropolis_tests.size());
    return (*m_metropolis_tests[m_current_layer])(p,q);

  }

  inline std::string  get_params_string(void){

    std::string str = m_metropolis_tests[m_current_layer]->get_params_string();

    // std::string str = m_metropolis_tests[0]->get_params_string() +  m_metropolis_tests[1]->get_params_string();
    return str;
  }

  //Serialization
      
public:

  friend class access;

  template <class Archive>
  inline void serialize(Archive& ar, const unsigned BOOST_PFTO int version)
  {
    ar & boost::serialization::make_nvp("tests", m_metropolis_tests);

  }
};

template <class NumberType = double>
class BH_Metropolis_test_with_temperature_tuning{

public:
  typedef NumberType FT;
  typedef boost::mt19937 RNGType;
  
protected:
  
  // Boltzmann constant
  FT m_Boltz_K;

  //Parameters for temperature manipulation scheme//

  // number of consecutive failures
  FT m_T;
  std::vector<FT> m_temperatures;
  long int m_nb_fails;    
  // num of consecutive failures to increase T

  unsigned m_nb_fails_max;
  FT m_proba_accept;
  unsigned m_interval_check_temp;

  // temp. multiplicative factor
  FT m_lambda_Tmf;    
  
  // counters
  long int Tmf_multiplications, Tmf_divisions;

  // nb of rejected points during a run
  long int m_nb_rejected;
  long int m_nb_accepted;

  long m_decrease_energy;

  RNGType* rng;
  boost::uniform_real<>* distribution;
  boost::variate_generator< RNGType, boost::uniform_real<> >*
  dice;

  bool          m_verbose;
  std::ostream* m_log;

  bool m_reinit_params;
    
public:


  BH_Metropolis_test_with_temperature_tuning():
    m_nb_fails(0),
    m_proba_accept(0.3), 
    m_interval_check_temp(30), 
    Tmf_multiplications(0),
    Tmf_divisions(0), 
    m_nb_rejected(0), 
    m_nb_accepted(0), 
    m_decrease_energy(0),
    m_reinit_params(false)
  {
    rng = new RNGType(time(NULL));

    distribution = new boost::uniform_real<>(0,1);
    dice = new boost::variate_generator< RNGType, boost::uniform_real<> >(*rng, *distribution);
  }

  ~BH_Metropolis_test_with_temperature_tuning()
  {
    delete rng;
    delete distribution;
    delete dice;
  }

  inline void set_log(unsigned verbose, std::ostream& log){m_verbose = verbose; m_log = &log;}


  inline void set_options(boost::program_options::options_description& options)const
  {
  }

  inline bool check_options(std::string& message)const
  {
    return true;
  }

  inline std::string get_name(void)const
  {
    return "Metropolis with temperature tunning for Basin hopping";
  }

  inline std::string  get_params_string(void){
    boost::format ft("Temp:  %s;  Lambda :%s ; kB : %s; ");
    ft % m_T % m_lambda_Tmf %  m_Boltz_K;
    return ft.str();
  }
  inline void set_kB(const FT& kB){
    m_Boltz_K = kB;
  }
  inline void set_nb_fails_max(long int nb_fails_max){
    m_nb_fails_max =  nb_fails_max;
  }
  inline void set_T_init(const FT& T){
    m_T = T;
    m_temperatures.push_back(m_T);
    
  }
  inline void reinitialize_parameters(bool trrt_or_bh){

    m_reinit_params = trrt_or_bh;
    m_temperatures.push_back(m_T);
    //  m_T = *(m_temperatures.begin());
    //   std::cout<<"New temp init"<<m_T<<std::endl;
  }  
  inline void reinitialize_parameters(unsigned i){
    m_T = m_temperatures[i];
    //   std::cout<<"New temp init"<<m_T<<std::endl;
  }
  
  inline FT get_temperature(void)const{return m_T;}
  inline void set_lambda(const FT& lambda){
    m_lambda_Tmf = lambda;
  }
  template<class ELSample>
  inline bool operator()(const ELSample& p, const ELSample& q){
    std::cout<<"Temp is : "<<m_T<<std::endl;

    if (m_reinit_params){
      unsigned i = SBL::Models::get_sample(p).get_secondary_index();
      m_T = m_temperatures[i];

      std::cout<<"In rrt mode; temp is: "<<i<<
					     " "<<m_temperatures.size()<<" "<<m_T<<std::endl;
    }

    
    assert(SBL::Models::get_sample(p).has_height());
    assert(SBL::Models::get_sample(q).has_height());
    
    bool res = false; // result

    FT h_p = SBL::Models::get_sample(p).get_height();
    FT h_q = SBL::Models::get_sample(q).get_height();
  
    // (*this->m_log) << "energies: " << h_q << " " << h_p << std::endl;
    if (h_q > h_p){
      //FT expo = (h_new - h_near) / (m_Boltz_K*m_T);

      FT delta_h = h_q - h_p;
      FT expo = delta_h / (m_Boltz_K*m_T);
      FT metro = exp ( -expo );

      assert(metro >= 0 && metro <= 1);
      FT random  = (*dice)();
    
      bool accept_metro = metro > random;
      // (*this->m_log) << "metro vs random: " << metro << " " << random << std::endl;
      // energy increases, but moderate climb accepted
      if (accept_metro)   res = true;

      // climb faile: increase the temperature
      else{
	// increment the failure counter and the overall rejection counter
	m_nb_rejected++;

      }
    }
    // energy decreases: always accept
    else 
      {
	res = true;
	m_decrease_energy++;
      }
  
    if (res) m_nb_accepted++;
     // (*this->m_log) << "accepted ? " << res << std::endl;
    if ((m_nb_rejected + m_nb_accepted) % m_interval_check_temp == 0)
      adjust_temperature();
  
    return res;

  }
  inline void adjust_temperature(){
    FT proba =(double) m_nb_accepted/(double)(m_nb_rejected + m_nb_accepted);
    if (proba > m_proba_accept)
      m_T *=  m_lambda_Tmf;
    else 
      m_T /=  m_lambda_Tmf;

    // m_temperatures.push_back(m_T);

    // (*this->m_log) << "proba vs proba_accept: " << proba << " " << m_proba_accept << std::endl;	
    // (*this->m_log) << "adjusting temperature: " << m_T << std::endl;
  }

  //Serialization
      
public:

  friend class access;

  template <class Archive>
  inline void serialize(Archive& ar, const unsigned BOOST_PFTO int version)
  {
    ar & boost::serialization::make_nvp("nb_rejected", m_nb_rejected);
    ar & boost::serialization::make_nvp("T", m_T);    
    ar & boost::serialization::make_nvp("temperatures", m_temperatures);
    ar & boost::serialization::make_nvp("LambdaTmf", m_lambda_Tmf);
    ar & boost::serialization::make_nvp("Tmf_multiplications",Tmf_multiplications);
    ar & boost::serialization::make_nvp("Tmf_divisions",Tmf_divisions);
    ar & boost::serialization::make_nvp("nb_fails_max", m_nb_fails_max);
    ar & boost::serialization::make_nvp("nb_decrease", m_decrease_energy);

      
  }
  
};


#endif
