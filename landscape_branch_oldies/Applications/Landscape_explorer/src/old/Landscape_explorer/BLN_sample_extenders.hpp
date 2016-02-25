#ifndef _BLN_SAMPLE_EXTENDERS_HPP_
#define _BLN_SAMPLE_EXTENDERS_HPP_

 
#include <BLN/MC_toolbox.hpp>
#include <SBL/Models/Sample_manipulators.hpp>
#include <CGAL/Cartesian_d.h>
#include <CGAL/Timer.h> 

template <class ELSample, class DistanceFunction>
class T_BLN_sample_extender{

public:
  
  typedef DistanceFunction                              Distance;

  typedef  ELSample                                    EL_sample;                                   
  typedef typename Distance::FT                        FT;

  const static int n = NATOMS;

protected: 

  //an instance of MC toolbox, (MC.cpp wrapped in a class)
  MC_toolbox m_mc_toolbox;
  // extend mode "a"-- atomic moveset, "g" --global moveset, "i" --interpolation, "o" quench on the sphere
  std::string m_extend_mode;
  //to do initialize

  FT m_displace_delta;

  DistanceFunction* m_dist;

  EL_sample q_last_gen;

  bool    m_verbose;

  std::ostream* m_log;

public:           

  T_BLN_sample_extender(){
    m_dist = new DistanceFunction();
    m_extend_mode = "g";
    SBL::Models::default_sample(q_last_gen);
  }
  ~T_BLN_sample_extender()
  {
  }

  inline void set_log(unsigned verbose, std::ostream& log)
  {
    m_verbose = verbose;
    m_log = &log;
  }

  void set_extend_mode(std::string& extend_mode){
    m_extend_mode = extend_mode;
  }


  inline void set_delta(const FT& delta){
    m_displace_delta = delta;

  }
  inline double get_displace_delta(){
    return m_displace_delta;

  }
  inline void set_last_generated_sample(const EL_sample& q){
    q_last_gen = q;
  }

  inline void update(const FT& delta){
    set_delta(delta);
    
  }

  inline EL_sample operator()(const EL_sample& p){

    double nb_atoms_norm = sqrt( double(SBL::Models::get_sample(p).get_point().dimension() / 3) );
    //    (*this->m_log)<<"NB atoms "<<nb_atoms_norm<<std::endl;
    if (m_extend_mode == "g") return get_next_sample_moveset_g(p,nb_atoms_norm* m_displace_delta);
    else if (m_extend_mode == "a") return get_next_sample_moveset_a(p, m_displace_delta);
    else if (m_extend_mode == "i") return get_next_sample_moveset_i(p, nb_atoms_norm * m_displace_delta);

    else
      {
	std::cerr << "Error: not valid extend mode !!!! " << m_extend_mode << std::endl;
	assert(false);
      }
  }

    inline EL_sample get_next_sample_moveset_i(const EL_sample& qnear, const FT& delta){

      //for the first iteration, there is no last generated sample,
      //but it is not necessary since we can extend in any direction
      //because we have only the initial point. We have to treat this
      //special case.
      EL_sample s_dir;
      SBL::Models::default_sample(s_dir);
      if(this->q_last_gen == s_dir)
	s_dir = get_next_sample_moveset_g(qnear, delta);
      else
	s_dir = this->q_last_gen;

      assert(SBL::Models::get_sample(qnear).get_point().dimension() == SBL::Models::get_sample(s_dir).get_point().dimension() );

      double distance = (*m_dist)(qnear, s_dir);

      assert(distance > 0);
      typename CGAL::Cartesian_d<double>::Vector_d v = ( SBL::Models::get_sample(s_dir).get_point()- SBL::Models::get_sample(qnear).get_point())/ (distance / delta);
      typename CGAL::Cartesian_d<double>::Point_d point_new = SBL::Models::get_sample(qnear).get_point() + v;

    //create the sample
    EL_sample p_ext;
    SBL::Models::default_sample(p_ext);
    SBL::Models::make_sample(point_new.dimension(), point_new.cartesian_begin(), point_new.cartesian_end(),p_ext);
    return p_ext;
    }
  
  // returns the extended sample of qnear: qext; 
    inline EL_sample get_next_sample_moveset_a(const EL_sample& p, const FT& delta)
    {

  
      unsigned nb_atoms = SBL::Models::get_sample(p).get_point().dimension()/3 ;
      FT p_arr[3*nb_atoms];
      
      //the sample and its coordinates
      std::vector<FT> coords;
      
      //transform coords in appropriate format in order to perform uniform displace
      for ( unsigned i = 0; i < SBL::Models::get_sample(p).dimension();i++ ) p_arr[i] = SBL::Models::get_sample(p).cartesian(i);
      // (*this->m_log)<<"Delta"<<delta<<std::endl;
      m_mc_toolbox.uniform_displace(delta, p_arr, nb_atoms);
      
      //reconvert to match constructor of point_d
      for ( unsigned i = 0; i < 3*nb_atoms;i++ ) coords.push_back(p_arr[i]) ;
      
      //create the sample
      EL_sample p_ext;
      SBL::Models::default_sample(p_ext);
      SBL::Models::make_sample(3*nb_atoms, coords.begin(), coords.end(), p_ext);
      return p_ext;
    }

// returns the extended sample of qnear: qext; 
    inline EL_sample get_next_sample_moveset_with_descent(const EL_sample& p, const FT& delta)
    {

  
      unsigned nb_atoms = SBL::Models::get_sample(p).get_point().dimension()/3 ;
    FT p_arr[3*nb_atoms];

    //the sample and its coordinates
    std::vector<FT> coords;
   
    //transform coords in appropriate format in order to perform uniform displace
    for ( unsigned i = 0; i < SBL::Models::get_sample(p).dimension();i++ ) p_arr[i] = SBL::Models::get_sample(p).cartesian(i);
    m_mc_toolbox.uniform_displace(delta, p_arr, nb_atoms);

    //reconvert to match constructor of point_d
    for ( unsigned i = 0; i < 3*nb_atoms;i++ ) coords.push_back(p_arr[i]) ;
    
    //create the sample
    EL_sample p_ext;
    SBL::Models::default_sample(p_ext);
    SBL::Models::make_sample(3*nb_atoms, coords.begin(), coords.end(), p_ext);
    return p_ext;
    }

    inline  EL_sample get_next_sample_moveset_g(const EL_sample& p, const FT& delta)
  {
    //  (*this->m_log)<<delta<<"of delta"<<std::endl;
    unsigned nb_atoms = SBL::Models::get_sample(p).get_point().dimension()/3 ;
    FT p_arr[3*nb_atoms];

    //the  coordinates of the p_ext
    std::vector<FT> coords;
   
    //transform coords in appropriate format in order to perform uniform displace
    for ( unsigned i = 0; i < SBL::Models::get_sample(p).dimension();i++ ) p_arr[i] = SBL::Models::get_sample(p).cartesian(i); 

    m_mc_toolbox.uniform_displace_on_sphere(delta, p_arr, nb_atoms);
    //reconvert to match constructor of point_d
    for ( unsigned i = 0; i < 3*nb_atoms;i++ ){ coords.push_back(p_arr[i]) ;// (*this->m_log)<<coords[i]<<" "<<qnear->cartesian(i) <<"&";
    }
    
    //create the sample
    EL_sample p_ext;
    SBL::Models::default_sample(p_ext);
    SBL::Models::make_sample(3*nb_atoms, coords.begin(), coords.end(), p_ext);
    return p_ext;
  }
  // EL_sample* get_next_sample_moveset_ipopt(EL_sample* qnear, EL_sample*  qrand, double delta)
  // {

  //   assert(qnear->get_point().dimension() == qrand->get_point().dimension() );
  
  //   unsigned nb_atoms = qrand->get_point().dimension()/3 ;
  //   double qnear_arr[3*nb_atoms];
  //   double qext_arr[3*nb_atoms];
  //   double* qsol_arr;

  //   //the sample and its coordinates
  //   EL_sample* qext ;
  //   std::vector<double> coords;
    
  //   //transform coords in appropriate format in order to perform uniform displace
  //   for ( unsigned i = 0; i < qnear->dimension();i++ ) {
  //     qnear_arr[i] = qnear->cartesian(i); 
  //     //initialization of q ext
  //     qext_arr[i]= qnear->cartesian(i); 
  //   }
    
  //   m_mc_toolbox.uniform_displace_on_sphere(delta, qext_arr, nb_atoms);
    
  //   Spherical_optimization_algo spherical_optimize;
    
  //   qsol_arr = spherical_optimize(delta, qnear_arr, qext_arr);

  //   if (qsol_arr != NULL) 

  //   //reconvert to match constructor of point_d
  //     for ( unsigned i = 0; i < 3*nb_atoms;i++ ){ coords.push_back(qsol_arr[i]); }
    
  //   else {
  //     for ( unsigned i = 0; i < 3*nb_atoms;i++ ) {
  // 	coords.push_back(qext_arr[i]);
  // 	nb_failed_optimizations++;
  //     }
  //   }
  //   //create the sample
  //   qext = new EL_sample(3*nb_atoms, coords.begin(), coords.end());
  //   generated_points.push_back(qext);

  //   // (*this->m_log)<<"DistanceFunction : "<<dist(qext, qnear)<<std::endl;
    
  //   return generated_points.back();
  // }

// EL_sample* get_quenched_sample(EL_sample* q)
//   {
  
//     unsigned nb_atoms = q->get_point().dimension()/3 ;
//     double q_arr[3*nb_atoms];
//     double* qsol_arr;

//     //the sample and its coordinates
//     EL_sample* q_quenched ;
//     std::vector<double> coords;
    
//     //transform coords in appropriate format in order to perform uniform displace
//     for ( unsigned i = 0; i < q->dimension();i++ ) {
//       q_arr[i] = q->cartesian(i); 
//     }
        
//     Unconstrained_optimization_algo quench;
    
//     qsol_arr = quench(q_arr);
    

//     if (qsol_arr != NULL) {

//     //reconvert to match constructor of point_d
//       for ( unsigned i = 0; i < 3*nb_atoms;i++ ){ coords.push_back(qsol_arr[i]); }
    
//     q_quenched = new EL_sample(3*nb_atoms, coords.begin(), coords.end());
//     // (*this->m_log) << "Size of generated pts vector: "<<generated_points.size()<<" "<<generated_points.capacity()<<std::endl;
//     generated_points.push_back(q_quenched);

//     return generated_points.back();
    
//     }

//     else return NULL;    
//   }


    //Serialization
      
  public:

  friend class access;

  template <class Archive>
  inline void serialize(Archive& ar, const unsigned BOOST_PFTO int version)
  {
    ar & boost::serialization::make_nvp("extend_mode", m_extend_mode);

  }
};



template <class ELSample, class DistanceFunction, class Quencher, class EnergyEvaluator>
class T_BH_sample_extender: public T_BLN_sample_extender<ELSample, DistanceFunction>{

public:

  typedef T_BLN_sample_extender<ELSample, DistanceFunction> Base;
  
  typedef DistanceFunction Distance;

  typedef typename Distance::FT  FT;
  
protected:

  std::vector<FT> m_displace_deltas;

  unsigned m_nb_fails_delta;

  unsigned m_nb_fails_delta_max;

  unsigned m_nb_quench_fails; 

  FT m_target_proba_min;

  Quencher m_quench;

  CGAL::Timer m_timer;

  FT  m_epsilon;

  FT  m_tau_Dmf;

  unsigned m_nb_attempts;

  unsigned m_interval_check_stepsize;

  bool    m_verbose;

  std::ostream* m_log;


public:

  inline T_BH_sample_extender(void)
    : m_nb_fails_delta(0),
      m_nb_fails_delta_max(10),
      m_nb_quench_fails(0), 
      m_target_proba_min(0.8),
      m_epsilon(1e-3),
      m_tau_Dmf(0.95),
      m_nb_attempts(0),
      m_interval_check_stepsize(30)
  {
    m_timer.reset();    

    }

  inline void set_log(unsigned verbose, std::ostream& log)
  {
    m_verbose = verbose;
    m_log = &log;
  }
  inline void set_epsilon(const FT& epsilon)
  {
    m_epsilon = epsilon; 
  }

  inline void set_tau_Dmf(const FT& d)
  {
    m_tau_Dmf = d; 
  }

  inline void set_nb_fails_delta_max(unsigned i)
  {
    m_nb_fails_delta_max = i;
  }

  inline ELSample operator()(const ELSample& p){

    std::pair<bool, ELSample> quenched_q; 
    quenched_q.first = false;
    // unsigned i = 0;
    while(!quenched_q.first)
      {
	// (*this->m_log)<< "Displace delta" <<Base::m_displace_delta<<std::endl;
	//unsigned nb_atoms = SBL::Models::get_sample(p).get_point().dimension()/3 ;
	//	(*this->m_log)<<"rmsd at distance : "<<nb_atoms_norm*Base::m_displace_delta<<std::endl;
	ELSample q = Base::get_next_sample_moveset_a(p,Base::m_displace_delta);
	//	ELSample q2 = Base::get_next_sample_moveset_g(p,Base::m_displace_delta);

	EnergyEvaluator eval_energy;
	//	FT energy_q = eval_energy(q.second);

	m_nb_attempts++;

	//	(*this->m_log) << "try to quench with: " << Base::m_displace_delta  << std::endl;
	m_timer.start();
	quenched_q = m_quench(q);
	m_timer.stop();

	//	(*this->m_log)<<"Distance: p, q"<<(*Base::m_dist)(p, q)<< (*Base::m_dist)(p, q)/nb_atoms_norm <<std::endl;
	if(!quenched_q.first)
	  {
	    //(*this->m_log) << "bad quench" << std::endl;
	    m_nb_quench_fails++;
	  }
	//	else if ((*Base::m_dist)(p,quenched_q.second)< m_epsilon)
	else{
	  FT energy_q = eval_energy(SBL::Models::get_sample(quenched_q.second));

	  if (std::abs(SBL::Models::get_sample(p).get_height()- energy_q) < m_epsilon)
	  {
	    m_nb_fails_delta++;
	    //   (*this->m_log) << "same point: " << Base::m_displace_delta << std::endl;
	    if (m_nb_attempts % m_interval_check_stepsize == 0)
	      adjust_delta();
	    quenched_q.first = false;
	  }
	}
      }

      //Base::m_displace_delta /= m_tau_Dmf;
    return quenched_q.second;
  }
  //Serialization
  inline void adjust_delta(){
    // (*this->m_log)<<"nb fails /attempts"<< (double) m_nb_fails_delta/ (double) m_nb_attempts<<std::endl;
    
    FT proba = 1. - (double) m_nb_fails_delta / (double) m_nb_attempts;
    if (proba < m_target_proba_min)
      Base::m_displace_delta /= m_tau_Dmf;
    else Base::m_displace_delta *= m_tau_Dmf;
    //	(*this->m_log) << "proba vs target_proba_min: " << proba << " " << m_target_proba_min << std::endl; 
    //	(*this->m_log) << "adjust delta: " << Base::m_displace_delta << std::endl;  

    m_displace_deltas.push_back(Base::m_displace_delta);

    
  }
  public:

  friend class access;

  template <class Archive>
  inline void serialize(Archive& ar, const unsigned BOOST_PFTO int version)
  {  
    ar & boost::serialization::make_nvp("base", boost::serialization::base_object<Base>(*this));
    double time = m_timer.time();
    ar & boost::serialization::make_nvp("quenched_time", time);   
    ar & boost::serialization::make_nvp("deltas", m_displace_deltas);

    
  }

};



template <class ELSample, class DistanceFunction, class Quencher, class EnergyEvaluator>
class T_Adaptative_stepsize_sample_extender: public T_BLN_sample_extender<ELSample, DistanceFunction>{

public:

  typedef T_BLN_sample_extender<ELSample, DistanceFunction> Base;
  
  typedef DistanceFunction Distance;

  typedef typename Distance::FT  FT;
  
protected:

  unsigned m_nb_fails_delta;

  unsigned m_nb_fails_delta_max;

  unsigned m_nb_quench_fails; 

  FT m_target_proba_min;

  Quencher m_quench;

  CGAL::Timer m_timer;

  FT  m_epsilon;

  FT  m_tau_Dmf;

  unsigned m_nb_attempts;

  unsigned m_interval_check_stepsize;

  bool    m_verbose;

  std::ostream* m_log;

  std::vector<FT> m_displace_deltas;

  bool m_reinit_params; 
public:

  inline T_Adaptative_stepsize_sample_extender(void)
    : m_nb_fails_delta(0),
      m_nb_fails_delta_max(10),
      m_nb_quench_fails(0), 
      m_target_proba_min(0.8),
      m_epsilon(1e-3),
      m_tau_Dmf(0.95),
      m_nb_attempts(0),
      m_interval_check_stepsize(30),
      m_reinit_params(false)
  {
    m_timer.reset();
  }

  inline void set_log(unsigned verbose, std::ostream& log)
  {
    m_verbose = verbose;
    m_log = &log;
  }

  inline void set_tau_Dmf(const FT& d)
  {
    m_tau_Dmf = d; 
  }
  inline void set_epsilon(const FT& epsilon)
  {
    m_epsilon = epsilon; 
  }
  inline void set_nb_fails_delta_max(unsigned i)
  {
    m_nb_fails_delta_max = i;
  }
  inline void set_delta(const FT& delta)
  {
    m_displace_deltas.clear();
    m_displace_deltas.push_back(delta); 
    Base::set_delta(delta);
  }

  

  inline void reinitialize_parameters(bool trrt_or_bh){

    m_reinit_params = trrt_or_bh;
    m_displace_deltas.push_back(Base::m_displace_delta);

    //  Base::m_displace_delta = 
    //Base::m_displace_delta = *(m_displace_deltas.begin());  
    //std::cout<<"Delta reinitialized"<<Base::m_displace_delta
    //	     <<std::endl;
    
  }  
  inline void reinitialize_parameters(unsigned i){
    Base::m_displace_delta = m_displace_deltas[i];  
    //std::cout<<"Delta reinitialized"<<Base::m_displace_delta
    //	     <<std::endl;
    
  }

  inline ELSample operator()(const ELSample& p){

    std::pair<bool, ELSample> quenched_q; 
    quenched_q.first = false;
    // unsigned i = 0;
    ELSample q;
    if(m_reinit_params){
      int i = SBL::Models::get_sample(p).get_secondary_index();
      assert(i >= 0);
      std::cout<<"Sample extended: "<<i<<" "<<Base::m_displace_delta<<std::endl;
      std::cout<<"Sample extended 2: "<<m_displace_deltas.size()<<" "<<std::endl;
      Base::m_displace_delta = m_displace_deltas[i];
      
    }


    while(!quenched_q.first)
      {
	//	(*this->m_log)<< "Displace delta" <<Base::m_displace_delta<<std::endl;
	//	double nb_atoms = SBL::Models::get_sample(p).get_point().dimension()/3 ;
	// double nb_atoms_norm = sqrt(nb_atoms);
	q = Base::operator()(p);

	EnergyEvaluator eval_energy;

	m_nb_attempts++;

	m_timer.start();
	quenched_q = m_quench(q);
	m_timer.stop();

	// (*this->m_log)<<"Distance: p, q"<<(*Base::m_dist)(p, q)<<" "<< (*Base::m_dist)(p, q)/nb_atoms_norm <<std::endl;
	if(!quenched_q.first)
	  {
	    m_nb_quench_fails++;
	  }
	else{
	  FT energy_q = eval_energy(SBL::Models::get_sample(quenched_q.second));

	  if (std::abs(SBL::Models::get_sample(p).get_height()- energy_q) < m_epsilon)
	  {
	    m_nb_fails_delta++;
	    //   (*this->m_log) << "same point: " << Base::m_displace_delta << std::endl;
	    if (m_nb_attempts % m_interval_check_stepsize == 0)
	      adjust_delta();
	    quenched_q.first = false;
	  }
	}
      }

    std::cout << "end while !" << std::endl;
    return quenched_q.second;

    // return q;
  }
  //Serialization
  inline void adjust_delta(){
    
    // (*this->m_log)<<"nb fails /attempts"<< (double) m_nb_fails_delta/ (double) m_nb_attempts<<std::endl;
    
    FT proba = 1. - (double) m_nb_fails_delta / (double) m_nb_attempts;
    if (proba < m_target_proba_min)
      Base::m_displace_delta /= m_tau_Dmf;
    else Base::m_displace_delta *= m_tau_Dmf;
    //	(*this->m_log) << "proba vs target_proba_min: " << proba << " " << m_target_proba_min << std::endl; 
    //	(*this->m_log) << "adjust delta: " << Base::m_displace_delta << std::endl;
    // m_displace_deltas.push_back(Base::m_displace_delta);
  }
  public:

  friend class access;

  template <class Archive>
  inline void serialize(Archive& ar, const unsigned BOOST_PFTO int version)
  {  
    ar & boost::serialization::make_nvp("base", boost::serialization::base_object<Base>(*this));
    double time = m_timer.time();
    ar & boost::serialization::make_nvp("quenched_time", time);

    ar & boost::serialization::make_nvp("deltas", m_displace_deltas);
  }

};


// template <class ELSample, class DistanceFunction, class Quencher>
// class T_BH_RRT_sample_extender: public T_BLN_sample_extender<ELSample, DistanceFunction>{

// public:

//   typedef T_BLN_sample_extender<ELSample, DistanceFunction> Base;
  
//   typedef DistanceFunction Distance;

  
// protected:

//   unsigned m_nb_fails_delta;

//   unsigned m_nb_fails_delta_max;

//   unsigned m_nb_quench_fails; 

//   Quencher m_quench;

//   double  m_epsilon;

//   double  m_tau_Dmf;

//   unsigned m_nb_switch_trrt;

//   unsigned m_nb_extend;

// public:

//   inline T_BH_RRT_sample_extender(void)
//     : m_nb_fails_delta(0),
//       m_nb_fails_delta_max(10),
//       m_nb_quench_fails(0), 
//       m_epsilon(1e-2),
//       m_tau_Dmf(1.01),
//       m_nb_switch_trrt(30),
//       m_nb_extend(0)
//   {
//   }

//   inline void set_tau_Dmf(double d)
//   {
//     m_tau_Dmf = d; 
//   }

//   inline void set_nb_fails_delta_max(unsigned i)
//   {
//     m_nb_fails_delta_max = i;
//   }

//   inline ELSample operator()(ELSample& p){

//     std::pair<bool, ELSample> quenched_q(false, ELSample());

//     if (m_nb_extend == m_nb_switch_trrt)
//       return Base::operator()(p);
    
//     unsigned i = 0;
//     while(!quenched_q.first)
//       {
// 	ELSample q = Base::get_next_sample_moveset_g(p, Base::m_displace_delta);
// 		(*this->m_log) << "try to quench with: " << Base::m_displace_delta  << std::endl;
// 	quenched_q = m_quench(q);
// 	(*this->m_log)<< (*Base::m_dist)(p, quenched_q.second) <<std::endl;
// 	if(!quenched_q.first)
// 	  {
// 	       (*this->m_log) << "bad quench" << std::endl;
// 	    m_nb_quench_fails++;
// 	  }
// 	else if((*Base::m_dist)(p, quenched_q.second) < m_epsilon)
// 	  {
// 	    m_nb_fails_delta++;
// 	    (*this->m_log) << "same point: " << m_tau_Dmf << std::endl;
// 	    if(m_nb_fails_delta >= m_nb_fails_delta_max)
// 	      {
// 		m_nb_fails_delta = 0;
// 		Base::m_displace_delta *= m_tau_Dmf;
// 	      }
// 	    quenched_q.first = false;
// 	  }
//       }
//     m_nb_extend++;
//     return quenched_q.second;
//   }
//   // Serialization
      
//   public:

//   friend class access;

//   template <class Archive>
//   inline void serialize(Archive& ar, const unsigned BOOST_PFTO int version)
//   {  
//     ar & boost::serialization::make_nvp("base", boost::serialization::base_object<Base>(*this));
//   }

// };


#endif
