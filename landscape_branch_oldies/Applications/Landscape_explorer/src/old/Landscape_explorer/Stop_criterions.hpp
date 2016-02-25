#ifndef _STOP_CRITERIONS_HPP_
#define _STOP_CRITERIONS_HPP_

#include <boost/format.hpp>
#include <boost/serialization/nvp.hpp>
#include <SBL/Models/Sample_manipulators.hpp>

#include <boost/random.hpp>
#include <boost/generator_iterator.hpp>
#include <limits>

class Never_stop_criterion{

public:

private:
  bool          m_verbose;
  std::ostream* m_log;

public:

  inline void set_log(unsigned verbose, std::ostream& log){m_verbose = verbose; m_log = &log;}

  inline bool operator ()(){return false;}
  inline void set_options(boost::program_options::options_description& options)const{}
  inline bool check_options(std::string& message)const{return true;}
  inline std::string get_name(void)const{return "none";}
  inline void set_nb_samples(unsigned int nb_samples){}
  template <class LandscapeRep>
  inline void update(LandscapeRep& landscape){}
  inline void force_stop(){}
  friend class access;
  template <class Archive>
  inline void serialize(Archive& ar, const unsigned BOOST_PFTO int version){}
}; 

template <class StopCriterion1, 
	  class StopCriterion2,
	  class StopCriterion3 = Never_stop_criterion,
	  class StopCriterion4 = Never_stop_criterion,
	  class StopCriterion5 = Never_stop_criterion>
class T_Multitple_stop_criteria
{

public:
  typedef T_Multitple_stop_criteria<StopCriterion1, StopCriterion2, StopCriterion3, StopCriterion4, StopCriterion5> Self;
private:

  StopCriterion1                              m_criterion_1;
  StopCriterion2                              m_criterion_2;
  StopCriterion3                              m_criterion_3;
  StopCriterion4                              m_criterion_4;
  StopCriterion5                              m_criterion_5;

  static unsigned                             s_criterion_number;
  unsigned                                    m_number_of_criteria;

public:

  inline T_Multitple_stop_criteria(void)
    : m_number_of_criteria(0)      
  {
    if(this->m_criterion_1.get_name().compare("none") != 0)
      {
	this->m_number_of_criteria++;
      }
    if(this->m_criterion_2.get_name().compare("none") != 0)
      {
	this->m_number_of_criteria++;
      }
    if(this->m_criterion_3.get_name().compare("none") != 0)
      {
	this->m_number_of_criteria++;
      }
    if(this->m_criterion_4.get_name().compare("none") != 0)
      {
	this->m_number_of_criteria++;
      }
    if(this->m_criterion_5.get_name().compare("none") != 0)
      {
	this->m_number_of_criteria++;
      }
  }

  inline void set_options(boost::program_options::options_description& options)const
  {
    std::string option_names = "Number of the stop criterion:\n";
    if(this->m_criterion_1.get_name().compare("none") != 0)
      {
	option_names += "1: " + this->m_criterion_1.get_name() + " (default)\n";
      }
    if(this->m_criterion_2.get_name().compare("none") != 0)
      {
	option_names += "2: " + this->m_criterion_2.get_name() + "\n";
      }
    if(this->m_criterion_3.get_name().compare("none") != 0)
      {
	option_names += "3: " + this->m_criterion_3.get_name() + "\n";
      }
    if(this->m_criterion_4.get_name().compare("none") != 0)
      {
	option_names += "4: " + this->m_criterion_4.get_name() + "\n";
      }
    if(this->m_criterion_5.get_name().compare("none") != 0)
      {
	option_names += "5: " + this->m_criterion_5.get_name() + "\n";
      }
    options.add_options()
      ("criterion-number", boost::program_options::value<unsigned>(&Self::s_criterion_number)->default_value(1), option_names.c_str());
    this->m_criterion_1.set_options(options);
    this->m_criterion_2.set_options(options);
    this->m_criterion_3.set_options(options);
    this->m_criterion_4.set_options(options);
    this->m_criterion_5.set_options(options);
  }

  inline bool check_options(std::string& message)const
  {
    switch(Self::s_criterion_number)
      {
      case 1 : return this->m_criterion_1.check_options(message);
      case 2 : return this->m_criterion_2.check_options(message);
      case 3 : return this->m_criterion_3.check_options(message);
      case 4 : return this->m_criterion_4.check_options(message);
      case 5 : return this->m_criterion_5.check_options(message);
      default: message = "Criterion number should in between 1 and 5 included";
      }

    return false;
  }


  inline void set_log(unsigned verbose, std::ostream& log)
  {
    this->m_criterion_1.set_log(verbose, log);
    this->m_criterion_2.set_log(verbose, log);
    this->m_criterion_3.set_log(verbose, log);
    this->m_criterion_4.set_log(verbose, log);
    this->m_criterion_5.set_log(verbose, log);
  }

  
  inline bool operator()()
  {
    assert(Self::s_criterion_number > 0 && Self::s_criterion_number <= this->m_number_of_criteria);
    switch(Self::s_criterion_number)
      {
      case 1: return this->m_criterion_1();
      case 2: return this->m_criterion_2();
      case 3: return this->m_criterion_3();
      case 4: return this->m_criterion_4();
      case 5: return this->m_criterion_5();
      default: assert(false);
      }
  }

  inline void set_nb_samples(unsigned int nb_samples){
    assert(Self::s_criterion_number > 0 && Self::s_criterion_number <= this->m_number_of_criteria);
    switch(Self::s_criterion_number)
      {
      case 1: this->m_criterion_1.set_nb_samples(nb_samples); break;
      case 2: this->m_criterion_2.set_nb_samples(nb_samples); break;
      case 3: this->m_criterion_3.set_nb_samples(nb_samples); break;
      case 4: this->m_criterion_4.set_nb_samples(nb_samples); break;
      case 5: this->m_criterion_5.set_nb_samples(nb_samples); break;
      default: assert(false);
      }
  }

  template <class LandscapeRep>
  inline void  update(LandscapeRep& landscape){
    assert(Self::s_criterion_number > 0 && Self::s_criterion_number <= this->m_number_of_criteria);
    switch(Self::s_criterion_number)
      {
      case 1: this->m_criterion_1.update(landscape); break;
      case 2: this->m_criterion_2.update(landscape); break;
      case 3: this->m_criterion_3.update(landscape); break;
      case 4: this->m_criterion_4.update(landscape); break;
      case 5: this->m_criterion_5.update(landscape); break;
      default: assert(false);
      }
  }

  inline void force_stop(){
    assert(Self::s_criterion_number > 0 && Self::s_criterion_number <= this->m_number_of_criteria);
    switch(Self::s_criterion_number)
      {
      case 1: this->m_criterion_1.force_stop(); break;
      case 2: this->m_criterion_2.force_stop(); break;
      case 3: this->m_criterion_3.force_stop(); break;
      case 4: this->m_criterion_4.force_stop(); break;
      case 5: this->m_criterion_5.force_stop(); break;
      default: assert(false);
      }
  }
  friend class access;
  template <class Archive>
  inline void serialize(Archive& ar, const unsigned BOOST_PFTO int version)
  {
    assert(Self::s_criterion_number > 0 && Self::s_criterion_number <= this->m_number_of_criteria);
    switch(Self::s_criterion_number)
      {
      case 1: boost::serialization::serialize(ar, this->m_criterion_1, version); break;
      case 2: boost::serialization::serialize(ar, this->m_criterion_2, version); break;
      case 3: boost::serialization::serialize(ar, this->m_criterion_3, version); break;
      case 4: boost::serialization::serialize(ar, this->m_criterion_4, version); break;
      case 5: boost::serialization::serialize(ar, this->m_criterion_5, version); break;
      default: assert(false);
      }
  }

};


template <class StopCriterion1, 
	  class StopCriterion2,
	  class StopCriterion3,
	  class StopCriterion4,
	  class StopCriterion5>
unsigned T_Multitple_stop_criteria<StopCriterion1, StopCriterion2, StopCriterion3, StopCriterion4, StopCriterion5>::s_criterion_number = 1;

//////////////////////////////////////////////////////////////////////



class Stop_criterion_nb_samples{

protected:
  unsigned int m_nb_samples;
  unsigned int m_current_nb_samples;
  bool          m_verbose;
  std::ostream* m_log;

public:

  inline Stop_criterion_nb_samples(void): m_current_nb_samples(0){}
  inline ~Stop_criterion_nb_samples(void){}

  inline void set_options(boost::program_options::options_description& options)const{}
  inline bool check_options(std::string& message)const{ return true;}

  inline void set_log(unsigned verbose, std::ostream& log){m_verbose = verbose; m_log = &log;}


  inline std::string get_name(void)const
  {
    return "Criterion with number of samples";
  }

  inline bool operator ()(){
    return (m_current_nb_samples >= m_nb_samples);
    
  }
  inline void set_nb_samples(unsigned int nb_samples){
    m_nb_samples = nb_samples;
  }
  template <class LandscapeRep>
  inline void update(LandscapeRep& landscape){
    m_current_nb_samples = landscape.number_of_samples();
  }
  inline void force_stop(){
    (*this->m_log)<<"force stop"<<std::endl;
    m_nb_samples = m_current_nb_samples;
  }

    //Serialization
      
  public:

  friend class access;

  template <class Archive>
  inline void serialize(Archive& ar, const unsigned BOOST_PFTO int version)
  {
    ar & boost::serialization::make_nvp("nb_samples", m_nb_samples);

  }

};


template<class PointD, class ELSample>
class T_Stop_criterion_with_check_points{

public:
  typedef T_Stop_criterion_with_check_points<PointD, ELSample> Self;

private:
  typedef SBL::Models::T_Points_d_file_loader<PointD>  File_loader; 

 struct Energy_cmp{
  public:
    bool operator()(ELSample s, ELSample t){
      return SBL::Models::get_sample(s).get_height() - SBL::Models::get_sample(s).get_delta_height_threshold() >

	SBL::Models::get_sample(t).get_height() ;
      
    }
  };
  typedef std::set<ELSample, Energy_cmp>                 EL_sample_set_with_energy_cmp;

protected:

  static std::string                   s_check_point_file_name;
  bool                          m_is_initialized;

  EL_sample_set_with_energy_cmp m_check_points;

  unsigned int                  m_nb_samples;
  unsigned int                  m_nb_check_points;
  unsigned int                  m_current_nb_samples;

  bool          m_verbose;
  std::ostream* m_log;

public:

  inline T_Stop_criterion_with_check_points(void): 
    m_is_initialized(false),
    m_nb_samples(std::numeric_limits<unsigned>::max()),
    m_nb_check_points(0),
    m_current_nb_samples(0)
  {
  }

  inline ~T_Stop_criterion_with_check_points(void)
  {
  }

  inline void set_log(unsigned verbose, std::ostream& log){m_verbose = verbose; m_log = &log;}

  inline void set_options(boost::program_options::options_description& options)const
  {
    options.add_options()
      ("multi-check-point", boost::program_options::value<std::string>(&Self::s_check_point_file_name), 
       "Stop the algo when the check points basins have been visited");
  }

  inline bool check_options(std::string& message)const
  {
    std::ostringstream oss;
    oss << "Error: ";
    std::ifstream in(Self::s_check_point_file_name.c_str());
    if(!in.is_open())
      {
	oss << "Cannot open " << Self::s_check_point_file_name << " .";
	message = oss.str();
	return false;
      }
    in.close();
    return true;
  }

  inline std::string get_name(void)const
  {
    return "Criterion with check points";
  }

  inline bool operator()()
  {
    assert(this->m_is_initialized);
    return m_nb_check_points == 0 || m_nb_samples == m_current_nb_samples;
  }

  inline void set_nb_samples(unsigned int nb_samples)
  {
    m_nb_samples = nb_samples;
  }

  template <class LandscapeExplorer>
    inline void update(LandscapeExplorer& landscape)
  {
    if(!this->m_is_initialized)
      this->load_check_points(landscape);

    typename EL_sample_set_with_energy_cmp::iterator it = this->m_check_points.find(landscape.get_last_sample());
    //  (*this->m_log)<<landscape.get_energy(landscape.get_last_sample())<<std::endl;


    
    if (it != this->m_check_points.end())
      {
	m_nb_check_points--;
	(*this->m_log) << "UPDATE: removing one check point, " << m_nb_check_points << " remaining check point(s)." << std::endl;
	this->m_check_points.erase(it);
      }
    m_current_nb_samples++;
  }

  inline void force_stop()
  {
    m_nb_samples = m_current_nb_samples;
  }

  //Internal Method: loading the check points

  private:

  template <class LandscapeExplorer>
  inline void load_check_points(LandscapeExplorer& landscape)
  {
    File_loader file_loader;
    file_loader.get_file_names().push_back(Self::s_check_point_file_name.c_str());
    file_loader.load();
  
    for(unsigned i = 0; i < file_loader.get_data().size(); i++)
      {
	ELSample p;
	SBL::Models::default_sample(p);
	SBL::Models::make_sample(file_loader.get_data()[i].dimension(),
				 file_loader.get_data()[i].cartesian_begin(),
				 file_loader.get_data()[i].cartesian_end(), p);
	
	(*this->m_log)<<"Loading check point: "<<std::endl;
	landscape.set_energy(p);
	this->m_check_points.insert(p);
      }

    this->m_nb_check_points = this->m_check_points.size();
    this->m_is_initialized = true;

  }

  //Serialization
      
public:

  friend class access;

  template <class Archive>
  inline void serialize(Archive& ar, const unsigned BOOST_PFTO int version)
  {
    ar & boost::serialization::make_nvp("nb_samples", m_nb_samples);

  }

}; 

template<class PointD, class ELSample>
std::string T_Stop_criterion_with_check_points<PointD, ELSample>::s_check_point_file_name = "";

template<class PointD, class ELSample, class Quencher>
class T_Stop_criterion_with_check_points_with_quench{

public:
  typedef T_Stop_criterion_with_check_points_with_quench<PointD, ELSample, Quencher> Self;

private:
  typedef SBL::Models::T_Points_d_file_loader<PointD>  File_loader; 

 struct Energy_cmp{
  public:
    bool operator()(ELSample s, ELSample t){
      return SBL::Models::get_sample(s).get_height() - SBL::Models::get_sample(s).get_delta_height_threshold() >

	SBL::Models::get_sample(t).get_height() ;
      
    }
  };
  typedef std::set<ELSample, Energy_cmp>                 EL_sample_set_with_energy_cmp;

protected:

  static std::string                   s_check_point_file_name;
  bool                          m_is_initialized;

  EL_sample_set_with_energy_cmp m_check_points;

  unsigned int                  m_nb_samples;
  unsigned int                  m_nb_check_points;
  unsigned int                  m_current_nb_samples;
  Quencher quench;

  bool          m_verbose;
  std::ostream* m_log;

public:

  inline T_Stop_criterion_with_check_points_with_quench(void): 
    m_is_initialized(false),
    m_nb_samples(std::numeric_limits<unsigned>::max()),
    m_nb_check_points(0),
    m_current_nb_samples(0)
  {
  }

  inline ~T_Stop_criterion_with_check_points_with_quench(void)
  {
  }

  inline void set_log(unsigned verbose, std::ostream& log){m_verbose = verbose; m_log = &log;}

  inline void set_options(boost::program_options::options_description& options)const
  {
    options.add_options()
      ("multi-check-point", boost::program_options::value<std::string>(&Self::s_check_point_file_name), 
       "Stop the algo when the check points basins have been visited");
  }

  inline bool check_options(std::string& message)const
  {
    std::ostringstream oss;
    oss << "Error: ";
    std::ifstream in(Self::s_check_point_file_name.c_str());
    if(!in.is_open())
      {
	oss << "Cannot open " << Self::s_check_point_file_name << " .";
	message = oss.str();
	return false;
      }
    in.close();
    return true;
  }

  inline std::string get_name(void)const
  {
    return "Criterion with check points";
  }

  inline bool operator()()
  {
    if(!this->m_is_initialized){
       return false;
    }

    return m_nb_check_points == 0 || m_nb_samples == m_current_nb_samples;
  }

  inline void set_nb_samples(unsigned int nb_samples)
  {
    m_nb_samples = nb_samples;
  }

  template <class LandscapeRep>
    inline void update(LandscapeRep& landscape)
  {
    if(!this->m_is_initialized){

      this->load_check_points(landscape);
      (*this->m_log)<<"Stop criterion with checkpoints; nb checkpoints: "<< m_nb_check_points<<std::endl;
      m_is_initialized = true;

    }
      
    std::pair<bool, ELSample> p_quenched = quench(landscape.get_last_sample());
    //  (*this->m_log)<<"quench succes"<<p_quenched.first<<std::endl;
    if (p_quenched.first ){
      landscape.set_energy(p_quenched.second);
      //    (*this->m_log)<<"quench energy "<<landscape.get_energy(p_quenched.second)<<std::endl;

    typename EL_sample_set_with_energy_cmp::iterator it = this->m_check_points.find(p_quenched.second);

    //  (*this->m_log)<<landscape.get_energy(p_quenched.second)<<std::endl;


    
    if (it != this->m_check_points.end())
      {
	m_nb_check_points--;
	(*this->m_log) << "UPDATE: removing one check point, " << m_nb_check_points << " remaining check point(s)." << std::endl;
	this->m_check_points.erase(it);
      }

    }
    m_current_nb_samples++;
  }

  inline void force_stop()
  {
    m_nb_samples = m_current_nb_samples;
  }

  //Internal Method: loading the check points

  private:
  template <class LandscapRep>
  inline void load_check_points(LandscapRep& landscape)
  {
    File_loader file_loader;
    (*this->m_log) << "LOADING" << std::endl;
    file_loader.get_file_names().push_back(Self::s_check_point_file_name.c_str());
    file_loader.load();
    (*this->m_log) << "LOADED" << std::endl;
    for(unsigned i = 0; i < file_loader.get_data().size(); i++)
      {
	ELSample p;
	SBL::Models::default_sample(p);
	SBL::Models::make_sample(file_loader.get_data()[i].dimension(),
				 file_loader.get_data()[i].cartesian_begin(),
				 file_loader.get_data()[i].cartesian_end(),
				 p);
	landscape.set_energy(p);
	(*this->m_log)<<"Loading check point: "<<std::endl;

	this->m_check_points.insert(p);
      }

    this->m_nb_check_points = this->m_check_points.size();
    this->m_is_initialized = true;

  }

  //Serialization
      
  public:

  friend class access;

  template <class Archive>
    inline void serialize(Archive& ar, const unsigned BOOST_PFTO int version)
  {
    ar & boost::serialization::make_nvp("nb_samples", m_nb_samples);

  }

};         

  template<class PointD, class ELSample, class Quencher>
  std::string T_Stop_criterion_with_check_points_with_quench<PointD, ELSample, Quencher>::s_check_point_file_name = "";

class Stop_connected_tree_criterion{
  
  protected:
  
  bool m_connected;
  unsigned int m_current_nb_samples;
  bool          m_verbose;
  std::ostream* m_log;

public:
    
  inline Stop_connected_tree_criterion(void): m_connected(false), m_current_nb_samples(0) {}
    inline ~Stop_connected_tree_criterion(void){}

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
    return "Criterion with connected tree";
  }

    inline bool operator ()(){
      return m_connected;
    
    }
  inline void set_nb_samples(unsigned int nb_samples){
    m_current_nb_samples = nb_samples;
  }
  template <class LandscapeExplorer>
  inline void update(LandscapeExplorer& landscape){
    m_connected = (landscape.nb_cc() == 1);
  }
  inline void force_stop(){
    m_connected = true;
    (*this->m_log)<<"Number of samples for which the tree is connected:"<< m_current_nb_samples<< std::endl;
  }
    //Serialization
      
  public:

  friend class access;

  template <class Archive>
  inline void serialize(Archive& ar, const unsigned BOOST_PFTO int version)
  {
    ar & boost::serialization::make_nvp("nb_samples", m_current_nb_samples);

  }

};


#endif
