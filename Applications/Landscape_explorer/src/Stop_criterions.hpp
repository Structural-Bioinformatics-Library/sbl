#ifndef _STOP_CRITERIONS_HPP_
#define _STOP_CRITERIONS_HPP_

#include <boost/format.hpp>
#include <boost/serialization/nvp.hpp>
#include "Energy_landscape_sample.hpp"

#include "boost/random.hpp"
#include "boost/generator_iterator.hpp"
#include <limits>

class Never_stop_criterion{

public:

  inline bool operator ()(){return false;}
  inline boost::program_options::options_description* get_options(void){return NULL;}
  inline std::string get_name(void)const{return "none";}
  inline void set_nb_check_points(unsigned int nb_check_points){}
  inline void set_nb_samples(unsigned int nb_samples){}
  inline void update(unsigned nb_samples){}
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

private:

  StopCriterion1                              m_criterion_1;
  StopCriterion2                              m_criterion_2;
  StopCriterion3                              m_criterion_3;
  StopCriterion4                              m_criterion_4;
  StopCriterion5                              m_criterion_5;

  unsigned                                    m_criterion_number;
  unsigned                                    m_number_of_criteria;

  boost::program_options::options_description m_options;

public:

  inline T_Multitple_stop_criteria(void)
    : m_criterion_number(1),
      m_number_of_criteria(0),
      m_options("Stop Criteria")      
  {
    std::string option_names = "Number of the stop criterion:\n";
    unsigned nb_criteria = 0;
    if(this->m_criterion_1.get_name().compare("none") != 0)
      {
	option_names += "1: " + this->m_criterion_1.get_name() + " (default)\n";
	this->m_number_of_criteria++;
      }
    if(this->m_criterion_2.get_name().compare("none") != 0)
      {
	option_names += "2: " + this->m_criterion_2.get_name() + "\n";
	this->m_number_of_criteria++;
      }
    if(this->m_criterion_3.get_name().compare("none") != 0)
      {
	option_names += "3: " + this->m_criterion_3.get_name() + "\n";
	this->m_number_of_criteria++;
      }
    if(this->m_criterion_4.get_name().compare("none") != 0)
      {
	option_names += "4: " + this->m_criterion_4.get_name() + "\n";
	this->m_number_of_criteria++;
      }
    if(this->m_criterion_5.get_name().compare("none") != 0)
      {
	option_names += "5: " + this->m_criterion_5.get_name() + "\n";
	this->m_number_of_criteria++;
      }
    this->m_options.add_options()
      ("criterion-number", boost::program_options::value<unsigned>(&this->m_criterion_number)->default_value(1), option_names.c_str());
  }

  inline boost::program_options::options_description* get_options(void)
  {
    return &this->m_options;
  }
  
  inline bool operator()()
  {
    assert(this->m_criterion_number > 0 && this->m_criterion_number <= this->m_number_of_criteria);
    switch(this->m_criterion_number)
      {
      case 1: return this->m_criterion_1();
      case 2: return this->m_criterion_2();
      case 3: return this->m_criterion_3();
      case 4: return this->m_criterion_4();
      case 5: return this->m_criterion_5();
      default: assert(false);
      }
  }

  inline void set_nb_check_points(unsigned int nb_check_points){
    assert(this->m_criterion_number > 0 && this->m_criterion_number <= this->m_number_of_criteria);
    switch(this->m_criterion_number)
      {
      case 1: return this->m_criterion_1.set_nb_check_points(nb_check_points);
      case 2: return this->m_criterion_2.set_nb_check_points(nb_check_points);
      case 3: return this->m_criterion_3.set_nb_check_points(nb_check_points);
      case 4: return this->m_criterion_4.set_nb_check_points(nb_check_points);
      case 5: return this->m_criterion_5.set_nb_check_points(nb_check_points);
      default: assert(false);
      }
  }
  inline void set_nb_samples(unsigned int nb_samples){
    assert(this->m_criterion_number > 0 && this->m_criterion_number <= this->m_number_of_criteria);
    switch(this->m_criterion_number)
      {
      case 1: this->m_criterion_1.set_nb_samples(nb_samples);
      case 2: this->m_criterion_2.set_nb_samples(nb_samples);
      case 3: this->m_criterion_3.set_nb_samples(nb_samples);
      case 4: this->m_criterion_4.set_nb_samples(nb_samples);
      case 5: this->m_criterion_5.set_nb_samples(nb_samples);
      default: assert(false);
      }
  }

  inline void  update(unsigned nb_samples){
    assert(this->m_criterion_number > 0 && this->m_criterion_number <= this->m_number_of_criteria);
    switch(this->m_criterion_number)
      {
      case 1: this->m_criterion_1.update(nb_samples);
      case 2: this->m_criterion_2.update(nb_samples);
      case 3: this->m_criterion_3.update(nb_samples);
      case 4: this->m_criterion_4.update(nb_samples);
      case 5: this->m_criterion_5.update(nb_samples);
      default: assert(false);
      }
  }

  inline void force_stop(){
    assert(this->m_criterion_number > 0 && this->m_criterion_number <= this->m_number_of_criteria);
    switch(this->m_criterion_number)
      {
      case 1: this->m_criterion_1.force_stop();
      case 2: this->m_criterion_2.force_stop();
      case 3: this->m_criterion_3.force_stop();
      case 4: this->m_criterion_4.force_stop();
      case 5: this->m_criterion_5.force_stop();
      default: assert(false);
      }
  }
  friend class access;
  template <class Archive>
  inline void serialize(Archive& ar, const unsigned BOOST_PFTO int version)
  {
    assert(this->m_criterion_number > 0 && this->m_criterion_number <= this->m_number_of_criteria);
    switch(this->m_criterion_number)
      {
      case 1: boost::serialization::serialize(ar, this->m_criterion_1, version);
      case 2: boost::serialization::serialize(ar, this->m_criterion_2, version);
      case 3: boost::serialization::serialize(ar, this->m_criterion_3, version);
      case 4: boost::serialization::serialize(ar, this->m_criterion_4, version);
      case 5: boost::serialization::serialize(ar, this->m_criterion_5, version);
      default: assert(false);
      }
  }

};

//////////////////////////////////////////////////////////////////////



class Stop_criterion_nb_samples{

protected:
  unsigned int m_nb_samples;
  unsigned int m_current_nb_samples;
public:

  inline Stop_criterion_nb_samples(void): m_current_nb_samples(0){}
  inline ~Stop_criterion_nb_samples(void){}

  inline boost::program_options::options_description* get_options(void)
  {
    return NULL;
  }
  

  inline std::string get_name(void)const
  {
    return "Criterion with number of samples";
  }

  inline bool operator ()(){
    return (m_current_nb_samples >= m_nb_samples);
    
  }
  inline void set_nb_check_points(unsigned int nb_check_points){
  }
  inline void set_nb_samples(unsigned int nb_samples){
    m_nb_samples = nb_samples;
  }
  inline void update(unsigned nb_samples){
    m_current_nb_samples = nb_samples;
  }
  inline void force_stop(){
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
class Stop_criterion_with_check_points{

protected:
  unsigned int m_nb_samples;
  unsigned int m_nb_check_points;
  unsigned int m_current_nb_samples;
public:

  inline Stop_criterion_with_check_points(void): m_current_nb_samples(0){}
  inline ~Stop_criterion_with_check_points(void){}

  inline boost::program_options::options_description* get_options(void)
  {
    return NULL;
  }
  

  inline std::string get_name(void)const
  {
    return "Criterion with check points";
  }

  inline bool operator ()(){
    return m_nb_check_points == 0 || m_nb_samples == m_current_nb_samples;
  }
  inline void set_nb_check_points(unsigned nb_check_points){
    m_nb_check_points = nb_check_points;
  }
  inline void set_nb_samples(unsigned int nb_samples){
    m_nb_samples = nb_samples;
  }
  inline void update(bool found){
    if (found)
      {
	m_nb_check_points--;
	std::cerr << "UPDATE: removing one check point, " << m_nb_check_points << " remaining check point(s)." << std::endl;
      }
    m_current_nb_samples++;
  }
  inline void force_stop(){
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


class Stop_connected_tree_criterion{
  
  protected:
  
  bool m_connected;
  unsigned int m_current_nb_samples;
public:
    
  inline Stop_connected_tree_criterion(void): m_current_nb_samples(0), m_connected(false){}
    inline ~Stop_connected_tree_criterion(void){}

  inline boost::program_options::options_description* get_options(void)
  {
    return NULL;
  }
  

  inline std::string get_name(void)const
  {
    return "Criterion with connected tree";
  }

    inline bool operator ()(){
      return m_connected;
    
    }
  inline void set_nb_check_points(unsigned int nb_check_points){
  }
  inline void set_nb_samples(unsigned int nb_samples){
    m_current_nb_samples = nb_samples;
  }
  inline void update(unsigned nb_samples){
    m_current_nb_samples = nb_samples;
  }
  inline void force_stop(){
    m_connected = true;
    std::cout<<"Number of samples for which the tree is connected:"<< m_current_nb_samples<< std::endl;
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
