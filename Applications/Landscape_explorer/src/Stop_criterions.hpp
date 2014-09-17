#ifndef _STOP_CRITERIONS_HPP_
#define _STOP_CRITERIONS_HPP_

#include <boost/format.hpp>
#include <boost/serialization/nvp.hpp>
#include "Energy_landscape_sample.hpp"

#include "boost/random.hpp"
#include "boost/generator_iterator.hpp"
#include <limits>

class Stop_criterion_nb_samples{

protected:
  unsigned int m_nb_samples;
  unsigned int m_current_nb_samples;
public:

  inline Stop_criterion_nb_samples(void): m_current_nb_samples(0){}
  inline ~Stop_criterion_nb_samples(void){}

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
