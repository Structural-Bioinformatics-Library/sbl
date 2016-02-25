#ifndef _SERIALIZED_POINT_D_HPP_
#define _SERIALIZED_POINT_D_HPP_

#include <boost/format.hpp>
#include <boost/serialization/nvp.hpp>
#include <boost/serialization/split_member.hpp>

#include <boost/serialization/list.hpp>

#include <boost/archive/xml_iarchive.hpp>
#include <boost/archive/xml_oarchive.hpp>
#include <fstream>
#include <iostream>

template <class KernelD> 
class T_Serialized_point_d
{

  typedef typename KernelD::Point_d   Point_d_base;
  Point_d_base m_point;
  static int s_counter;
  int        m_index;
  int        m_secondary_index;

public:
  inline T_Serialized_point_d(void):m_point(), m_index(s_counter++),m_secondary_index(0){}
  template <class InputIterator>
  inline T_Serialized_point_d(unsigned d, InputIterator begin, InputIterator end):m_point(d, begin, end), m_index(s_counter++),m_secondary_index(0){}
  inline T_Serialized_point_d(const T_Serialized_point_d& p):m_point(p.m_point), m_index(p.m_index),m_secondary_index(p.m_secondary_index){}
  inline ~T_Serialized_point_d(void){}

  inline typename KernelD::FT cartesian(unsigned i)const
  {return (m_point)[i];}

  inline typename KernelD::FT operator[](unsigned i)const
  {return cartesian(i);}
  inline const Point_d_base& get_point()const{return m_point;}
  inline int get_index()const{return m_index;}
  inline void set_secondary_index(int i){m_secondary_index = i;}
  inline int get_secondary_index(void)const{return m_secondary_index;}
  inline unsigned dimension(void)const
  {return m_point.dimension() ;}

  friend inline std::ostream& operator<<(std::ostream& out, const T_Serialized_point_d& p)
  {out << p.m_point; return out;}
  
  friend inline bool operator<(const T_Serialized_point_d& p, const T_Serialized_point_d& q)
  {
    return p.m_index < q.m_index;
    // for(unsigned i = 0; i < p.dimension(); i++)
    //   if(p[i] < q[i])
    // 	return true;
    //   else
    // 	if(q[i] < p[i])
    // 	  return false;
    // return false;
  }
  
  friend class access;
      
  template<class Archive>
  void save(Archive& ar, const unsigned version)const
  {
    unsigned d = dimension();
    ar << boost::serialization::make_nvp("dimension", d);
    std::list<typename KernelD::FT> coords;
    for(unsigned i = 0; i < dimension(); i++)
      coords.push_back(cartesian(i));
    ar << boost::serialization::make_nvp("coordinates", coords);
    int n = m_index;
    ar << boost::serialization::make_nvp("index", n);
  }
      
  template<class Archive> 
  void load(Archive& ar, const unsigned version)
  {
    unsigned d;
    std::list<typename KernelD::FT> coords;
    ar >> boost::serialization::make_nvp("dimension", d);
    ar >> boost::serialization::make_nvp("coordinates", coords);
    m_point = Point_d_base(d, coords.begin(), coords.end());
    ar >> boost::serialization::make_nvp("index", m_index);
    if(s_counter < m_index)
      s_counter = m_index+1;
  }
            
  BOOST_SERIALIZATION_SPLIT_MEMBER();
};
template <class KernelD> int T_Serialized_point_d<KernelD>::s_counter = 0;

#endif
