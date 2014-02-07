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

public:
  T_Serialized_point_d(void):m_point(){}
  template <class InputIterator>
  T_Serialized_point_d(unsigned d, InputIterator begin, InputIterator end):m_point(d, begin, end){}
  T_Serialized_point_d(const T_Serialized_point_d& p):m_point(p.m_point){}
  ~T_Serialized_point_d(void){}

  typename KernelD::FT cartesian(unsigned i)const
  {return (m_point)[i];}

  typename KernelD::FT operator[](unsigned i)const
  {return cartesian(i);}
  const Point_d_base& get_point()const{return m_point;}
  unsigned dimension(void)const
  {return m_point.dimension() ;}

  friend std::ostream& operator<<(std::ostream& out, const T_Serialized_point_d& p)
  {out << p.m_point; return out;}
  
  friend bool operator<(const T_Serialized_point_d& p, const T_Serialized_point_d& q)
  {
    for(unsigned i = 0; i < p.dimension(); i++)
      if(p[i] < q[i])
	return true;
      else
	if(q[i] < p[i])
	  return false;
    return false;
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
  }
      
  template<class Archive> 
  void load(Archive& ar, const unsigned version)
  {
    unsigned d;
    std::list<typename KernelD::FT> coords;
    ar >> boost::serialization::make_nvp("dimension", d);
    ar >> boost::serialization::make_nvp("coordinates", coords);
    m_point = Point_d_base(d, coords.begin(), coords.end());
  }
            
  BOOST_SERIALIZATION_SPLIT_MEMBER();
};

#endif
