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
  Point_d_base* m_point;

public:
  T_Serialized_point_d(void):m_point(NULL){}
  template <class InputIterator>
  T_Serialized_point_d(unsigned d, InputIterator begin, InputIterator end):m_point(new Point_d_base(d, begin, end)){}
  T_Serialized_point_d(const T_Serialized_point_d& p):m_point(new Point_d_base(p.dimension(), p.m_point->cartesian_begin(), p.m_point->cartesian_end())){}
  ~T_Serialized_point_d(void){if(m_point != NULL) delete m_point;}

  typename KernelD::FT cartesian(unsigned i)const
  {assert(m_point != NULL); return (*m_point)[i];}

  typename KernelD::FT operator[](unsigned i)const
  {return cartesian(i);}
  const Point_d_base& get_point()const{return *m_point;}
  unsigned dimension(void)const
  {assert(m_point != NULL); return m_point->dimension() ;}

  friend std::ostream& operator<<(std::ostream& out, const T_Serialized_point_d& p)
  {assert(p.m_point != NULL); out << *p.m_point; return out;}

  friend bool operator<(const T_Serialized_point_d& p, const T_Serialized_point_d& q)
  {assert(p.m_point != NULL);assert(q.m_point != NULL); 
    return p.m_point < q.m_point;}

  friend class access;
      
  template<class Archive>
  void save(Archive& ar, const unsigned version)const
  {
    assert(m_point != NULL);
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
    assert(m_point == NULL);
    unsigned d;
    std::list<typename KernelD::FT> coords;
    ar >> boost::serialization::make_nvp("dimension", d);
    ar >> boost::serialization::make_nvp("coordinates", coords);
    m_point = new Point_d_base(d, coords.begin(), coords.end());
  }
            
  BOOST_SERIALIZATION_SPLIT_MEMBER();
};

#endif
