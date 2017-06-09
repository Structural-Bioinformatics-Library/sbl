#ifndef _SBL_MODELS_GEOMETRIC_CONFORMATION_TRAITS_HPP_
#define _SBL_MODELS_GEOMETRIC_CONFORMATION_TRAITS_HPP_

#ifndef _CGAL_CARTESIAN_D_H_
#define _CGAL_CARTESIAN_D_H_
#include <CGAL/Cartesian_d.h>
#endif

#ifndef _STL_IOSTREAM_H_
#define _STL_IOSTREAM_H_
#include <iostream>
#endif

#ifndef _STL_LIST_H_
#define _STL_LIST_H_
#include <list>
#endif

#ifndef _STL_FSTREAM_H_
#define _STL_FSTREAM_H_
#include <fstream>
#endif

#ifndef _SBL_IO_MULTIPLE_ARCHIVES_SERIALIZATION_XML_ARCHIVE_HPP_
#include <SBL/IO/Multiple_archives_serialization_xml_archive.hpp>
#endif

#ifndef _BOOST_SERIALIZATION_NVP_HPP_
#define _BOOST_SERIALIZATION_NVP_HPP_
#include <boost/serialization/nvp.hpp>
#endif

#ifndef _BOOST_SERIALIZATION_SPLIT_FREE_HPP_
#define _BOOST_SERIALIZATION_SPLIT_FREE_HPP_
#include <boost/serialization/split_free.hpp>
#endif

namespace SBL
{
  namespace Models
  {

    //List of classes
    template <class NumberType> class T_Conformation_as_point_d;
    template <class NumberType> class T_Geometric_conformation_traits;

    template <class NumberType>
    class T_Conformation_as_point_d : public CGAL::Cartesian_d<NumberType>::Point_d
    {


    public:

      typedef T_Conformation_as_point_d<NumberType>         Self; 

      typedef NumberType                                    FT;
      
      typedef typename CGAL::Cartesian_d<FT>::Point_d       Base;

    private:

      unsigned        m_index;

      static unsigned s_count;

    public:

      inline T_Conformation_as_point_d(void);

      inline T_Conformation_as_point_d(const Base& other);

      template <class InputIterator>
      inline T_Conformation_as_point_d(unsigned dim, InputIterator begin, InputIterator end);

    public:

      const Base& get_point(void)const
      {
	return *this;
      }

      bool operator<(const Self& other)const
      {
	return this->m_index < other.m_index;
      }

      bool operator!=(const Self& other)const
      {
	return this->m_index != other.m_index;
      }

      Self operator-(const Self& other)const
      {
	assert(this->dimension() == other.dimension());
	typename CGAL::Cartesian_d<FT>::Vector_d v = ((Base)*this - (Base)other);
	return Self(v.dimension(), v.cartesian_begin(), v.cartesian_end());
      }

      Self operator+(const Self& other)const
      {
	assert(this->dimension() == other.dimension());
	typename CGAL::Cartesian_d<FT>::Vector_d v = ((Base)*this - CGAL::ORIGIN) + ((Base)other - CGAL::ORIGIN);
	return Self(v.dimension(), v.cartesian_begin(), v.cartesian_end());
      }


      Self operator/(const FT& b)const
      {
	assert(this->dimension() == other.dimension());
	typename CGAL::Cartesian_d<FT>::Vector_d v = ((Base)*this - CGAL::ORIGIN)/b;
	return Self(v.dimension(), v.cartesian_begin(), v.cartesian_end());
      }


    };//end class T_Conformation_as_point_d

    template <class NumberType = double>
    class T_Geometric_conformation_traits
    {

    public:

      typedef T_Geometric_conformation_traits<NumberType>  Self;

      typedef NumberType                                   FT;

      typedef CGAL::Cartesian_d<FT>                        Geometric_kernel;

      typedef T_Conformation_as_point_d<FT>                Conformation;

    };//end class T_Geometric_conformation_traits

    //Implementation

    template <class NumberType>
    unsigned T_Conformation_as_point_d<NumberType>::s_count = 0;

    template <class NumberType>
    T_Conformation_as_point_d<NumberType>::
    T_Conformation_as_point_d(void)
      : Base()
    {
    }

    template <class NumberType>
    T_Conformation_as_point_d<NumberType>::
    T_Conformation_as_point_d(const Base& other)
      : Base(other)
    {
    }

    template <class NumberType>
    template <class InputIterator>
    T_Conformation_as_point_d<NumberType>::
    T_Conformation_as_point_d(unsigned dim, InputIterator begin, InputIterator end)
      : Base(dim, begin, end),
	m_index(s_count++)
    {
    }

  }//end namespace Models

}//end namespace SBL

namespace boost 
{

  namespace serialization
  {
    
    template <class Archive, class NumberType>
    inline void save(Archive& ar, const SBL::Models::T_Conformation_as_point_d<NumberType>& p, typename boost::serialization::version_type flags)
    {
      if(!SBL::IO::is_main_archive(ar))
      	{
      	  std::list<double> coords(p.cartesian_begin(), p.cartesian_end());
      	  ar & boost::serialization::make_nvp("coordinates", coords);
      	}
    }

    template <class Archive, class NumberType>
    inline void load(Archive& ar,  SBL::Models::T_Conformation_as_point_d<NumberType>& p, typename boost::serialization::version_type flags)
    {
      if(!SBL::IO::is_main_archive(ar))
      	{
      	  std::list<double> coords;
      	  ar & boost::serialization::make_nvp("coordinates", coords);
      	  p =  SBL::Models::T_Conformation_as_point_d<NumberType>(coords.size(), coords.begin(), coords.end());
      	}
    }

    template<class Archive, class NumberType>
    inline void serialize(Archive& ar,  SBL::Models::T_Conformation_as_point_d<NumberType>& p, typename boost::serialization::version_type flags)
    {
      split_free(ar, p, flags); 
    }

  }//end namespace serialization

}//end namespace boost

#endif
