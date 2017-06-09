#ifndef _SBL_MODELS_GEOMETRIC_CONFORMATION_VECTOR_TRAITS_HPP_
#define _SBL_MODELS_GEOMETRIC_CONFORMATION_VECTOR_TRAITS_HPP_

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
    template <class NumberType> class T_Conformation_as_vector;
    template <class NumberType> class T_Geometric_conformation_vector_traits;

    template <class NumberType>
    class T_Conformation_as_vector
    {


    public:

      typedef T_Conformation_as_vector<NumberType>         Self; 

      typedef NumberType                                    FT;

      typedef typename std::vector<FT>::const_iterator     Coordinates_iterator;       

    private:

      std::vector<FT> m_coordinates;

      unsigned        m_index;

      static unsigned s_count;

    public:

      inline T_Conformation_as_vector(void);

      inline T_Conformation_as_vector(const std::vector<FT>& other);

      template <class InputIterator>
      inline T_Conformation_as_vector(unsigned dim, InputIterator begin, InputIterator end);

    public:

      const std::vector<FT>& get_point(void)const
      {
	return this->m_coordinates;
      }

      std::vector<FT>& get_point(void)
      {
	return this->m_coordinates;
      }
      
      std::size_t dimension(void)const
      {
	return this->get_point().size();
      }
      
      const FT& operator[](std::size_t i)const
      {
	return this->get_point()[i];
      }
      
      FT& operator[](std::size_t i)
      {
	return this->get_point()[i];
      }

      Coordinates_iterator cartesian_begin(void)const
      {
	return this->get_point().begin();
      }

      Coordinates_iterator cartesian_end(void)const
      {
	return this->get_point().end();
      }
      
      friend std::istream& operator>>(std::istream& in, Self& other)
      {
	std::size_t dim;
	in >> dim;
	other.get_point().reserve(dim);
	other.get_point().resize(dim);
	for(std::size_t i = 0; i < dim; i++)
	  in >> other.get_point()[i];
	return in;
      }
      
      friend std::ostream& operator<<(std::ostream& out, const Self& other)
      {
	out << other.dimension();
	for(std::size_t i = 0; i < other.dimension(); i++)
	  out << other.get_point()[i];
	return out;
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
	Self v;
	v.m_coordinates.reserve(this->dimension());
	v.m_coordinates.resize(this->dimension(), 0);
	for(std::size_t i = 0; i < this->dimension(); i++)
	  v[i] = Self::operator()(i) - other[i];
	return v;
      }

      Self operator+(const Self& other)const
      {
	assert(this->dimension() == other.dimension());
	Self v;
	v.m_coordinates.reserve(this->dimension());
	v.m_coordinates.resize(this->dimension(), 0);
	for(std::size_t i = 0; i < this->dimension(); i++)
	  v[i] = Self::operator()(i) + other[i];
	return v;
      }


      Self operator/(const FT& b)const
      {
	assert(b != 0);
	Self v;
	v.m_coordinates.reserve(this->dimension());
	v.m_coordinates.resize(this->dimension(), 0);
	for(std::size_t i = 0; i < this->dimension(); i++)
	  v[i] = Self::operator()(i)/b;
	return v;
      }

    };//end class T_Conformation_as_vector

    template <class NumberType = double>
    class T_Geometric_conformation_vector_traits
    {

    public:

      typedef T_Geometric_conformation_vector_traits<NumberType>  Self;

      typedef NumberType                                   FT;

      typedef CGAL::Cartesian_d<FT>                        Geometric_kernel;

      typedef T_Conformation_as_vector<FT>                Conformation;

    };//end class T_Geometric_conformation_vector_traitsx

    //Implementation

    template <class NumberType>
    unsigned T_Conformation_as_vector<NumberType>::s_count = 0;

    template <class NumberType>
    T_Conformation_as_vector<NumberType>::
    T_Conformation_as_vector(void)
    {
    }

    template <class NumberType>
    T_Conformation_as_vector<NumberType>::
    T_Conformation_as_vector(const std::vector<FT>& other)
      : m_coordinates(other)
    {
    }

    template <class NumberType>
    template <class InputIterator>
    T_Conformation_as_vector<NumberType>::
    T_Conformation_as_vector(unsigned dim, InputIterator begin, InputIterator end)
      : m_coordinates(begin, end),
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
    inline void save(Archive& ar, const SBL::Models::T_Conformation_as_vector<NumberType>& p, typename boost::serialization::version_type flags)
    {
      if(!SBL::IO::is_main_archive(ar))
      	{
      	  std::list<double> coords(p.get_point().begin(), p.get_point.end());
      	  ar & boost::serialization::make_nvp("coordinates", coords);
      	}
    }

    template <class Archive, class NumberType>
    inline void load(Archive& ar,  SBL::Models::T_Conformation_as_vector<NumberType>& p, typename boost::serialization::version_type flags)
    {
      if(!SBL::IO::is_main_archive(ar))
      	{
      	  std::list<double> coords;
      	  ar & boost::serialization::make_nvp("coordinates", coords);
      	  p =  SBL::Models::T_Conformation_as_vector<NumberType>(coords.size(), coords.begin(), coords.end());
      	}
    }

    template<class Archive, class NumberType>
    inline void serialize(Archive& ar,  SBL::Models::T_Conformation_as_vector<NumberType>& p, typename boost::serialization::version_type flags)
    {
      split_free(ar, p, flags); 
    }

  }//end namespace serialization

}//end namespace boost

#endif
