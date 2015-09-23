#ifndef _SBL_MODELS_SAMPLE_AS_POINT_D_HPP_
#define _SBL_MODELS_SAMPLE_AS_POINT_D_HPP_

#ifndef _CGAL_CARTESIAN_D_H_
#define _CGAL_CARTESIAN_D_H_
#include <CGAL/Cartesian_d.h>
#endif

#ifndef _SBL_IO_MULTIPLE_ARCHIVES_SERIALIZATION_XML_ARCHIVE_HPP_
#include <SBL/IO/Multiple_archives_serialization_xml_archive.hpp>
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
    template <class NumberType> class T_Sample_as_point_d;

    template <class NumberType = double>
    class T_Sample_as_point_d : public CGAL::Cartesian_d<NumberType>::Point_d
    {


    public:

      typedef T_Sample_as_point_d<NumberType>               Self; 

      typedef NumberType                                    FT;
      
      typedef typename CGAL::Cartesian_d<FT>::Point_d       Base;

      typedef CGAL::Cartesian_d<FT>                         Kernel;

    private:

      unsigned        m_index;

      static unsigned s_count;

    public:

      inline T_Sample_as_point_d(void);

      inline T_Sample_as_point_d(const Base& other);

      template <class InputIterator>
      inline T_Sample_as_point_d(unsigned dim, InputIterator begin, InputIterator end);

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

    };//end class T_Sample_as_point_d

    //Implementation

    template <class NumberType>
    unsigned T_Sample_as_point_d<NumberType>::s_count = 0;

    template <class NumberType>
    T_Sample_as_point_d<NumberType>::
    T_Sample_as_point_d(void)
      : Base()
    {
    }

    template <class NumberType>
    T_Sample_as_point_d<NumberType>::
    T_Sample_as_point_d(const Base& other)
      : Base(other)
    {
    }

    template <class NumberType>
    template <class InputIterator>
    T_Sample_as_point_d<NumberType>::
    T_Sample_as_point_d(unsigned dim, InputIterator begin, InputIterator end)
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
    inline void save(Archive& ar, const SBL::Models::T_Sample_as_point_d<NumberType>& p, typename boost::serialization::version_type flags)
    {
      if(!SBL::IO::is_main_archive(ar))
	{
	  std::list<double> coords(p.cartesian_begin(), p.cartesian_end());
	  ar & boost::serialization::make_nvp("coordinates", coords);
	}
    }

    template <class Archive, class NumberType>
    inline void load(Archive& ar,  SBL::Models::T_Sample_as_point_d<NumberType>& p, typename boost::serialization::version_type flags)
    {
      if(!SBL::IO::is_main_archive(ar))
	{
	  std::list<double> coords;
	  ar & boost::serialization::make_nvp("coordinates", coords);
	  p =  SBL::Models::T_Sample_as_point_d<NumberType>(coords.size(), coords.begin(), coords.end());
	}
    }

    template<class Archive, class NumberType>
    inline void serialize(Archive& ar,  SBL::Models::T_Sample_as_point_d<NumberType>& p, typename boost::serialization::version_type flags)
    {
      split_free(ar, p, flags); 
    }

  }//end namespace serialization

}//end namespace boost

#endif
