#ifndef _SBL_MODELS_SAMPLE_AS_POINT_D_HPP_
#define _SBL_MODELS_SAMPLE_AS_POINT_D_HPP_

#ifndef _CGAL_CARTESIAN_D_H_
#define _CGAL_CARTESIAN_D_H_
#include <CGAL/Cartesian_d.h>
#endif

#ifndef _SBL_IO_HIERARCHICAL_SERIALIZATION_XML_ARCHIVE_HPP_
#include <SBL/IO/Hierarchical_serialization_xml_archive.hpp>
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
    template <class FT> class T_Sample_as_point_d;

    template <class FT = double>
    class T_Sample_as_point_d : public CGAL::Cartesian_d<FT>::Point_d
    {


    public:

      typedef T_Sample_as_point_d<FT>                       Self; 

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

    template <class FT>
    unsigned T_Sample_as_point_d<FT>::s_count = 0;

    template <class FT>
    T_Sample_as_point_d<FT>::
    T_Sample_as_point_d(void)
      : Base()
    {
    }

    template <class FT>
    T_Sample_as_point_d<FT>::
    T_Sample_as_point_d(const Base& other)
      : Base(other)
    {
    }

    template <class FT>
    template <class InputIterator>
    T_Sample_as_point_d<FT>::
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
    
    template <class Archive, class FT>
    inline void save(Archive& ar, const SBL::Models::T_Sample_as_point_d<FT>& p, typename boost::serialization::version_type flags)
    {
      if(!SBL::IO::is_hierarchical_archive(ar))
	{
	  std::list<double> coords(p.cartesian_begin(), p.cartesian_end());
	  ar & boost::serialization::make_nvp("coordinates", coords);
	}
    }

    template <class Archive, class FT>
    inline void load(Archive& ar,  SBL::Models::T_Sample_as_point_d<FT>& p, typename boost::serialization::version_type flags)
    {
      if(!SBL::IO::is_hierarchical_archive(ar))
	{
	  std::list<double> coords;
	  unsigned n;
	  ar & boost::serialization::make_nvp("dimension", n);
	  ar & boost::serialization::make_nvp("coordinates", coords);
	  p =  SBL::Models::T_Sample_as_point_d<FT>(coords.size(), coords.begin(), coords.end());
	  unsigned index;
	  ar & boost::serialization::make_nvp("index", index);
	}
    }

    template<class Archive, class FT>
    inline void serialize(Archive& ar,  SBL::Models::T_Sample_as_point_d<FT>& p, typename boost::serialization::version_type flags)
    {
      split_free(ar, p, flags); 
    }

  }//end namespace serialization

}//end namespace boost

#endif
