#ifndef _SBL_IO_HIERARCHICAL_ARCHIVE_HPP_
#define _SBL_IO_HIERARCHICAL_ARCHIVE_HPP_

#include <boost/archive/xml_oarchive.hpp>
#include <boost/archive/xml_iarchive.hpp>
#include <boost/archive/impl/basic_xml_grammar.hpp>
#include <boost/archive/impl/basic_xml_oarchive.ipp>
#include <boost/archive/impl/basic_xml_iarchive.ipp>
#include <boost/archive/impl/xml_oarchive_impl.ipp>
#include <boost/archive/impl/xml_iarchive_impl.ipp>
#include <boost/archive/impl/archive_serializer_map.ipp>


namespace SBL
{
  namespace IO
  {
    
    //List of classes
    template <class DataType>
    class T_Hierarchical_oarchive;
    class T_Hierarchical_iarchive;

    template <class Archive>
    inline static bool is_hierarchical_archive(Archive& ar)
    {
      return false;
    }

    template <class T>
    inline static bool is_hierarchical_archive(T_Hierarchical_oarchive<T>& ar)
    {
      return true;
    }

    inline static bool is_hierarchical_archive(T_Hierarchical_iarchive& ar)
    {
      return true;
    }

    template <class DataType>
    class T_Hierarchical_oarchive : 
      public boost::archive::xml_oarchive_impl<T_Hierarchical_oarchive<DataType> >
    {

    public:

      typedef T_Hierarchical_oarchive<DataType> Self;

      typedef boost::archive::xml_oarchive_impl<Self> Base;

      friend class boost::archive::detail::common_oarchive<Self>;
      friend class boost::archive::basic_xml_oarchive<Self>;
      friend class boost::archive::save_access;

    private:

      std::list<DataType> m_data;

      //here I have to define how to separate the serialization

      //idea: we give the filename containing the archive and add this filename to the header
      //then, we serialize as usual.
    public:

      template <class InputIterator>
      T_Hierarchical_oarchive(InputIterator begin, InputIterator end, std::ostream& out, std::ostream& out_data, const unsigned BOOST_PFTO int flags = 0)
	: Base(out, flags), m_data(begin, end)
      {
      }

      template <class T>
      inline void save_override(T & t, const unsigned BOOST_PFTO int version)
      {
	// All for otherwise unhandled types are forwarded to the base class.
	// This emulates behavior for function overloading.
	Base::save_override(t, version);
      }

      inline void save_override(DataType & t, const unsigned BOOST_PFTO int version)
      {
	// All for otherwise unhandled types are forwarded to the base class.
	// This emulates behavior for function overloading.
	Base::save_override(t, version);
      }

    };//end class T_Hierarchical_oarchive

    class T_Hierarchical_iarchive : public boost::archive::xml_iarchive_impl<T_Hierarchical_iarchive>
    {
      //idea:

    };//end class T_Hierarchical_iarchive

  }//end namespace IO 
}//end namespace SBL


#endif
