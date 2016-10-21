// Copyright (c) 2008-2014 Inria Sophia Antipolis - Méditerranée (France).
// All rights reserved.
//
// This file is part of the STRUCTURAL BIOINFORMATICS LIBRARY (SBL, see http://sbl.inria.fr).
// Inria freely grants, for the duration of the copyright, the worldwide non-exclusive right
// to use this file for non-commercial research purposes only.
// This file remains at your institution and is not published, distributed, 
// or otherwise transferred or made available to other than institution employees
// and students involved in research under your supervision.
//
// NO COMMERCIAL USE, EXPLOITATION NOR DISTRIBUTION IS AUTHORIZED BY THIS LICENSE. 
// PLEASE CONTACT Inria IF SUCH USE IS DESIRED (sbl-contact@inria.fr).
//
// This file is provided "as is" and user undertakes to use the file on its own and entire liability. 
// Any express or implied warranties, including, but not limited to, the implied warranties of merchantability 
// and fitness for a particular purpose are disclaimed.
//
// You should have received a copy of the license along with SBL (see LICENSE.txt). 
// If not, see <http://sbl.inria.fr/license>
//
// Author(s)     : Frédéric Cazals <frederic.cazals@inria.fr>
//                 Tom Dreyfus <tom.dreyfus@inria.fr>
//                
//                
#ifndef _SBL_IO_MULTIPLE_ARCHIVES_SERIALIZATION_XML_ARCHIVE_HPP_
#define _SBL_IO_MULTIPLE_ARCHIVES_SERIALIZATION_XML_ARCHIVE_HPP_

/**
   \file Multiple_archives_serialization_xml_archive.hpp
   \brief XML archives for partially serializing data.
   \author Tom Dreyfus
   \details
   <b>Namespace</b>: IO\n

   <b>Dependency level</b>: 0\n
 
   <b>Dependency list</b> : None\n
 
   <b>External Dependency list</b> : \n

   \li boost/serialization   

*/

#ifdef WINDOWS_PLATFORM

#ifndef _BOOST_ARCHIVE_XML_OARCHIVE_HPP_
#define _BOOST_ARCHIVE_XML_OARCHIVE_HPP_
#include <boost/archive/xml_oarchive.hpp>
#endif

#ifndef _BOOST_ARCHIVE_XML_IARCHIVE_HPP_
#define _BOOST_ARCHIVE_XML_IARCHIVE_HPP_
#include <boost/archive/xml_iarchive.hpp>
#endif

#ifndef _BOOST_ARCHIVE_TEXT_OARCHIVE_HPP_
#define _BOOST_ARCHIVE_TEXT_OARCHIVE_HPP_
#include <boost/archive/text_oarchive.hpp>
#endif

#ifndef _BOOST_ARCHIVE_TEXT_IARCHIVE_HPP_
#define _BOOST_ARCHIVE_TEXT_IARCHIVE_HPP_
#include <boost/archive/text_iarchive.hpp>
#endif

#ifndef _BOOST_ARCHIVE_BINARY_OARCHIVE_HPP_
#define _BOOST_ARCHIVE_BINARY_OARCHIVE_HPP_
#include <boost/archive/binary_oarchive.hpp>
#endif

#ifndef _BOOST_ARCHIVE_BINARY_IARCHIVE_HPP_
#define _BOOST_ARCHIVE_BINARY_IARCHIVE_HPP_
#include <boost/archive/binary_iarchive.hpp>
#endif

namespace SBL
{
  namespace IO
  {
    //! \brief Check that the input archive is a main archive.
    //! \details By default, any archive is not a main
    //! archive. Use partial template specialization for overriding
    //! this method for a particular archive type that you want to be a main one.
    template <class Archive>
    inline static bool is_main_archive(Archive& ar)
    {
      return false;
    }
  }//end namespace IO
}//end namespace SBL

#else

#define BOOST_ARCHIVE_SOURCE 

#ifndef _STL_FSTREAM_
#define _STL_FSTREAM_
#include <fstream>
#endif

#ifndef _STL_LIST_
#define _STL_LIST_
#include <list>
#endif

#ifndef _STL_VECTOR_
#define _STL_VECTOR_
#include <vector>
#endif

#ifndef _STL_SET_
#define _STL_SET_
#include <set>
#endif

#ifndef _STL_MAP_
#define _STL_MAP_
#include <map>
#endif

#ifndef _BOOST_SERIALIZATION_UTILITY_HPP_
#define _BOOST_SERIALIZATION_UTILITY_HPP_
#include <boost/serialization/utility.hpp>
#endif

#ifndef _BOOST_ARCHIVE_IMPL_BASIC_XML_GRAMMAR_HPP_
#define _BOOST_ARCHIVE_IMPL_BASIC_XML_GRAMMAR_HPP_
#include <boost/archive/impl/basic_xml_grammar.hpp>
#endif

#ifndef _BOOST_ARCHIVE_BASIC_XML_OARCHIVE_HPP_
#define _BOOST_ARCHIVE_BASIC_XML_OARCHIVE_HPP_
#include <boost/archive/basic_xml_oarchive.hpp>
#endif

#ifndef _BOOST_ARCHIVE_IMPL_BASIC_XML_OARCHIVE_IPP_
#define _BOOST_ARCHIVE_IMPL_BASIC_XML_OARCHIVE_IPP_
#include <boost/archive/impl/basic_xml_oarchive.ipp>
#endif

#ifndef _BOOST_ARCHIVE_BASIC_XML_IARCHIVE_HPP_
#define _BOOST_ARCHIVE_BASIC_XML_IARCHIVE_HPP_
#include <boost/archive/basic_xml_iarchive.hpp>
#endif

#ifndef _BOOST_ARCHIVE_IMPL_BASIC_XML_IARCHIVE_IPP_
#define _BOOST_ARCHIVE_IMPL_BASIC_XML_IARCHIVE_IPP_
#include <boost/archive/impl/basic_xml_iarchive.ipp>
#endif

#ifndef _BOOST_ARCHIVE_DETAIL_ARCHIVE_SERIALIZER_MAP_HPP_
#define _BOOST_ARCHIVE_DETAIL_ARCHIVE_SERIALIZER_MAP_HPP_
#include <boost/archive/detail/archive_serializer_map.hpp>
#endif

#ifndef _BOOST_ARCHIVE_IMPL_ARCHIVE_SERIALIZER_MAP_IPP_
#define _BOOST_ARCHIVE_IMPL_ARCHIVE_SERIALIZER_MAP_IPP_
#include <boost/archive/impl/archive_serializer_map.ipp>
#endif

#ifndef _BOOST_ARCHIVE_XML_OARCHIVE_HPP_
#define _BOOST_ARCHIVE_XML_OARCHIVE_HPP_
#include <boost/archive/xml_oarchive.hpp>
#endif

#ifndef _BOOST_ARCHIVE_IMPL_XML_OARCHIVE_IMPL_IPP_
#define _BOOST_ARCHIVE_IMPL_XML_OARCHIVE_IMPL_IPP_
#include <boost/archive/impl/xml_oarchive_impl.ipp>
#endif

#ifndef _BOOST_ARCHIVE_XML_IARCHIVE_HPP_
#define _BOOST_ARCHIVE_XML_IARCHIVE_HPP_
#include <boost/archive/xml_iarchive.hpp>
#endif

#ifndef _BOOST_ARCHIVE_IMPL_XML_IARCHIVE_IMPL_IPP_
#define _BOOST_ARCHIVE_IMPL_XML_IARCHIVE_IMPL_IPP_
#include <boost/archive/impl/xml_iarchive_impl.ipp>
#endif

#ifndef _BOOST_ARCHIVE_TEXT_OARCHIVE_HPP_
#define _BOOST_ARCHIVE_TEXT_OARCHIVE_HPP_
#include <boost/archive/text_oarchive.hpp>
#endif

#ifndef _BOOST_ARCHIVE_TEXT_IARCHIVE_HPP_
#define _BOOST_ARCHIVE_TEXT_IARCHIVE_HPP_
#include <boost/archive/text_iarchive.hpp>
#endif

#ifndef _BOOST_ARCHIVE_BINARY_OARCHIVE_HPP_
#define _BOOST_ARCHIVE_BINARY_OARCHIVE_HPP_
#include <boost/archive/binary_oarchive.hpp>
#endif

#ifndef _BOOST_ARCHIVE_BINARY_IARCHIVE_HPP_
#define _BOOST_ARCHIVE_BINARY_IARCHIVE_HPP_
#include <boost/archive/binary_iarchive.hpp>
#endif

namespace SBL
{
  namespace IO
  {
    
    //List of classes
    template <class DataType, class OutputArchive, class IsLessData>
    class T_Multiple_archives_serialization_xml_oarchive;
    template <class DataType, class InputArchive>
    class T_Multiple_archives_serialization_xml_iarchive;

    //! \brief Check that the input archive is a main archive. 
    //! \details By default, any archive is not a main
    //! archive. Use partial template specialization for overriding
    //! this method for a particular archive type that you want to be a main one.
    template <class Archive>
    inline static bool is_main_archive(Archive& ar);

    //! \brief Check that T_Multiple_archives_serialization_xml_oarchive is a main archive.
    template <class T, class OutputArchive, class IsLessData>
    inline static bool is_main_archive(T_Multiple_archives_serialization_xml_oarchive<T, OutputArchive, IsLessData>& ar);

    //! \brief Check that T_Multiple_archives_serialization_xml_iarchive is a main archive.
    template <class T, class InputArchive>
    inline static bool is_main_archive(T_Multiple_archives_serialization_xml_iarchive<T, InputArchive>& ar);    


    /**
       \sbl_add_package_main_class{Multiple_archives_serialization,T_Multiple_archives_serialization_xml_oarchive
       ,XML output archive decoupling the data to put in the archive and data to possibly put in a secondary file,
       
       \details It attributes to each data an index that will be used
       for referencing in the xml archive the data possibly serialized
       in a secondary archive. The method store_data allows to
       store in a unique cpy of the data in the secondary
       archive. Then\, the XML archive can be used as usual for
       serializing other data structures containing the partially
       serialized data structure.
       
       \tparam DataType Data to partially serialize (it has to be comparable).

       \tparam OutputArchive Secondary archive type (default is text).

       \tparam IsLessData Less comparator for DataType used for storing the data in the map (default is natural less operator).
       }
    */
    template <class DataType, class OutputArchive = boost::archive::text_oarchive, class IsLessData = std::less<DataType> >
    class T_Multiple_archives_serialization_xml_oarchive : 
      public boost::archive::xml_oarchive_impl<T_Multiple_archives_serialization_xml_oarchive<DataType, OutputArchive, IsLessData> >
    {

      // Types

    public:
      
      typedef T_Multiple_archives_serialization_xml_oarchive<DataType, OutputArchive, IsLessData> Self;

      typedef boost::archive::xml_oarchive_impl<Self>                            Base;

      friend class boost::archive::detail::common_oarchive<Self>;
      friend class boost::archive::basic_xml_oarchive<Self>;     
      friend class boost::archive::save_access;
            
    private:

      class Is_less_data;

      //! \name Attributes
      //! @{

    private:

      //! Attribute an index to each registered data.
      std::map<const DataType*, unsigned, Is_less_data>  m_data;

      //! Secondary archive.
      OutputArchive*                                     m_sec_ar;

      //! Tag checking that the secondary archive is well constructed in this object.
      bool                                               m_internal_secondary_archive;

      //! @}
      //! \name Constructors / Destructors
      //! @{

    public:

      //! Initializes with a file for the xml archive, but without any secondary archive.
      inline T_Multiple_archives_serialization_xml_oarchive(std::ostream& out, const unsigned BOOST_PFTO int flags = 0);

      //! Initializes with a file for the xml archive, and a file for the secondary archive.
      inline T_Multiple_archives_serialization_xml_oarchive(std::ostream& out, std::ostream& sec_out, const unsigned BOOST_PFTO int flags = 0);

      //! Initializes with a file for the xml archive, and fill the data map with an existing one.
      inline T_Multiple_archives_serialization_xml_oarchive(std::ostream& out, Self& other, const unsigned BOOST_PFTO int flags = 0);

      //! Deletes the secondary archive, if any.
      inline ~T_Multiple_archives_serialization_xml_oarchive(void);

      //! @}
      //! \name Storing Data
      //! @{

    public:

      //! Stores in the map (and in the secondary archive if any) the input data, and return its serialization index.
      inline unsigned store_data(const DataType& t);

      //! Stores in the map (and in the secondary archive if any) the input data, and return its serialization index.
      inline unsigned store_data(const DataType* t);

      //! @}
      //! \name Overrloaded Methods
      //! @{

    public:

      //! Saves any kind of data in the xml archive.
      template <class T>
      inline void save_override(const T& t, const unsigned BOOST_PFTO int flags);

      //! Saves any kind of data in the xml archive.
      template <class T>
      inline void save_override(const T& t);

      //! Saves the input data in the archive by printing its index saved in the map.
      inline void save_override(boost::serialization::nvp<DataType> t, const unsigned BOOST_PFTO int flags);

      //! Saves the input data in the archive by printing its index saved in the map.
      inline void save_override(boost::serialization::nvp<DataType> t);

      //! Saves the input data in the archive by printing its index saved in the map.
      inline void save_override(boost::serialization::nvp<DataType*> t, const unsigned BOOST_PFTO int flags);

      //! Saves the input data in the archive by printing its index saved in the map.
      inline void save_override(boost::serialization::nvp<DataType*> t);

      //! Override list serialization.
      template <class T, class Allocator>
      inline void save_override(boost::serialization::nvp<std::list<T, Allocator> > t, const unsigned BOOST_PFTO int flags);

      //! Override list serialization.
      template <class T, class Allocator>
      inline void save_override(boost::serialization::nvp<std::list<T, Allocator> > t);

      //! Override vector serialization.
      template <class T, class Allocator>
      inline void save_override(boost::serialization::nvp<std::vector<T, Allocator> > t, const unsigned BOOST_PFTO int flags);
      
      //! Override vector serialization.
      template <class T, class Allocator>
      inline void save_override(boost::serialization::nvp<std::vector<T, Allocator> > t);

      //! Override set serialization.
      template <class T, class Compare, class Allocator>
      inline void save_override(boost::serialization::nvp<std::set<T, Compare, Allocator> > t, const unsigned BOOST_PFTO int flags);

      //! Override set serialization.
      template <class T, class Compare, class Allocator>
      inline void save_override(boost::serialization::nvp<std::set<T, Compare, Allocator> > t);

      //! Override multiset serialization.
      template <class T, class Compare, class Allocator>
      inline void save_override(boost::serialization::nvp<std::multiset<T, Compare, Allocator> > t, const unsigned BOOST_PFTO int flags);

      //! Override multiset serialization.
      template <class T, class Compare, class Allocator>
      inline void save_override(boost::serialization::nvp<std::multiset<T, Compare, Allocator> > t);

      //! Override map serialization.
      template <class Key, class T, class Compare, class Allocator>
      inline void save_override(boost::serialization::nvp<std::map<Key, T, Compare, Allocator> > t, const unsigned BOOST_PFTO int flags);

      //! Override map serialization.
      template <class Key, class T, class Compare, class Allocator>
      inline void save_override(boost::serialization::nvp<std::map<Key, T, Compare, Allocator> > t);

      //! Override multimap serialization.
      template <class Key, class T, class Compare, class Allocator>
      inline void save_override(boost::serialization::nvp<std::multimap<Key, T, Compare, Allocator> > t, const unsigned BOOST_PFTO int flags);

      //! Override multimap serialization.
      template <class Key, class T, class Compare, class Allocator>
      inline void save_override(boost::serialization::nvp<std::multimap<Key, T, Compare, Allocator> > t);

      //! @}

    };//end class T_Multiple_archives_serialization_xml_oarchive

    /**
       \sbl_add_package_main_class{Multiple_archives_serialization,T_Multiple_archives_serialization_xml_iarchive
       ,XML input archive coupling the data from a secondary archive to the main xml archive.,
       
       \details It reads from an archive all the data of type DataType
       and store them in a vector\, their position corresopnding to
       their index. Then\, when deserializing the main xml input
       archive\, each time that the data is encountered and represetned
       by its index\, it is taken from the data stored in the vector\,
       avoiding duplication..
       
       \tparam DataType Data to partially serialize.

       \tparam InputArchive Secondary archive type (default is text).
       }
    */
    template <class DataType, class InputArchive = boost::archive::text_iarchive>
    class T_Multiple_archives_serialization_xml_iarchive : 
      public boost::archive::xml_iarchive_impl<T_Multiple_archives_serialization_xml_iarchive<DataType, InputArchive> >
    {

      // Types

    public:
      
      typedef T_Multiple_archives_serialization_xml_iarchive<DataType, InputArchive> Self;

      typedef boost::archive::xml_iarchive_impl<Self>                           Base;
      
      friend class boost::archive::detail::common_iarchive<Self>;
      friend class boost::archive::basic_xml_iarchive<Self>;      
      friend class boost::archive::load_access;

      //! \name Attributes
      //! @{

    private:

      //! Attribute an index to each registered data.
      std::vector<DataType*>  m_data;

      //! @}
      //! \name Constructors / Destructors
      //! @{

    public:

      //! Initializes with a file for the xml archive, and a file for the secondary archive.
      inline T_Multiple_archives_serialization_xml_iarchive(std::istream& in, std::istream& sec_in, const unsigned BOOST_PFTO int flags = 0);


      //! Initializes with a file for the xml archive, and fill the data map with an existing one.
      inline T_Multiple_archives_serialization_xml_iarchive(std::istream& in, Self& other, const unsigned BOOST_PFTO int flags = 0);

      //! Initializes with a file for the xml archive, and fill the data map with an existing one.
      template <class InputIterator>
      inline T_Multiple_archives_serialization_xml_iarchive(std::istream& in, InputIterator begin, InputIterator end, const unsigned BOOST_PFTO int flags = 0);

      //! @}
      //! \name Access Data
      //! @{

    public:

      //! Gets all the data read from the secondary archive without instantiation of any xml archive.
      template <class OutputIterator>
      static inline OutputIterator get_data(std::istream& in, OutputIterator out);

      //! Gets all the data read from the secondary archive.
      template <class OutputIterator>
      inline OutputIterator get_data(OutputIterator out);

      //! @}
      //! \name Overrloaded Methods
      //! @{

    public:

      //! Loads any kind of data from the xml archive.
      template <class T>
      inline void load_override(T& t, const unsigned BOOST_PFTO int flags);

      //! Loads any kind of data from the xml archive.
      template <class T>
      inline void load_override(T& t);

      //! Loads into the input data from the archive by loading its index and searching in the loaded data.
      inline void load_override(boost::serialization::nvp<DataType> t, const unsigned BOOST_PFTO int flags);

      //! Loads into the input data from the archive by loading its index and searching in the loaded data.
      inline void load_override(boost::serialization::nvp<DataType> t);

      //! Loads into the input data from the archive by loading its index and searching in the loaded data, avoiding pointer tricks.
      inline void load_override(boost::serialization::nvp<DataType*> t, const unsigned BOOST_PFTO int flags);

      //! Loads into the input data from the archive by loading its index and searching in the loaded data, avoiding pointer tricks.
      inline void load_override(boost::serialization::nvp<DataType*> t);

      //! Override list serialization.
      template <class T, class Allocator>
      inline void load_override(boost::serialization::nvp<std::list<T, Allocator> > t, const unsigned BOOST_PFTO int flags);

      //! Override list serialization.
      template <class T, class Allocator>
      inline void load_override(boost::serialization::nvp<std::list<T, Allocator> > t);

      //! Override vector serialization.
      template <class T, class Allocator>
      inline void load_override(boost::serialization::nvp<std::vector<T, Allocator> > t, const unsigned BOOST_PFTO int flags);

      //! Override vector serialization.
      template <class T, class Allocator>
      inline void load_override(boost::serialization::nvp<std::vector<T, Allocator> > t);

      //! Override set serialization.
      template <class T, class Compare, class Allocator>
      inline void load_override(boost::serialization::nvp<std::set<T, Compare, Allocator> > t, const unsigned BOOST_PFTO int flags);

      //! Override set serialization.
      template <class T, class Compare, class Allocator>
      inline void load_override(boost::serialization::nvp<std::set<T, Compare, Allocator> > t);

      //! Override multiset serialization.
      template <class T, class Compare, class Allocator>
      inline void load_override(boost::serialization::nvp<std::multiset<T, Compare, Allocator> > t, const unsigned BOOST_PFTO int flags);

      //! Override multiset serialization.
      template <class T, class Compare, class Allocator>
      inline void load_override(boost::serialization::nvp<std::multiset<T, Compare, Allocator> > t);

      //! Override map serialization.
      template <class Key, class T, class Compare, class Allocator>
      inline void load_override(boost::serialization::nvp<std::map<Key, T, Compare, Allocator> > t, const unsigned BOOST_PFTO int flags);

      //! Override map serialization.
      template <class Key, class T, class Compare, class Allocator>
      inline void load_override(boost::serialization::nvp<std::map<Key, T, Compare, Allocator> > t);

      //! Override multimap serialization.
      template <class Key, class T, class Compare, class Allocator>
      inline void load_override(boost::serialization::nvp<std::multimap<Key, T, Compare, Allocator> > t, const unsigned BOOST_PFTO int flags);

      //! Override multimap serialization.
      template <class Key, class T, class Compare, class Allocator>
      inline void load_override(boost::serialization::nvp<std::multimap<Key, T, Compare, Allocator> > t);

      //! @}

    };//end class T_Multiple_archives_serialization_xml_iarchive

    //Implementation

    template <class Archive>
    inline static bool is_main_archive(Archive& ar)
    {
      return false;
    }

    template <class T, class OutputArchive, class IsLessData>
    inline static bool is_main_archive(T_Multiple_archives_serialization_xml_oarchive<T, OutputArchive, IsLessData>& ar)
    {
      return true;
    }

    template <class T, class InputArchive>
    inline static bool is_main_archive(T_Multiple_archives_serialization_xml_iarchive<T, InputArchive>& ar)
    {
      return true;
    }

    //Simple predicate wrapping the natural order of DataType for pointers over DataType.
    template <class DataType, class OutputArchive, class IsLessData>
    class T_Multiple_archives_serialization_xml_oarchive<DataType, OutputArchive, IsLessData>::
      Is_less_data
    {

      //Types

    public:

      typedef Is_less_data Self;

      //! \name Functors
      //! @{

    public:

      bool operator()(const DataType* p, const DataType* q)const
      {
	return IsLessData()(*p, *q);
      }

      //! @}

    };//end class Is_less_data

    template <class DataType, class OutputArchive, class IsLessData>
    T_Multiple_archives_serialization_xml_oarchive<DataType, OutputArchive, IsLessData>::
    T_Multiple_archives_serialization_xml_oarchive(std::ostream& out, const unsigned BOOST_PFTO int flags)
      : Base(out, flags),
	m_sec_ar(NULL),
	m_internal_secondary_archive(false)
    {
    }

    template <class DataType, class OutputArchive, class IsLessData>
    T_Multiple_archives_serialization_xml_oarchive<DataType, OutputArchive, IsLessData>::
    T_Multiple_archives_serialization_xml_oarchive(std::ostream& out, std::ostream& sec_out, const unsigned BOOST_PFTO int flags)
      : Base(out, flags),
	m_sec_ar(new OutputArchive(sec_out)),
	m_internal_secondary_archive(true)
    {
    }

    template <class DataType, class OutputArchive, class IsLessData>
    T_Multiple_archives_serialization_xml_oarchive<DataType, OutputArchive, IsLessData>::
    T_Multiple_archives_serialization_xml_oarchive(std::ostream& out, Self& other, const unsigned BOOST_PFTO int flags)
      : Base(out, flags),
	m_sec_ar(other.m_sec_ar),
	m_internal_secondary_archive(false),
	m_data(other.m_data.begin(), other.m_data.end())
	
    {
    }

    template <class DataType, class OutputArchive, class IsLessData>
    T_Multiple_archives_serialization_xml_oarchive<DataType, OutputArchive, IsLessData>::
    ~T_Multiple_archives_serialization_xml_oarchive(void)
    {
      if(this->m_internal_secondary_archive)
	{
	  delete this->m_sec_ar;
	}
    }

    template <class DataType, class OutputArchive, class IsLessData>
    unsigned
    T_Multiple_archives_serialization_xml_oarchive<DataType, OutputArchive, IsLessData>::
    store_data(const DataType& t)
    {
      return this->store_data(&t);
    }

    template <class DataType, class OutputArchive, class IsLessData>
    unsigned
    T_Multiple_archives_serialization_xml_oarchive<DataType, OutputArchive, IsLessData>::
    store_data(const DataType* t)
    {
      typename std::map<const DataType*, unsigned, Is_less_data>::const_iterator find = this->m_data.find(t);
      if(find == this->m_data.end())
	{
	  int i = this->m_data.size();
	  find = this->m_data.insert(std::make_pair(new DataType(*t), i)).first;	  
	  if(this->m_sec_ar != NULL)
	    *this->m_sec_ar & find->first;
	}

      return find->second;
    }

    template <class DataType, class OutputArchive, class IsLessData>
    template <class T>
    void
    T_Multiple_archives_serialization_xml_oarchive<DataType, OutputArchive, IsLessData>::
    save_override(const T& t, const unsigned BOOST_PFTO int flags)
    {
      Base::save_override(t, flags);
    }

    template <class DataType, class OutputArchive, class IsLessData>
    template <class T>
    void
    T_Multiple_archives_serialization_xml_oarchive<DataType, OutputArchive, IsLessData>::
    save_override(const T& t)
    {
      Base::save_override(t);
    }

    template <class DataType, class OutputArchive, class IsLessData>
    void
    T_Multiple_archives_serialization_xml_oarchive<DataType, OutputArchive, IsLessData>::
    save_override(boost::serialization::nvp<DataType> t, const unsigned BOOST_PFTO int flags)
    {
      unsigned i = this->store_data(t.const_value());
      Base::save_override(boost::serialization::make_nvp("main_archive_index", i), flags);
      Base::save_override(boost::serialization::make_nvp(t.name(), t.const_value()), flags);
    }

    template <class DataType, class OutputArchive, class IsLessData>
    void
    T_Multiple_archives_serialization_xml_oarchive<DataType, OutputArchive, IsLessData>::
    save_override(boost::serialization::nvp<DataType> t)
    {
      unsigned i = this->store_data(t.const_value());
      Base::save_override(boost::serialization::make_nvp("main_archive_index", i));
      Base::save_override(boost::serialization::make_nvp(t.name(), t.const_value()));
    }

    template <class DataType, class OutputArchive, class IsLessData>
    void
    T_Multiple_archives_serialization_xml_oarchive<DataType, OutputArchive, IsLessData>::
    save_override(boost::serialization::nvp<DataType*> t, const unsigned BOOST_PFTO int flags)
    {
      Self::save_override(boost::serialization::make_nvp(t.name(), *t.value()), flags);
    }

    template <class DataType, class OutputArchive, class IsLessData>
    void
    T_Multiple_archives_serialization_xml_oarchive<DataType, OutputArchive, IsLessData>::
    save_override(boost::serialization::nvp<DataType*> t)
    {
      Self::save_override(boost::serialization::make_nvp(t.name(), *t.value()));
    }

    template <class DataType, class OutputArchive, class IsLessData>
    template <class T, class Allocator>
    void
    T_Multiple_archives_serialization_xml_oarchive<DataType, OutputArchive, IsLessData>::
    save_override(boost::serialization::nvp<std::list<T, Allocator> > t, const unsigned BOOST_PFTO int flags)
    {
      unsigned i = t.const_value().size();
      Self::save_start(t.name());
      Self::save_override(boost::serialization::make_nvp("count", i), flags);
      for(typename std::list<T, Allocator>::const_iterator it = t.const_value().begin(); it != t.const_value().end(); it++)
	{
	  T item = *it;
	  Self::save_override(boost::serialization::make_nvp("item", item), flags);
	}
      Self::save_end(t.name());
      
    }

    template <class DataType, class OutputArchive, class IsLessData>
    template <class T, class Allocator>
    void
    T_Multiple_archives_serialization_xml_oarchive<DataType, OutputArchive, IsLessData>::
    save_override(boost::serialization::nvp<std::list<T, Allocator> > t)
    {
      unsigned i = t.const_value().size();
      Self::save_start(t.name());
      Self::save_override(boost::serialization::make_nvp("count", i));
      for(typename std::list<T, Allocator>::const_iterator it = t.const_value().begin(); it != t.const_value().end(); it++)
	{
	  T item = *it;
	  Self::save_override(boost::serialization::make_nvp("item", item));
	}
      Self::save_end(t.name());
      
    }

    template <class DataType, class OutputArchive, class IsLessData>
    template <class T, class Allocator>
    void
    T_Multiple_archives_serialization_xml_oarchive<DataType, OutputArchive, IsLessData>::
    save_override(boost::serialization::nvp<std::vector<T, Allocator> > t, const unsigned BOOST_PFTO int flags)
    {
      unsigned i = t.const_value().size();
      Self::save_start(t.name());
      Self::save_override(boost::serialization::make_nvp("count", i), flags);
      for(typename std::vector<T, Allocator>::const_iterator it = t.const_value().begin(); it != t.const_value().end(); it++)
	{
	  T item = *it;
	  Self::save_override(boost::serialization::make_nvp("item", item), flags);
	}
      Self::save_end(t.name());
      
    }

    template <class DataType, class OutputArchive, class IsLessData>
    template <class T, class Allocator>
    void
    T_Multiple_archives_serialization_xml_oarchive<DataType, OutputArchive, IsLessData>::
    save_override(boost::serialization::nvp<std::vector<T, Allocator> > t)
    {
      unsigned i = t.const_value().size();
      Self::save_start(t.name());
      Self::save_override(boost::serialization::make_nvp("count", i));
      for(typename std::vector<T, Allocator>::const_iterator it = t.const_value().begin(); it != t.const_value().end(); it++)
	{
	  T item = *it;
	  Self::save_override(boost::serialization::make_nvp("item", item));
	}
      Self::save_end(t.name());
      
    }

    template <class DataType, class OutputArchive, class IsLessData>
    template <class T, class Compare, class Allocator>
    void
    T_Multiple_archives_serialization_xml_oarchive<DataType, OutputArchive, IsLessData>::
    save_override(boost::serialization::nvp<std::set<T, Compare, Allocator> > t, const unsigned BOOST_PFTO int flags)
    {
      unsigned i = t.const_value().size();
      Self::save_start(t.name());
      Self::save_override(boost::serialization::make_nvp("count", i), flags);
      for(typename std::set<T, Compare, Allocator>::const_iterator it = t.const_value().begin(); it != t.const_value().end(); it++)
	{
	  T item = *it;
	  Self::save_override(boost::serialization::make_nvp("item", item), flags);
	}
      Self::save_end(t.name());
      
    }

    template <class DataType, class OutputArchive, class IsLessData>
    template <class T, class Compare, class Allocator>
    void
    T_Multiple_archives_serialization_xml_oarchive<DataType, OutputArchive, IsLessData>::
    save_override(boost::serialization::nvp<std::set<T, Compare, Allocator> > t)
    {
      unsigned i = t.const_value().size();
      Self::save_start(t.name());
      Self::save_override(boost::serialization::make_nvp("count", i));
      for(typename std::set<T, Compare, Allocator>::const_iterator it = t.const_value().begin(); it != t.const_value().end(); it++)
	{
	  T item = *it;
	  Self::save_override(boost::serialization::make_nvp("item", item));
	}
      Self::save_end(t.name());
      
    }

    template <class DataType, class OutputArchive, class IsLessData>
    template <class T, class Compare, class Allocator>
    void
    T_Multiple_archives_serialization_xml_oarchive<DataType, OutputArchive, IsLessData>::
    save_override(boost::serialization::nvp<std::multiset<T, Compare, Allocator> > t, const unsigned BOOST_PFTO int flags)
    {
      unsigned i = t.const_value().size();
      Self::save_start(t.name());
      Self::save_override(boost::serialization::make_nvp("count", i), flags);
      for(typename std::multiset<T, Compare, Allocator>::const_iterator it = t.const_value().begin(); it != t.const_value().end(); it++)
	{
	  T item = *it;
	  Self::save_override(boost::serialization::make_nvp("item", item), flags);
	}
      Self::save_end(t.name());
      
    }

    template <class DataType, class OutputArchive, class IsLessData>
    template <class T, class Compare, class Allocator>
    void
    T_Multiple_archives_serialization_xml_oarchive<DataType, OutputArchive, IsLessData>::
    save_override(boost::serialization::nvp<std::multiset<T, Compare, Allocator> > t)
    {
      unsigned i = t.const_value().size();
      Self::save_start(t.name());
      Self::save_override(boost::serialization::make_nvp("count", i));
      for(typename std::multiset<T, Compare, Allocator>::const_iterator it = t.const_value().begin(); it != t.const_value().end(); it++)
	{
	  T item = *it;
	  Self::save_override(boost::serialization::make_nvp("item", item));
	}
      Self::save_end(t.name());
      
    }

    template <class DataType, class OutputArchive, class IsLessData>
    template <class Key, class T, class Compare, class Allocator>
    void
    T_Multiple_archives_serialization_xml_oarchive<DataType, OutputArchive, IsLessData>::
    save_override(boost::serialization::nvp<std::map<Key, T, Compare, Allocator> > t, const unsigned BOOST_PFTO int flags)
    {
      unsigned i = t.const_value().size();
      Self::save_start(t.name());
      Self::save_override(boost::serialization::make_nvp("count", i), flags);
      for(typename std::map<Key, T, Compare, Allocator>::const_iterator it = t.const_value().begin(); it != t.const_value().end(); it++)
	{
	  std::pair<Key, T> item = *it;
	  Self::save_override(boost::serialization::make_nvp("item", item), flags);
	}
      Self::save_end(t.name());
      
    }

    template <class DataType, class OutputArchive, class IsLessData>
    template <class Key, class T, class Compare, class Allocator>
    void
    T_Multiple_archives_serialization_xml_oarchive<DataType, OutputArchive, IsLessData>::
    save_override(boost::serialization::nvp<std::map<Key, T, Compare, Allocator> > t)
    {
      unsigned i = t.const_value().size();
      Self::save_start(t.name());
      Self::save_override(boost::serialization::make_nvp("count", i));
      for(typename std::map<Key, T, Compare, Allocator>::const_iterator it = t.const_value().begin(); it != t.const_value().end(); it++)
	{
	  std::pair<Key, T> item = *it;
	  Self::save_override(boost::serialization::make_nvp("item", item));
	}
      Self::save_end(t.name());
      
    }

    template <class DataType, class OutputArchive, class IsLessData>
    template <class Key, class T, class Compare, class Allocator>
    void
    T_Multiple_archives_serialization_xml_oarchive<DataType, OutputArchive, IsLessData>::
    save_override(boost::serialization::nvp<std::multimap<Key, T, Compare, Allocator> > t, const unsigned BOOST_PFTO int flags)
    {
      unsigned i = t.const_value().size();
      Self::save_start(t.name());
      Self::save_override(boost::serialization::make_nvp("count", i), flags);
      for(typename std::multimap<Key, T, Compare, Allocator>::const_iterator it = t.const_value().begin(); it != t.const_value().end(); it++)
	{
	  std::pair<Key, T> item = *it;
	  Self::save_override(boost::serialization::make_nvp("item", item), flags);
	}
      Self::save_end(t.name());
      
    }

    template <class DataType, class OutputArchive, class IsLessData>
    template <class Key, class T, class Compare, class Allocator>
    void
    T_Multiple_archives_serialization_xml_oarchive<DataType, OutputArchive, IsLessData>::
    save_override(boost::serialization::nvp<std::multimap<Key, T, Compare, Allocator> > t)
    {
      unsigned i = t.const_value().size();
      Self::save_start(t.name());
      Self::save_override(boost::serialization::make_nvp("count", i));
      for(typename std::multimap<Key, T, Compare, Allocator>::const_iterator it = t.const_value().begin(); it != t.const_value().end(); it++)
	{
	  std::pair<Key, T> item = *it;
	  Self::save_override(boost::serialization::make_nvp("item", item));
	}
      Self::save_end(t.name());
      
    }

    template <class DataType, class InputArchive>
    T_Multiple_archives_serialization_xml_iarchive<DataType, InputArchive>::
    T_Multiple_archives_serialization_xml_iarchive(std::istream& in, std::istream& sec_in, const unsigned BOOST_PFTO int flags)
      : Base(in, flags)
    {
      Self::get_data(sec_in, std::back_inserter(this->m_data));
    }

    template <class DataType, class InputArchive>
    T_Multiple_archives_serialization_xml_iarchive<DataType, InputArchive>::
    T_Multiple_archives_serialization_xml_iarchive(std::istream& in, Self& other, const unsigned BOOST_PFTO int flags)
      : Base(in, flags),
	m_data(other.m_data.begin(), other.m_data.end())
    {
    }

    template <class DataType, class InputArchive>
    template <class InputIterator>
    T_Multiple_archives_serialization_xml_iarchive<DataType, InputArchive>::
    T_Multiple_archives_serialization_xml_iarchive(std::istream& in, InputIterator begin, InputIterator end, const unsigned BOOST_PFTO int flags)
      : Base(in, flags),
	m_data(begin, end)
    {
    }

    template <class DataType, class InputArchive>
    template <class OutputIterator>
    OutputIterator
    T_Multiple_archives_serialization_xml_iarchive<DataType, InputArchive>::
    get_data(std::istream& in, OutputIterator out)
    {
      InputArchive* ar = new InputArchive(in);

      try
	{
	  while(true)
	    {
	      DataType* data;
	      *ar & data;
	      *out = data;
	    }
	}
      catch(std::exception e)
	{
	}
          
      delete ar;
      return out;
    }

    template <class DataType, class InputArchive>
    template <class OutputIterator>
    OutputIterator
    T_Multiple_archives_serialization_xml_iarchive<DataType, InputArchive>::
    get_data(OutputIterator out)
    {
      return std::copy(this->m_data.begin(), this->m_data.end(), out);
    }

    template <class DataType, class InputArchive>
    template <class T>
    void
    T_Multiple_archives_serialization_xml_iarchive<DataType, InputArchive>::
    load_override(T& t, const unsigned BOOST_PFTO int flags)
    {
      Base::load_override(t, flags);
    }

    template <class DataType, class InputArchive>
    template <class T>
    void
    T_Multiple_archives_serialization_xml_iarchive<DataType, InputArchive>::
    load_override(T& t)
    {
      Base::load_override(t);
    }

    template <class DataType, class InputArchive>
    void
    T_Multiple_archives_serialization_xml_iarchive<DataType, InputArchive>::
    load_override(boost::serialization::nvp<DataType> t, const unsigned BOOST_PFTO int flags)
    {
      unsigned i;
	
      Base::load_override(boost::serialization::make_nvp("main_archive_index", i), flags);
      Base::load_override(boost::serialization::make_nvp(t.name(), t.value()), flags);

      t.value() = *this->m_data[i];
    }

    template <class DataType, class InputArchive>
    void
    T_Multiple_archives_serialization_xml_iarchive<DataType, InputArchive>::
    load_override(boost::serialization::nvp<DataType> t)
    {
      unsigned i;
	
      Base::load_override(boost::serialization::make_nvp("main_archive_index", i));
      Base::load_override(boost::serialization::make_nvp(t.name(), t.value()));

      t.value() = *this->m_data[i];
    }

    template <class DataType, class InputArchive>
    void
    T_Multiple_archives_serialization_xml_iarchive<DataType, InputArchive>::
    load_override(boost::serialization::nvp<DataType*> t, const unsigned BOOST_PFTO int flags)
    {
      unsigned i;
	
      Base::load_override(boost::serialization::make_nvp("main_archive_index", i), flags);
      Base::load_override(boost::serialization::make_nvp(t.name(), *t.value()), flags);

      t.value() = this->m_data[i];
    }

    template <class DataType, class InputArchive>
    void
    T_Multiple_archives_serialization_xml_iarchive<DataType, InputArchive>::
    load_override(boost::serialization::nvp<DataType*> t)
    {
      unsigned i;
	
      Base::load_override(boost::serialization::make_nvp("main_archive_index", i));
      Base::load_override(boost::serialization::make_nvp(t.name(), *t.value()));

      t.value() = this->m_data[i];
    }

    template <class DataType, class InputArchive>
    template <class T, class Allocator>
    void
    T_Multiple_archives_serialization_xml_iarchive<DataType, InputArchive>::
    load_override(boost::serialization::nvp<std::list<T, Allocator> > t, const unsigned BOOST_PFTO int flags)
    {
      unsigned n;
      Self::load_start(t.name());
      Self::load_override(boost::serialization::make_nvp("count", n), flags);
      for(unsigned i = 0; i < n; i++)
	{
	  T item;
	  Self::load_override(boost::serialization::make_nvp("item", item), flags);
	  t.value().push_back(item);
	}
      Self::load_end(t.name());
      
    }

    template <class DataType, class InputArchive>
    template <class T, class Allocator>
    void
    T_Multiple_archives_serialization_xml_iarchive<DataType, InputArchive>::
    load_override(boost::serialization::nvp<std::list<T, Allocator> > t)
    {
      unsigned n;
      Self::load_start(t.name());
      Self::load_override(boost::serialization::make_nvp("count", n));
      for(unsigned i = 0; i < n; i++)
	{
	  T item;
	  Self::load_override(boost::serialization::make_nvp("item", item));
	  t.value().push_back(item);
	}
      Self::load_end(t.name());
      
    }

    template <class DataType, class InputArchive>
    template <class T, class Allocator>
    void
    T_Multiple_archives_serialization_xml_iarchive<DataType, InputArchive>::
    load_override(boost::serialization::nvp<std::vector<T, Allocator> > t, const unsigned BOOST_PFTO int flags)
    {
      unsigned n;
      Self::load_start(t.name());
      Self::load_override(boost::serialization::make_nvp("count", n), flags);
      for(unsigned i = 0; i < n; i++)
	{
	  T item;
	  Self::load_override(boost::serialization::make_nvp("item", item), flags);
	  t.value().push_back(item);
	}
      Self::load_end(t.name());
      
    }

    template <class DataType, class InputArchive>
    template <class T, class Allocator>
    void
    T_Multiple_archives_serialization_xml_iarchive<DataType, InputArchive>::
    load_override(boost::serialization::nvp<std::vector<T, Allocator> > t)
    {
      unsigned n;
      Self::load_start(t.name());
      Self::load_override(boost::serialization::make_nvp("count", n));
      for(unsigned i = 0; i < n; i++)
	{
	  T item;
	  Self::load_override(boost::serialization::make_nvp("item", item));
	  t.value().push_back(item);
	}
      Self::load_end(t.name());
      
    }

    template <class DataType, class InputArchive>
    template <class T, class Compare, class Allocator>
    void
    T_Multiple_archives_serialization_xml_iarchive<DataType, InputArchive>::
    load_override(boost::serialization::nvp<std::set<T, Compare, Allocator> > t, const unsigned BOOST_PFTO int flags)
    {
      unsigned n;
      Self::load_start(t.name());
      Self::load_override(boost::serialization::make_nvp("count", n), flags);
      for(unsigned i = 0; i < n; i++)
	{
	  T item;
	  Self::load_override(boost::serialization::make_nvp("item", item), flags);
	  t.value().insert(item);
	}
      Self::load_end(t.name());
      
    }

    template <class DataType, class InputArchive>
    template <class T, class Compare, class Allocator>
    void
    T_Multiple_archives_serialization_xml_iarchive<DataType, InputArchive>::
    load_override(boost::serialization::nvp<std::set<T, Compare, Allocator> > t)
    {
      unsigned n;
      Self::load_start(t.name());
      Self::load_override(boost::serialization::make_nvp("count", n));
      for(unsigned i = 0; i < n; i++)
	{
	  T item;
	  Self::load_override(boost::serialization::make_nvp("item", item));
	  t.value().insert(item);
	}
      Self::load_end(t.name());
      
    }

    template <class DataType, class InputArchive>
    template <class T, class Compare, class Allocator>
    void
    T_Multiple_archives_serialization_xml_iarchive<DataType, InputArchive>::
    load_override(boost::serialization::nvp<std::multiset<T, Compare, Allocator> > t, const unsigned BOOST_PFTO int flags)
    {
      unsigned n;
      Self::load_start(t.name());
      Self::load_override(boost::serialization::make_nvp("count", n), flags);
      for(unsigned i = 0; i < n; i++)
	{
	  T item;
	  Self::load_override(boost::serialization::make_nvp("item", item), flags);
	  t.value().insert(item);
	}
      Self::load_end(t.name());
      
    }

    template <class DataType, class InputArchive>
    template <class T, class Compare, class Allocator>
    void
    T_Multiple_archives_serialization_xml_iarchive<DataType, InputArchive>::
    load_override(boost::serialization::nvp<std::multiset<T, Compare, Allocator> > t)
    {
      unsigned n;
      Self::load_start(t.name());
      Self::load_override(boost::serialization::make_nvp("count", n));
      for(unsigned i = 0; i < n; i++)
	{
	  T item;
	  Self::load_override(boost::serialization::make_nvp("item", item));
	  t.value().insert(item);
	}
      Self::load_end(t.name());
      
    }

    template <class DataType, class InputArchive>
    template <class Key, class T, class Compare, class Allocator>
    void
    T_Multiple_archives_serialization_xml_iarchive<DataType, InputArchive>::
    load_override(boost::serialization::nvp<std::map<Key, T, Compare, Allocator> > t, const unsigned BOOST_PFTO int flags)
    {
      unsigned n;
      Self::load_start(t.name());
      Self::load_override(boost::serialization::make_nvp("count", n), flags);
      for(unsigned i = 0; i < n; i++)
	{
	  std::pair<Key, T> item;
	  Self::load_override(boost::serialization::make_nvp("item", item), flags);
	  t.value().insert(item);
	}
      Self::load_end(t.name());
      
    }

    template <class DataType, class InputArchive>
    template <class Key, class T, class Compare, class Allocator>
    void
    T_Multiple_archives_serialization_xml_iarchive<DataType, InputArchive>::
    load_override(boost::serialization::nvp<std::map<Key, T, Compare, Allocator> > t)
    {
      unsigned n;
      Self::load_start(t.name());
      Self::load_override(boost::serialization::make_nvp("count", n));
      for(unsigned i = 0; i < n; i++)
	{
	  std::pair<Key, T> item;
	  Self::load_override(boost::serialization::make_nvp("item", item));
	  t.value().insert(item);
	}
      Self::load_end(t.name());
      
    }

    template <class DataType, class InputArchive>
    template <class Key, class T, class Compare, class Allocator>
    void
    T_Multiple_archives_serialization_xml_iarchive<DataType, InputArchive>::
    load_override(boost::serialization::nvp<std::multimap<Key, T, Compare, Allocator> > t, const unsigned BOOST_PFTO int flags)
    {
      unsigned n;
      Self::load_start(t.name());
      Self::load_override(boost::serialization::make_nvp("count", n), flags);
      for(unsigned i = 0; i < n; i++)
	{
	  std::pair<Key, T> item;
	  Self::load_override(boost::serialization::make_nvp("item", item), flags);
	  t.value().insert(item);
	}
      Self::load_end(t.name());
      
    }

    template <class DataType, class InputArchive>
    template <class Key, class T, class Compare, class Allocator>
    void
    T_Multiple_archives_serialization_xml_iarchive<DataType, InputArchive>::
    load_override(boost::serialization::nvp<std::multimap<Key, T, Compare, Allocator> > t)
    {
      unsigned n;
      Self::load_start(t.name());
      Self::load_override(boost::serialization::make_nvp("count", n));
      for(unsigned i = 0; i < n; i++)
	{
	  std::pair<Key, T> item;
	  Self::load_override(boost::serialization::make_nvp("item", item));
	  t.value().insert(item);
	}
      Self::load_end(t.name());
      
    }
    
  }//end namespace IO 
}//end namespace SBL

#endif
#endif
