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
#ifndef _SBL_IO_MULTIPLE_ARCHIVES_SERIALIZATION_XML_IARCHIVE_HPP_
#define _SBL_IO_MULTIPLE_ARCHIVES_SERIALIZATION_XML_IARCHIVE_HPP_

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

#ifndef _BOOST_ARCHIVE_XML_IARCHIVE_HPP_
#define _BOOST_ARCHIVE_XML_IARCHIVE_HPP_
#include <boost/archive/xml_iarchive.hpp>
#endif

#ifndef _BOOST_ARCHIVE_TEXT_IARCHIVE_HPP_
#define _BOOST_ARCHIVE_TEXT_IARCHIVE_HPP_
#include <boost/archive/text_iarchive.hpp>
#endif

#ifndef _BOOST_ARCHIVE_BINARY_IARCHIVE_HPP_
#define _BOOST_ARCHIVE_BINARY_IARCHIVE_HPP_
#include <boost/archive/binary_iarchive.hpp>
#endif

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


#ifndef _SBL_IO_MULTIPLE_ARCHIVES_SERIALIZATION_XML_ARCHIVE_HPP_
#include <SBL/IO/Multiple_archives_serialization_xml_archive.hpp>
#endif

#ifndef _BOOST_SERIALIZATION_UTILITY_HPP_
#define _BOOST_SERIALIZATION_UTILITY_HPP_
#include <boost/serialization/utility.hpp>
#endif

#ifndef _BOOST_ARCHIVE_IMPL_BASIC_XML_GRAMMAR_HPP_
#define _BOOST_ARCHIVE_IMPL_BASIC_XML_GRAMMAR_HPP_
#include <boost/archive/impl/basic_xml_grammar.hpp>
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

#ifndef _BOOST_ARCHIVE_XML_IARCHIVE_HPP_
#define _BOOST_ARCHIVE_XML_IARCHIVE_HPP_
#include <boost/archive/xml_iarchive.hpp>
#endif

#ifndef _BOOST_ARCHIVE_IMPL_XML_IARCHIVE_IMPL_IPP_
#define _BOOST_ARCHIVE_IMPL_XML_IARCHIVE_IMPL_IPP_
#include <boost/archive/impl/xml_iarchive_impl.ipp>
#endif

#ifndef _BOOST_ARCHIVE_TEXT_IARCHIVE_HPP_
#define _BOOST_ARCHIVE_TEXT_IARCHIVE_HPP_
#include <boost/archive/text_iarchive.hpp>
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
    template <class DataType, class InputArchive>
    class T_Multiple_archives_serialization_xml_iarchive;

    //! \brief Check that T_Multiple_archives_serialization_xml_iarchive is a main archive.
    template <class T, class InputArchive>
    inline static bool is_main_archive(T_Multiple_archives_serialization_xml_iarchive<T, InputArchive>& ar);    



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

    template <class T, class InputArchive>
    inline static bool is_main_archive(T_Multiple_archives_serialization_xml_iarchive<T, InputArchive>& ar)
    {
      return true;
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
