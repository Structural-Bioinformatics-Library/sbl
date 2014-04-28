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

#include <boost/archive/binary_oarchive.hpp>
#include <boost/archive/binary_iarchive.hpp>
#include <fstream>
#include <boost/serialization/map.hpp>

//todo: does not work with serialized stl containers ...

namespace SBL
{
  namespace IO
  {
    
    //List of classes
    template <class DataType>
    class T_Hierarchical_oarchive;
    template <class DataType>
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

    template <class T>
    inline static bool is_hierarchical_archive(T_Hierarchical_iarchive<T>& ar)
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

      struct Is_less_data
      {
	bool operator()(const DataType* p, const DataType* q)const
	{
	  return *p < *q;
	}
      };

    private:

      std::map<const DataType*, unsigned, Is_less_data>  m_data;
      std::ofstream                                      m_bin_out;
      typename boost::archive::binary_oarchive*          m_bin_ar;

    public:

      inline T_Hierarchical_oarchive(const std::string& bin_file_name, std::ostream& out, const unsigned BOOST_PFTO int flags = 0)
	: Base(out, flags), m_bin_out(bin_file_name.c_str(), std::ios::binary)
      {
	this->m_bin_ar = new typename boost::archive::binary_oarchive(this->m_bin_out);
      }

      inline ~T_Hierarchical_oarchive(void)
      {
	int i = -1;
	*this->m_bin_ar & i;
	delete this->m_bin_ar;
	this->m_bin_out.close();
      }

      inline void serialize_data(const DataType& t)
      {
	this->serialize_data(&t);
      }
      inline void serialize_data(const DataType* t)
      {
	if(this->m_data.find(t) == this->m_data.end())
	  {
	    int i = this->m_data.size();
	    this->m_data.insert(std::make_pair(t, i));
	    *this->m_bin_ar & i;
	    *this->m_bin_ar & t;
	  }
      }

      template <class T>
      inline void save_override(const T& t, const unsigned BOOST_PFTO int flags)
      {
      	Base::save_override(t, flags);
      }
      inline void save_override(const boost::serialization::nvp<DataType>& t, const unsigned BOOST_PFTO int flags)
      {
      	assert(this->m_data.find(&t.value()) != this->m_data.end());
      	unsigned i = this->m_data.find(&t.value())->second;
	Base::save_start(t.name());
	Self::save_override(t.const_value(), flags);
	*this << boost::serialization::make_nvp("hierarchical_archive_index", i);
	Base::save_end(t.name());
      }
      inline void save_override(const boost::serialization::nvp<DataType*>& t, const unsigned BOOST_PFTO int flags)
      {
      	Self::save_override(boost::serialization::make_nvp(t.name(), *t.value()), flags);
      }

    };//end class T_Hierarchical_oarchive

    template <class DataType>
    class T_Hierarchical_iarchive : 
      public boost::archive::xml_iarchive_impl<T_Hierarchical_iarchive<DataType> >
    {

    public:

      typedef T_Hierarchical_iarchive<DataType> Self;

      typedef boost::archive::xml_iarchive_impl<Self> Base;

      friend class boost::archive::detail::common_iarchive<Self>;
      friend class boost::archive::basic_xml_iarchive<Self>;
      friend class boost::archive::load_access;

    private:

      std::vector<DataType*>  m_data;

    public:

      inline T_Hierarchical_iarchive(const std::string& bin_file_name, std::istream& in, const unsigned BOOST_PFTO int flags = 0)
	: Base(in, flags)
      {
	std::ifstream bin_in(bin_file_name.c_str(), std::ios::binary);
	typename boost::archive::binary_iarchive* bin_ar = new typename boost::archive::binary_iarchive(bin_in);

	int i = 0;
	do
	  {
	    *bin_ar & i;
	    if(i < 0)
	      continue;
	    assert(this->m_data.size() == i);
	    this->m_data.push_back(NULL);
	    *bin_ar & this->m_data.back();
	  }
	while(i >= 0);
	delete bin_ar;
	bin_in.close();
      }

      inline ~T_Hierarchical_iarchive(void)
      {
      }

      template <class OutputIterator>
      inline OutputIterator get_data(OutputIterator out)
      {
	for(unsigned i = 0; i < this->m_data.size(); i++)
	  {
	    *out = this->m_data[i];
	    out++;
	  }
	return out;
      }

      template <class T>
      inline void load_override(T& t, const unsigned BOOST_PFTO int flags)
      {
      	Base::load_override(t, flags);
      }
      inline void load_override(boost::serialization::nvp<DataType> t, const unsigned BOOST_PFTO int flags)
      {
      	unsigned i;
	
	Base::load_start(t.name());
      	Self::load_override(t.value(), flags);
	*this >> boost::serialization::make_nvp("hierarchical_archive_index", i);
	Base::load_end(t.name());

      	t.value() = *this->m_data[i];
      	std::cout << "end testing nvp " << t.name() << " " << i << std::endl;
      }
      inline void load_override(boost::serialization::nvp<DataType*> t, const unsigned BOOST_PFTO int flags)
      {
      	Self::load_override(boost::serialization::make_nvp(t.name(), *t.value()), flags);
      }

    };//end class T_Hierarchical_iarchive

  }//end namespace IO 
}//end namespace SBL

#endif
