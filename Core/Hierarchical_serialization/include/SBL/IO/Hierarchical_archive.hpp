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

    private:

      std::map<DataType, unsigned>               m_data;
      std::ofstream                              m_bin_out;
      typename boost::archive::binary_oarchive*  m_bin_ar;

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
	if(this->m_data.find(t) == this->m_data.end())
	  {
	    int i = this->m_data.size();
	    this->m_data.insert(std::make_pair(t, i));
	    *this->m_bin_ar & i;
	    *this->m_bin_ar & t;
	  }
      }

      template <class T>
      inline Self& operator<<(const T& t)
      {
	return Base::operator<<(t);
      }

      inline Self& operator<<(const boost::serialization::nvp<DataType>& t)
      {
	assert(this->m_data.find(t.value()) != this->m_data.end());
	unsigned i = this->m_data.find(t.value())->second;
	*this << boost::serialization::make_nvp("hierarchical_archive_index", i);
	return Base::operator<<(t);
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
      friend class boost::archive::save_access;

    private:

      std::vector<DataType>  m_data;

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
	    this->m_data.push_back(DataType());
	    *bin_ar & this->m_data.back();
	  }
	while(i >= 0);
	delete bin_ar;
	bin_in.close();
      }

      inline ~T_Hierarchical_iarchive(void)
      {
      }

      template <class T>
      inline Self& operator>>(T& t)
      {
      	std::cout << "t poulpe" << std::endl;
      	Base::operator>>(t);
      	std::cout << "end poulpe" << std::endl;
      	return *this;
      }
      inline Self& operator>>(boost::serialization::nvp<DataType>& t)
      {
	std::cout << "good poulpe" << std::endl;
	unsigned i;
	*this >> boost::serialization::make_nvp("hierarchical_archive_index", i);
	std::cout << i << std::endl;
	t = this->m_data[i];
	DataType tp;
	return Base::operator>>(tp);
      }

    };//end class T_Hierarchical_iarchive

  }//end namespace IO 
}//end namespace SBL


#endif
