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
#include <fstream>
#include <boost/serialization/map.hpp>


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
	delete this->m_bin_ar;
	this->m_bin_out.close();
      }

      inline void serialize_data(const DataType& t)
      {
	if(this->m_data.find(t) == this->m_data.end())
	  {
	    unsigned i = this->m_data.size();
	    this->m_data.insert(std::make_pair(t, i));
	    *this->m_bin_ar & i;
	    *this->m_bin_ar & t;
	  }
      }

      template <class T>
      inline void save(const T& t)
      {
	std::cout << t << std::endl;
      	Base::save(t);
      }

      inline void save(const DataType& t)
      {
	assert(this->m_data.find(t) != this->m_data.end());
	unsigned i = this->m_data.find(t)->second;
	std::cout << i << std::endl;
	// *this & boost::serialization::make_nvp("hierarchical_archive_index", i);
	// Base::save(t);
      }

    };//end class T_Hierarchical_oarchive

    class T_Hierarchical_iarchive : public boost::archive::xml_iarchive_impl<T_Hierarchical_iarchive>
    {
      //idea:

    };//end class T_Hierarchical_iarchive

  }//end namespace IO 
}//end namespace SBL


#endif
