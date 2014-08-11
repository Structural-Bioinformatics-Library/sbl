#include <boost/archive/text_oarchive.hpp>
#include <boost/archive/text_iarchive.hpp>
#include <boost/archive/binary_oarchive.hpp>
#include <boost/archive/binary_iarchive.hpp>

struct Archive_converter
{

  template <class DataType>
  void convert(boost::archive::text_iarchive& text, boost::archive::binary_oarchive& bin)const
  {
    DataType data;
    text >> data;
    bin << data;
  }

  template <class DataType>
  void convert(boost::archive::binary_iarchive& bin, boost::archive::text_oarchive& text)const
  {
    DataType data;
    bin >> data;
    text << data;
  }
};
