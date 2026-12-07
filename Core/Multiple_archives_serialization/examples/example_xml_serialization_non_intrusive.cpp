#include <boost/archive/xml_iarchive.hpp>
#include <boost/archive/xml_oarchive.hpp>
#include <boost/serialization/nvp.hpp>
#include <boost/serialization/list.hpp>
#include <iostream>
#include <fstream>


struct Item
{
  int               index;
  std::list<double> weights;
};//end struct Item

namespace boost
{
  namespace serialization
  {
    //Non intrusive way to serialize the data structure.
    template <class Archive>
    void serialize(Archive& ar, Item& a, const unsigned BOOST_PFTO int flags = 0)
    {
      ar & make_nvp("index", a.index);
      ar & make_nvp("weights", a.weights);
    }

  }//end namespace serialization
}//end namespace boost

int main()
{

  Item a;
  a.index = 1;
  a.weights.push_back(2);
  
  //Open first the file, then the archive.
  std::ofstream out("archive.xml");
  boost::archive::xml_oarchive* ar_oxml = new boost::archive::xml_oarchive(out);

  *ar_oxml << boost::serialization::make_nvp("Item", a);

  //Close first the archive, then the file.
  delete ar_oxml;
  out.close();

  Item b;

  //Open first the file, then the archive.
  std::ifstream in("archive.xml");
  boost::archive::xml_iarchive* ar_ixml = new boost::archive::xml_iarchive(in);

  *ar_ixml >> boost::serialization::make_nvp("Item", b);

  //Close first the archive, then the file.
  delete ar_ixml;
  in.close();

  std::cout << "index: " << b.index << " and weight: " << b.weights.front() << std::endl;
  return 0;
}
