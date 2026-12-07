#include <boost/archive/xml_iarchive.hpp>
#include <boost/archive/xml_oarchive.hpp>
#include <boost/serialization/nvp.hpp>
#include <boost/serialization/list.hpp>
#include <iostream>
#include <fstream>


class Item
{
public:
  int               index;
  std::list<double> weights;

private:

  //Allows boost to access to the methods for serializing the data structure.
  friend class boost::serialization::access;

  //How to save this data structure in an archive.
  template <class Archive>
  void save(Archive& ar, const unsigned BOOST_PFTO int flags = 0)const
  {
    ar & boost::serialization::make_nvp("index", index);
    ar & boost::serialization::make_nvp("weights", weights);
  }

  //How to load this data structure from an archive.
  template <class Archive>
  void load(Archive& ar, const unsigned BOOST_PFTO int flags = 0)
  {
    ar & boost::serialization::make_nvp("index", index);
    ar & boost::serialization::make_nvp("weights", weights);
  }
  
  //Boost macro generating the code for splitting the serialization
  BOOST_SERIALIZATION_SPLIT_MEMBER()
};//end class Item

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
