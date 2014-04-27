#include <boost/archive/xml_iarchive.hpp>
#include <boost/archive/xml_oarchive.hpp>
#include <boost/archive/binary_oarchive.hpp>
#include <boost/archive/binary_iarchive.hpp>
#include <boost/serialization/list.hpp>
#include <SBL/IO/Hierarchical_archive.hpp>
#include <iostream>
#include <fstream>
#include <map>

template <class Dummy = void>
struct Item
{
  int index;
  int index_2;
 static int count;

  Item():index(count++), index_2(count++){}
  ~Item(){count--;}
};

template <class Dummy>
int Item<Dummy>::count = 0;

namespace boost {
  namespace serialization {

    template<class Archive, class Dummy>
    void serialize(Archive& ar, Item<Dummy>& item, const unsigned BOOST_PFTO int version)
    {
      ar & boost::serialization::make_nvp("index", item.index);
      if(!SBL::IO::is_hierarchical_archive(ar))
	{
	  ar & boost::serialization::make_nvp("index_2", item.index_2);
	  
	}
    }
        
  } // namespace serialization
} // namespace boost



int main()
{
  std::list<Item<>*> items;
  
  
  std::ifstream in("test.xml");
  boost::archive::xml_iarchive* xml = new boost::archive::xml_iarchive(in);
  *xml >> boost::serialization::make_nvp("list", items);
  delete xml;
  in.close();

  for(std::list<Item<>*>::const_iterator it = items.begin(); it != items.end(); it++)
    std::cout << (*it)->index << " " << (*it)->index_2 << std::endl;

  std::cout << "Loaded items: " << Item<>::count << std::endl;

  return 0;
}
