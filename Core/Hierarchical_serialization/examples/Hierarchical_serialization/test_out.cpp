#include <boost/serialization/list.hpp>
#include <SBL/IO/Hierarchical_archive.hpp>
#include <iostream>
#include <fstream>
#include <map>

template <class Dummy = void>
struct Item
{
  int index;
 static int count;

  Item():index(count++) {}
  ~Item(){count--;}

  friend inline bool operator<(const Item<Dummy>& u, const Item<Dummy>& v)
  {
    return u.index < v.index;
  }
};

template <class Dummy>
int Item<Dummy>::count = 0;

namespace boost {
  namespace serialization {

    template<class Archive, class Dummy>
    void serialize(Archive& ar, Item<Dummy>& item, const unsigned BOOST_PFTO int version)
    {
      if(!SBL::IO::is_hierarchical_archive(ar))
	ar & boost::serialization::make_nvp("index", item.index);
    }    
        
  } // namespace serialization
} // namespace boost



int main()
{
  std::list<Item<>* > items;
  
  for(unsigned i = 0; i < 10; i++)
    items.push_back(new Item<>());
  
  std::ofstream out("test.xml");
  boost::archive::xml_oarchive* xml = new boost::archive::xml_oarchive(out);
  *xml << boost::serialization::make_nvp("list", items);
  delete xml;
  out.close();
  
  std::ofstream out2("test_h.xml");
  SBL::IO::T_Hierarchical_oarchive<Item<> >* xml2 = new SBL::IO::T_Hierarchical_oarchive<Item<> >("test.bin", out2);
  for(std::list<Item<>* >::iterator it = items.begin(); it != items.end(); it++)
    {
      xml2->serialize_data(**it);
      // *xml2 << boost::serialization::make_nvp("item", **it);
    }
  *xml2 << boost::serialization::make_nvp("list", items);
  delete xml2;
  out2.close();

  return 0;
}
